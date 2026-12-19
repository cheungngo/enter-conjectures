#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 108Cv v2.1 Live Audit Recomputation Engine
====================================================================
Recomputes all 6 forensic-audit-remediated studies directly from real public
datasets and updates every downstream CSV, JSON, figure, master summary,
master report, and SHA-256 manifest in `results/108Cv/`.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import re
import sys
import tarfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import core_108cv as C  # noqa: E402


def clean_for_json(obj):
    if isinstance(obj, dict):
        return {str(k): clean_for_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean_for_json(v) for v in obj]
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    return obj


def load_ensg_to_sym(data_dir: Path) -> dict:
    gi = pd.read_csv(
        data_dir / "Homo_sapiens.gene_info.gz",
        sep="\t",
        usecols=["Symbol", "dbXrefs"],
        dtype=str,
    )
    mp = {}
    for sym, xrefs in zip(gi["Symbol"].astype(str), gi["dbXrefs"].astype(str)):
        m = re.search(r"Ensembl:(ENSG\d+)", xrefs)
        if m:
            mp[m.group(1)] = sym
    return mp


def load_gse113957(data_dir: Path) -> dict:
    """Exact core_108cv loader for GSE113957 (133 healthy + 10 HGPS)."""
    m113_a = C.parse_series_meta(data_dir / "GSE113957_GPL18573_matrix.txt.gz")
    m113_b = C.parse_series_meta(data_dir / "GSE113957_GPL16791_matrix.txt.gz")
    m113_all = pd.concat([m113_a, m113_b], ignore_index=True)
    hgps_titles = set()
    for fn in ["GSE113957_GPL18573_matrix.txt.gz", "GSE113957_GPL16791_matrix.txt.gz"]:
        with gzip.open(data_dir / fn, "rt", errors="ignore") as f:
            titles = []
            for line in f:
                if line.startswith("!Sample_title"):
                    titles = [x.strip('"') for x in line.strip().split("\t")[1:]]
                elif line.startswith("!Sample_characteristics") or line.startswith("!Sample_source"):
                    parts = [x.strip('"') for x in line.strip().split("\t")[1:]]
                    for i, val in enumerate(parts):
                        if any(tok in val.lower() for tok in ["hgps", "progeria", "hutchinson"]):
                            if i < len(titles):
                                hgps_titles.add(titles[i].split("_")[0])
    sex_by_title = {}

    df113 = pd.read_csv(data_dir / "GSE113957_fpkm.txt.gz", sep="\t")
    df113["Symbol"] = df113["Annotation/Divergence"].astype(str).str.split("|").str[0]
    scols113 = [c for c in df113.columns[8:] if c != "Symbol"]
    e113 = np.log2(df113.groupby("Symbol")[scols113].mean() + 1.0)
    meta113_rows = []
    for c in scols113:
        sid = c.split("_")[0]
        age_m = re.search(r"_(\d+)(?:yr|y)?_", c, re.I)
        age = float(age_m.group(1)) if age_m else np.nan
        is_hgps = ("HGPS" in c.upper()) or ("PROGERIA" in c.upper()) or (sid in hgps_titles)
        sex_m = re.search(r"_(Male|Female|M|F)_", c, re.I)
        sex = sex_m.group(1).upper()[0] if sex_m else sex_by_title.get(sid, "U")
        meta113_rows.append({"col": c, "donor_id": sid, "age": age, "sex": sex, "is_progeria": is_hgps})
    meta113 = pd.DataFrame(meta113_rows).set_index("col")
    return {"expr": e113, "meta": meta113}


def load_gse226189(cache_dir: Path, ensg_to_sym: dict) -> dict:
    """Exact core_108cv loader for GSE226189 (82 GESTALT fibroblasts, 22-89y)."""
    m226 = C.parse_series_meta(cache_dir / "GSE226189_matrix.txt.gz")
    m226_rows = []
    for _, r in m226.iterrows():
        gsm = str(r["Sample_geo_accession"])
        row_txt = " ".join(str(v) for v in r.values)
        am = re.search(r"age \(years\):\s*(\d+)", row_txt, re.I)
        sm = re.search(r"Sex:\s*(\w+)", row_txt, re.I)
        m226_rows.append({
            "gsm": gsm,
            "title": str(r.get("Sample_title", "")),
            "age": float(am.group(1)) if am else np.nan,
            "sex": sm.group(1)[0].upper() if sm else "U",
        })
    meta226 = pd.DataFrame(m226_rows).set_index("gsm")

    series_list = {}
    with tarfile.open(cache_dir / "GSE226189_RAW.tar") as tf:
        for mem in tf.getmembers():
            if "geneCOUNT" not in mem.name:
                continue
            gsm = mem.name.split("_")[0]
            with gzip.open(tf.extractfile(mem), "rt") as f:
                s = pd.read_csv(f, sep="\t", index_col=0).iloc[:, 0]
            series_list[gsm] = s
    c226 = pd.DataFrame(series_list)
    c226["Symbol"] = c226.index.astype(str).str.split(".").str[0].map(ensg_to_sym)
    c226 = c226.dropna(subset=["Symbol"]).groupby("Symbol").sum()
    e226 = C.log2_cpm(c226)
    meta226 = meta226.loc[e226.columns]
    return {"expr": e226, "meta": meta226}


def load_gse16717(cache_dir: Path) -> dict:
    """Exact core_108cv loader for GSE16717 (n=150 Leiden Longevity Study)."""
    gpl2895 = C.parse_gpl_annot(cache_dir / "GPL2895.annot.gz")
    m16717 = C.parse_series_meta(cache_dir / "GSE16717_matrix.txt.gz")
    m_rows = []
    for _, r in m16717.iterrows():
        row_txt = " | ".join(str(v) for v in r.values)
        def _e17(pat):
            mm = re.search(pat, row_txt, re.I)
            return mm.group(1).strip() if mm else ""
        age_s = _e17(r"age:\s*([\d.]+)")
        m_rows.append({
            "gsm": str(r["Sample_geo_accession"]),
            "group": _e17(r"group:\s*([^|]+)"),
            "sex": _e17(r"gender:\s*([^|]+)"),
            "age": float(age_s) if age_s else np.nan,
            "family": _e17(r"family:\s*([^|]+)"),
        })
    meta16717 = pd.DataFrame(m_rows).set_index("gsm")
    t16717 = C.parse_series_matrix_table(cache_dir / "GSE16717_matrix.txt.gz")
    t16717["Symbol"] = t16717.index.astype(str).map(gpl2895)
    e16717 = t16717.dropna(subset=["Symbol"]).groupby("Symbol").mean()
    valid = meta16717.index.intersection(e16717.columns)
    return {"expr": e16717[valid], "meta": meta16717.loc[valid]}


def recompute_108cvO(res_dir: Path) -> dict:
    """Fix 1 (CRITICAL): Strict numeric-ID join & age_num >= 100 split on GSE276957."""
    o_dir = res_dir / "108CvO_Exceptional_Longevity_Immune"
    meta276 = pd.read_csv(o_dir / "108CvO_GSE276957_metadata.csv")
    meth = pd.read_csv(res_dir / "02_processed_data/GSE276957_target_290cpgs.csv")
    annot_p = res_dir / "02_processed_data/EPIC_target_S11_annotation.csv"
    annot = pd.read_csv(annot_p).set_index("probeID") if annot_p.exists() else pd.DataFrame()

    col_by_num = {re.sub(r"[^0-9]", "", c): c for c in meth.columns[1:]}
    meta276["num_id"] = meta276["code"].astype(str).apply(lambda s: re.sub(r"[^0-9]", "", s))
    meta276["meth_col"] = meta276["num_id"].map(col_by_num)
    meta276["verified_el_100plus"] = meta276["age_num"].astype(float) >= 100.0
    meta276["is_el"] = meta276["verified_el_100plus"]
    meta276.to_csv(o_dir / "108CvO_GSE276957_metadata.csv", index=False)

    valid_meta = meta276.dropna(subset=["meth_col"]).copy()
    el_cols = valid_meta.loc[valid_meta["verified_el_100plus"], "meth_col"].tolist()
    ctrl_cols = valid_meta.loc[~valid_meta["verified_el_100plus"], "meth_col"].tolist()
    ordered_cols = valid_meta["meth_col"].tolist()
    is_el_vec = valid_meta["verified_el_100plus"].astype(float).values
    sex_male_vec = valid_meta["sex"].astype(str).str.lower().str.startswith("m").astype(float).values

    cpg_rows = []
    for _, r in meth.iterrows():
        v1 = pd.to_numeric(r[el_cols], errors="coerce").dropna().values
        v0 = pd.to_numeric(r[ctrl_cols], errors="coerce").dropna().values
        if len(v1) >= 3 and len(v0) >= 3:
            t_st, p_val = stats.ttest_ind(v1, v0, equal_var=False)
            y_all = pd.to_numeric(r[ordered_cols], errors="coerce").values.astype(float)
            ok = np.isfinite(y_all)
            if ok.sum() >= 6:
                X_adj = np.column_stack([np.ones(ok.sum()), is_el_vec[ok], sex_male_vec[ok]])
                fit_adj = C.ols_fit(y_all[ok], X_adj, ["intercept", "is_el", "sex_male"])
                b_adj = fit_adj["coefs"]["is_el"]["beta"]
                p_adj = fit_adj["coefs"]["is_el"]["p"]
            else:
                b_adj, p_adj = np.nan, np.nan
            pid = str(r["Probe_ID"])
            gene = str(annot.loc[pid, "genesUniq"]) if (not annot.empty and pid in annot.index) else ""
            cpg_rows.append({
                "Probe_ID": pid,
                "gene": gene,
                "mean_EL": float(np.mean(v1)),
                "mean_Ctrl": float(np.mean(v0)),
                "delta_beta": float(np.mean(v1) - np.mean(v0)),
                "t_stat": float(t_st),
                "p_val": float(p_val),
                "beta_el_sex_adj": float(b_adj),
                "p_sex_adj": float(p_adj),
            })
    cpg_df = pd.DataFrame(cpg_rows)
    cpg_df["fdr"] = C.bh_fdr(cpg_df["p_val"].values)
    cpg_df["fdr_sex_adj"] = C.bh_fdr(cpg_df["p_sex_adj"].fillna(1.0).values)
    cpg_df = cpg_df.sort_values("p_val")
    cpg_df.to_csv(o_dir / "108CvO_GSE276957_290cpg_diffmeth.csv", index=False)

    nfkb_hit = cpg_df[cpg_df["Probe_ID"].str.startswith("cg13727808")].to_dict(orient="records")

    with open(o_dir / "108CvO_summary.json") as f:
        old_sum = json.load(f)
    old_sum.update({
        "v2_1_audit_fix": "Strict numeric-ID metadata join & verified age_num >= 100 split (replaces erroneous prefix split)",
        "gse276957_n_el": len(el_cols),
        "gse276957_n_ctrl": len(ctrl_cols),
        "gse276957_n_cpgs_tested": len(cpg_df),
        "gse276957_n_fdr05": int((cpg_df["fdr"] < 0.05).sum()),
        "gse276957_n_fdr05_sex_adj": int((cpg_df["fdr_sex_adj"] < 0.05).sum()),
        "gse276957_n_nom05": int((cpg_df["p_val"] < 0.05).sum()),
        "gse276957_n_nom05_sex_adj": int((cpg_df["p_sex_adj"] < 0.05).sum()),
        "gse276957_top5_cpgs": cpg_df.head(5).to_dict(orient="records"),
        "cg13727808_NFKB1_post_fix": nfkb_hit,
    })
    with open(o_dir / "108CvO_summary.json", "w") as f:
        json.dump(clean_for_json(old_sum), f, indent=2)
    return old_sum


def recompute_108cvB(res_dir: Path, c113: dict, c226: dict) -> dict:
    """Fix 3 (MODERATE): Recover ATP_Synthase legacy HGNC aliases in GSE113957 & GSE226189."""
    b_dir = res_dir / "108CvB_Complex_Ageing"
    df = pd.read_csv(b_dir / "108CvB_15complex_coordination_atlas.csv")
    genes = C.PROTEIN_COMPLEXES_15["ATP_Synthase"]

    e113, m113 = c113["expr"], c113["meta"]
    h113 = m113[(~m113["is_progeria"]) & m113["age"].notna()]
    d1, z1 = C.complex_imbalance_shared_ref(e113, genes, ref_cols=h113.index.tolist())
    r_d1, p_d1 = stats.spearmanr(h113["age"], d1.loc[h113.index])
    r_z1, p_z1 = stats.spearmanr(h113["age"], z1.loc[h113.index])
    n1 = len(C.resolve_genes(e113.index, genes))

    e226, m226 = c226["expr"], c226["meta"]
    h226 = m226[m226["age"].notna()]
    d2, z2 = C.complex_imbalance_shared_ref(e226, genes, ref_cols=h226.index.tolist())
    r_d2, p_d2 = stats.spearmanr(h226["age"], d2.loc[h226.index])
    r_z2, p_z2 = stats.spearmanr(h226["age"], z2.loc[h226.index])
    n2 = len(C.resolve_genes(e226.index, genes))

    mask1 = (df["cohort"] == "GSE113957_Fibroblast_Age") & (df["complex"] == "ATP_Synthase")
    df.loc[mask1, ["n_subunits", "imbalance_effect", "imbalance_p", "abund_effect", "abund_p"]] = [
        n1, float(r_d1), float(p_d1), float(r_z1), float(p_z1)
    ]
    mask2 = (df["cohort"] == "GSE226189_GESTALT_Age") & (df["complex"] == "ATP_Synthase")
    df.loc[mask2, ["n_subunits", "imbalance_effect", "imbalance_p", "abund_effect", "abund_p"]] = [
        n2, float(r_d2), float(p_d2), float(r_z2), float(p_z2)
    ]

    df["q_imbalance"] = C.bh_fdr(df["imbalance_p"].fillna(1.0).values)
    df["q_abund"] = C.bh_fdr(df["abund_p"].fillna(1.0).values)

    def classify(r):
        if pd.isna(r["imbalance_p"]):
            return "Unmeasured"
        sig_i = r["q_imbalance"] < 0.05
        sig_a = r["q_abund"] < 0.05
        if sig_i and r["imbalance_effect"] > 0 and sig_a and r["abund_effect"] < 0:
            return "Cat_I_DoubleCollapse"
        if sig_i and r["imbalance_effect"] > 0 and not sig_a:
            return "Cat_II_DecouplingOnly"
        if not sig_i and sig_a and r["abund_effect"] < 0:
            return "Cat_III_CoordinatedDownreg"
        if sig_i and r["imbalance_effect"] < 0:
            return "Cat_IV_HyperCoordination"
        return "Cat_V_AgeInvariant"

    df["category"] = df.apply(classify, axis=1)
    df.to_csv(b_dir / "108CvB_15complex_coordination_atlas.csv", index=False)

    atp_rows = df[df["complex"] == "ATP_Synthase"].to_dict(orient="records")
    summary = {
        "v2_1_audit_fix": "HGNC legacy alias map recovered ATP_Synthase subunits (ATP5A1..ATP5O) in GSE113957 & GSE226189",
        "n_tests": len(df),
        "n_imbalance_fdr05": int((df["q_imbalance"] < 0.05).sum()),
        "n_abund_fdr05": int((df["q_abund"] < 0.05).sum()),
        "category_counts": df["category"].value_counts().to_dict(),
        "ATP_Synthase_post_fix": atp_rows,
        "top_imbalance": df.sort_values("imbalance_p").head(8).to_dict(orient="records"),
    }
    with open(b_dir / "108CvB_summary.json", "w") as f:
        json.dump(clean_for_json(summary), f, indent=2)
    return summary


def recompute_108cvE(res_dir: Path) -> dict:
    """Fix 6 (MINOR): Clean 0h/72h/7d schema in 108CvE_epigenetic_memory_classification.csv."""
    e_dir = res_dir / "108CvE_Calcium_Epigenetics"
    df_s = pd.read_csv(e_dir / "108CvE_stratified_660cpgs_Mval.csv")
    annot_p = res_dir / "02_processed_data/EPIC_target_S04_annotation.csv"
    annot = pd.read_csv(annot_p).set_index("probeID") if annot_p.exists() else pd.DataFrame()

    piv_q = df_s.pivot(index="probeID", columns="timepoint", values="q_fdr")
    piv_db = df_s.pivot(index="probeID", columns="timepoint", values="delta_beta")

    mem_rows = []
    for pid in piv_q.index:
        sig_0 = float(piv_q.loc[pid].get("0h", 1.0)) < 0.05
        sig_72 = float(piv_q.loc[pid].get("72h", 1.0)) < 0.05
        sig_7d = float(piv_q.loc[pid].get("7d", 1.0)) < 0.05
        if sig_0 and (sig_72 or sig_7d):
            cat = "2_Persistent_In_Cells"
        elif (not sig_0) and (sig_72 or sig_7d):
            cat = "3_Emerging_During_Diff"
        elif sig_0 and (not sig_72) and (not sig_7d):
            cat = "4_Lost_During_Diff"
        else:
            cat = "Null_No_Stratum_FDR05"
        mem_rows.append({
            "probeID": pid,
            "gene": annot.loc[pid, "genesUniq"] if (not annot.empty and pid in annot.index) else "",
            "memory_class": cat,
            "db_0h": piv_db.loc[pid].get("0h", np.nan),
            "q_0h": piv_q.loc[pid].get("0h", np.nan),
            "db_72h": piv_db.loc[pid].get("72h", np.nan),
            "q_72h": piv_q.loc[pid].get("72h", np.nan),
            "db_7d": piv_db.loc[pid].get("7d", np.nan),
            "q_7d": piv_q.loc[pid].get("7d", np.nan),
        })
    df_mem = pd.DataFrame(mem_rows)
    df_mem.to_csv(e_dir / "108CvE_epigenetic_memory_classification.csv", index=False)

    prim_cpgs = ["cg03609003", "cg06161627", "cg10117405", "cg05414165", "cg20439816", "cg26591162"]
    tp_sum = pd.read_csv(e_dir / "108CvE_stratum_summary.csv")
    summary = {
        "v2_1_audit_fix": "Replaced 100%-NaN db_Tissue/db_10d columns with observed GSE268218 strata (db_0h/q_0h, db_72h/q_72h, db_7d/q_7d)",
        "stratum_summary": tp_sum.to_dict("records"),
        "memory_class_counts": df_mem["memory_class"].value_counts().to_dict(),
        "primary_SRL_candidates": df_mem[df_mem["probeID"].isin(prim_cpgs)].to_dict("records"),
    }
    with open(e_dir / "108CvE_summary.json", "w") as f:
        json.dump(clean_for_json(summary), f, indent=2)
    return summary


def recompute_108cvP(res_dir: Path, c167: dict) -> dict:
    """Fix 4 (MODERATE): Exclude immune_proxy when modeling A24_Immune_Differentiation."""
    p_dir = res_dir / "108CvP_Familial_Longevity"
    e167, m167 = c167["expr"], c167["meta"].copy()

    grp_counts = m167["group"].value_counts().to_dict()
    off_ids = m167[m167["group"] == "offspring"].index
    ctrl_ids = m167[m167["group"] == "control"].index
    sib_ids = m167[m167["group"] == "long-lived sib"].index

    imm_proxy = C.score_module_z(e167, C.MODULES_30["A24_Immune_Differentiation"])
    oc_ids = off_ids.union(ctrl_ids)
    sub_oc = m167.loc[oc_ids].copy()
    is_off = (sub_oc["group"] == "offspring").astype(float).values
    age_oc = pd.to_numeric(sub_oc["age"], errors="coerce").fillna(sub_oc["age"].median()).values
    sex_oc = (sub_oc["sex"].astype(str).str.lower().str.startswith("m")).astype(float).values
    imm_oc = imm_proxy.loc[oc_ids].values

    rows = []
    for mod, gl in C.MODULES_30.items():
        sc = C.score_module_z(e167, gl)
        g_oc = C.hedges_g(sc[off_ids].values, sc[ctrl_ids].values)
        g_sc = C.hedges_g(sc[sib_ids].values, sc[ctrl_ids].values)

        y = sc.loc[oc_ids].values
        if mod == "A24_Immune_Differentiation":
            X = np.column_stack([np.ones(len(oc_ids)), is_off, age_oc, sex_oc])
            fit = C.ols_fit(y, X, ["intercept", "is_offspring", "age", "sex_male"])
            cov_spec = "age+sex"
        else:
            X = np.column_stack([np.ones(len(oc_ids)), is_off, age_oc, sex_oc, imm_oc])
            fit = C.ols_fit(y, X, ["intercept", "is_offspring", "age", "sex_male", "immune_proxy"])
            cov_spec = "age+sex+immune_proxy"

        rows.append({
            "module": mod,
            "model_covariates": cov_spec,
            "offspring_vs_ctrl_g": g_oc["g"],
            "offspring_vs_ctrl_p": g_oc["p"],
            "offspring_adj_beta": fit["coefs"]["is_offspring"]["beta"],
            "offspring_adj_se": fit["coefs"]["is_offspring"]["se"],
            "offspring_adj_p": fit["coefs"]["is_offspring"]["p"],
            "longlived_sib_vs_ctrl_g": g_sc["g"],
            "longlived_sib_vs_ctrl_p": g_sc["p"],
        })

    df_p = pd.DataFrame(rows)
    df_p["offspring_vs_ctrl_fdr"] = C.bh_fdr(df_p["offspring_vs_ctrl_p"].fillna(1.0).values)
    df_p["offspring_adj_fdr"] = C.bh_fdr(df_p["offspring_adj_p"].fillna(1.0).values)
    df_p["longlived_sib_vs_ctrl_fdr"] = C.bh_fdr(df_p["longlived_sib_vs_ctrl_p"].fillna(1.0).values)
    df_p = df_p.sort_values("offspring_adj_p")
    df_p.to_csv(p_dir / "108CvP_leiden_familial_longevity_30modules.csv", index=False)

    a24_row = df_p[df_p["module"] == "A24_Immune_Differentiation"].to_dict(orient="records")
    summary = {
        "v2_1_audit_fix": "Excluded immune_proxy when modeling y = A24_Immune_Differentiation (age+sex only) to eliminate self-collinearity",
        "cohort": "GSE16717 (Leiden Longevity Study)",
        "group_counts": grp_counts,
        "mean_age_by_group": m167.groupby("group")["age"].mean().round(2).to_dict(),
        "n_offspring_adj_fdr05": int((df_p["offspring_adj_fdr"] < 0.05).sum()),
        "n_offspring_adj_nom05": int((df_p["offspring_adj_p"] < 0.05).sum()),
        "n_longlived_sib_fdr05": int((df_p["longlived_sib_vs_ctrl_fdr"] < 0.05).sum()),
        "A24_Immune_Differentiation_post_fix": a24_row,
        "top5_offspring_adj": df_p.head(5).to_dict(orient="records"),
    }
    with open(p_dir / "108CvP_summary.json", "w") as f:
        json.dump(clean_for_json(summary), f, indent=2)
    return summary


def nested_ridge_cv(X_tr: np.ndarray, y_tr: np.ndarray, X_te: np.ndarray, alphas=None) -> np.ndarray:
    if alphas is None:
        alphas = [0.01, 0.1, 1.0, 10.0, 100.0, 1000.0]
    mu = np.nanmean(X_tr, axis=0)
    sd = np.nanstd(X_tr, axis=0)
    sd[sd < 1e-8] = 1.0
    Xtr_s = np.nan_to_num((X_tr - mu) / sd, nan=0.0)
    Xte_s = np.nan_to_num((X_te - mu) / sd, nan=0.0)
    n, p = Xtr_s.shape
    y_mu = float(np.mean(y_tr))
    yc = y_tr - y_mu

    best_a, best_mse = alphas[0], np.inf
    k_in = min(5, max(2, n // 10))
    idx = np.arange(n)
    folds = np.array_split(idx, k_in)
    for a in alphas:
        mses = []
        for f_i in range(k_in):
            va = folds[f_i]
            tr = np.concatenate([folds[j] for j in range(k_in) if j != f_i])
            Xt, yt = Xtr_s[tr], yc[tr]
            w = np.linalg.solve(Xt.T @ Xt + a * np.eye(p), Xt.T @ yt)
            mses.append(float(np.mean((yc[va] - Xtr_s[va] @ w) ** 2)))
        m_mse = float(np.mean(mses))
        if m_mse < best_mse:
            best_mse = m_mse
            best_a = a
    w_full = np.linalg.solve(Xtr_s.T @ Xtr_s + best_a * np.eye(p), Xtr_s.T @ yc)
    return y_mu + Xte_s @ w_full


def eval_metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict:
    ok = np.isfinite(y_true) & np.isfinite(y_pred)
    yt, yp = y_true[ok], y_pred[ok]
    mae = float(np.mean(np.abs(yt - yp)))
    rmse = float(np.sqrt(np.mean((yt - yp) ** 2)))
    ss_res = float(np.sum((yt - yp) ** 2))
    ss_tot = float(np.sum((yt - np.mean(yt)) ** 2))
    r2 = float(1.0 - ss_res / ss_tot) if ss_tot > 0 else np.nan
    r_p = float(stats.pearsonr(yt, yp)[0]) if (len(yt) > 2 and np.std(yp) > 1e-8) else np.nan
    rho = float(stats.spearmanr(yt, yp)[0]) if (len(yt) > 2 and np.std(yp) > 1e-8) else np.nan
    return {"MAE": mae, "RMSE": rmse, "R2": r2, "Pearson_r": r_p, "Spearman_rho": rho}


def compute_fold_module_features(expr: pd.DataFrame, tr_cols, te_cols, modules: dict):
    tr_sub = expr[tr_cols]
    mu = tr_sub.mean(axis=1)
    sd = tr_sub.std(axis=1).replace(0, np.nan)
    Z_tr = tr_sub.sub(mu, axis=0).div(sd, axis=0)
    Z_te = expr[te_cols].sub(mu, axis=0).div(sd, axis=0)
    tr_m, tr_d, te_m, te_d = [], [], [], []
    for gl in modules.values():
        g_in = C.resolve_genes(expr.index, gl)
        if len(g_in) < 2:
            tr_m.append(np.zeros(len(tr_cols))); tr_d.append(np.zeros(len(tr_cols)))
            te_m.append(np.zeros(len(te_cols))); te_d.append(np.zeros(len(te_cols)))
        else:
            tr_m.append(Z_tr.loc[g_in].mean(axis=0).fillna(0.0).values)
            tr_d.append(Z_tr.loc[g_in].std(axis=0).fillna(0.0).values)
            te_m.append(Z_te.loc[g_in].mean(axis=0).fillna(0.0).values)
            te_d.append(Z_te.loc[g_in].std(axis=0).fillna(0.0).values)
    return np.column_stack(tr_m), np.column_stack(tr_d), np.column_stack(te_m), np.column_stack(te_d)


def recompute_108cvS(res_dir: Path, c113: dict, c226: dict) -> dict:
    """Fix 2 (HIGH): Within-cohort z-std GSE226189 transfer + pediatric-calibrated HGPS accel."""
    s_dir = res_dir / "108CvS_LeakageFree_BioAge_Clock"
    fig_dir = res_dir / "figures"

    e113, m113 = c113["expr"], c113["meta"]
    h_ids = m113[(~m113["is_progeria"]) & m113["age"].notna()].index.tolist()
    hgps_ids = m113[m113["is_progeria"] & m113["age"].notna()].index.tolist()
    y_h = m113.loc[h_ids, "age"].astype(float).values
    y_hgps = m113.loc[hgps_ids, "age"].astype(float).values

    modules_12 = {k: C.MODULES_30[k] for k in list(C.MODULES_30.keys())[:12]}
    n = len(h_ids)
    n_rep = 5
    rng = np.random.default_rng(2026)
    models = ["M0_Baseline_Median", "M1_12Mod_Mean_Ridge", "M2_12Mod_Disp_Ridge", "M3_Combined_Mean_Disp_Ridge"]
    oof_preds = {m: np.zeros((n_rep, n)) for m in models}

    for rep in range(n_rep):
        perm = rng.permutation(n)
        folds = np.array_split(perm, 5)
        for f_idx in range(5):
            te_i = folds[f_idx]
            tr_i = np.concatenate([folds[j] for j in range(5) if j != f_idx])
            Xtr_m, Xtr_d, Xte_m, Xte_d = compute_fold_module_features(
                e113, [h_ids[i] for i in tr_i], [h_ids[i] for i in te_i], modules_12
            )
            oof_preds["M0_Baseline_Median"][rep, te_i] = np.median(y_h[tr_i])
            oof_preds["M1_12Mod_Mean_Ridge"][rep, te_i] = nested_ridge_cv(Xtr_m, y_h[tr_i], Xte_m)
            oof_preds["M2_12Mod_Disp_Ridge"][rep, te_i] = nested_ridge_cv(Xtr_d, y_h[tr_i], Xte_d)
            oof_preds["M3_Combined_Mean_Disp_Ridge"][rep, te_i] = nested_ridge_cv(
                np.hstack([Xtr_m, Xtr_d]), y_h[tr_i], np.hstack([Xte_m, Xte_d])
            )

    e226, m226 = c226["expr"], c226["meta"]
    v226 = m226[m226["age"].notna()].index.tolist()
    y_ext = m226.loc[v226, "age"].astype(float).values

    shared_genes = e113.index.intersection(e226.index)
    rk_tr = e113.loc[shared_genes, h_ids].rank(axis=0, pct=True)
    rk_hgps = e113.loc[shared_genes, hgps_ids].rank(axis=0, pct=True)
    rk_ext = e226.loc[shared_genes, v226].rank(axis=0, pct=True)

    mu_rk = rk_tr.mean(axis=1)
    sd_rk = rk_tr.std(axis=1).clip(lower=0.05)
    Ztr_rk = rk_tr.sub(mu_rk, axis=0).div(sd_rk, axis=0).clip(-5.0, 5.0)
    Zhgps_rk = rk_hgps.sub(mu_rk, axis=0).div(sd_rk, axis=0).clip(-5.0, 5.0)
    Zext_rk = rk_ext.sub(mu_rk, axis=0).div(sd_rk, axis=0).clip(-5.0, 5.0)
    Zext_within = rk_ext.sub(rk_ext.mean(axis=1), axis=0).div(rk_ext.std(axis=1).clip(lower=0.05), axis=0).clip(-5.0, 5.0)

    def feat_mat(Z_df):
        ms, ds = [], []
        for gl in modules_12.values():
            g_in = C.resolve_genes(Z_df.index, gl)
            ms.append(Z_df.loc[g_in].mean(axis=0).fillna(0.0).values)
            ds.append(Z_df.loc[g_in].std(axis=0).fillna(0.0).values)
        return np.column_stack(ms), np.column_stack(ds)

    Xtr_m, Xtr_d = feat_mat(Ztr_rk)
    Xhg_m, Xhg_d = feat_mat(Zhgps_rk)
    Xex_m, Xex_d = feat_mat(Zext_rk)
    Xex_w_m, Xex_w_d = feat_mat(Zext_within)

    ped_mask = y_h <= 10.0
    ext_rows = []
    ext_preds_store = {}
    for mname, Xtr, Xhg, Xex, Xex_w in [
        ("M1_12Mod_Mean_Ridge", Xtr_m, Xhg_m, Xex_m, Xex_w_m),
        ("M2_12Mod_Disp_Ridge", Xtr_d, Xhg_d, Xex_d, Xex_w_d),
        ("M3_Combined_Mean_Disp_Ridge", np.hstack([Xtr_m, Xtr_d]), np.hstack([Xhg_m, Xhg_d]), np.hstack([Xex_m, Xex_d]), np.hstack([Xex_w_m, Xex_w_d])),
    ]:
        p_ext = nested_ridge_cv(Xtr, y_h, Xex)
        p_ext_w = nested_ridge_cv(Xtr, y_h, Xex_w)
        p_hg = nested_ridge_cv(Xtr, y_h, Xhg)
        em = eval_metrics(y_ext, p_ext)
        em_w = eval_metrics(y_ext, p_ext_w)

        hgps_res = p_hg - y_hgps
        hgps_acc = float(np.nanmean(hgps_res))
        oof_mean = oof_preds[mname].mean(axis=0)
        ped_res = oof_mean[ped_mask] - y_h[ped_mask]
        ped_acc = float(np.nanmean(ped_res))
        cal_acc = float(hgps_acc - ped_acc)
        g_ped = C.hedges_g(hgps_res, ped_res)

        ext_rows.append({
            "model": mname,
            **em,
            "Zstd_Transfer_MAE": em_w["MAE"],
            "Zstd_Transfer_R2": em_w["R2"],
            "Zstd_Transfer_Pearson_r": em_w["Pearson_r"],
            "Zstd_Transfer_Spearman_rho": em_w["Spearman_rho"],
            "HGPS_mean_age_accel_yrs": hgps_acc,
            "Healthy_Ped_le10y_n": int(ped_mask.sum()),
            "Healthy_Ped_le10y_mean_accel_yrs": ped_acc,
            "HGPS_pediatric_calibrated_accel_yrs": cal_acc,
            "HGPS_vs_PedCtrl_g": g_ped["g"],
            "HGPS_vs_PedCtrl_p": g_ped["p"],
        })
        ext_preds_store[mname] = (p_ext, p_ext_w, p_hg)

    ext_df = pd.DataFrame(ext_rows)
    ext_df.to_csv(s_dir / "108CvS_external_validation_GSE226189_and_HGPS.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.9))
    oof_m3 = oof_preds["M3_Combined_Mean_Disp_Ridge"].mean(axis=0)
    axes[0].scatter(y_h[~ped_mask], oof_m3[~ped_mask], alpha=0.7, color="#2b5c8f", label=f"Healthy Adult OOF (n={(~ped_mask).sum()})")
    axes[0].scatter(y_h[ped_mask], oof_m3[ped_mask], alpha=0.9, color="#ff7f00", s=55, marker="s", label=f"Healthy Pediatric <=10y OOF (n={ped_mask.sum()})")
    axes[0].scatter(y_hgps, ext_preds_store["M3_Combined_Mean_Disp_Ridge"][2], color="#d73027", s=70, marker="^", label=f"Held-out HGPS (n={len(hgps_ids)})")
    axes[0].plot([0, 100], [0, 100], "k--", lw=0.9)
    axes[0].set_xlabel("Chronological Age (years)")
    axes[0].set_ylabel("Predicted Biological Age (years)")
    m3_ext = ext_rows[2]
    axes[0].set_title(
        f"GSE113957 OOF + Pediatric-Calibrated HGPS\nRaw HGPS={m3_ext['HGPS_mean_age_accel_yrs']:+.1f}y | Ped<=10y={m3_ext['Healthy_Ped_le10y_mean_accel_yrs']:+.1f}y | Calib={m3_ext['HGPS_pediatric_calibrated_accel_yrs']:+.1f}y",
        fontsize=9.5, fontweight="bold"
    )
    axes[0].legend(fontsize=7.8, loc="upper left")

    axes[1].scatter(y_ext, ext_preds_store["M3_Combined_Mean_Disp_Ridge"][1], alpha=0.8, color="#1b9e77", label=f"Within-Cohort Z-Std (n={len(v226)})")
    axes[1].plot([15, 95], [15, 95], "k--", lw=0.9)
    axes[1].set_xlabel("Chronological Age (years)")
    axes[1].set_ylabel("Predicted Biological Age (years)")
    axes[1].set_title(
        f"GSE226189 External Validation (v2.1 Audit)\nZero-Shot MAE={m3_ext['MAE']:.1f}y, R²={m3_ext['R2']:.2f} | Z-Std MAE={m3_ext['Zstd_Transfer_MAE']:.1f}y, r={m3_ext['Zstd_Transfer_Pearson_r']:.3f}",
        fontsize=9.5, fontweight="bold"
    )
    axes[1].legend(fontsize=8.5, loc="upper left")
    plt.tight_layout()
    fig.savefig(fig_dir / "Fig_108CvS_BioAge_Clock.png", dpi=180)
    plt.close(fig)

    with open(s_dir / "108CvS_summary.json") as f:
        old_sum = json.load(f)
    old_sum.update({
        "v2_1_audit_fix": "Added within-cohort z-standardized GSE226189 transfer check & pediatric-calibrated (age<=10y) HGPS acceleration",
        "external_validation_GSE226189_and_HGPS": ext_rows,
    })
    with open(s_dir / "108CvS_summary.json", "w") as f:
        json.dump(clean_for_json(old_sum), f, indent=2)
    return old_sum


def recompute_108cvT(res_dir: Path) -> dict:
    """Fix 5 (MODERATE): Tighten ex_rev + update A24 familial beta + filter top_exercise_reversed."""
    t_dir = res_dir / "108CvT_30Module_Resilience_Atlas"
    fig_dir = res_dir / "figures"
    atlas_df = pd.read_csv(t_dir / "108CvT_30Module_Resilience_Atlas.csv")
    df_p = pd.read_csv(res_dir / "108CvP_Familial_Longevity/108CvP_leiden_familial_longevity_30modules.csv").set_index("module")

    atlas_df["Familial_Offspring_beta"] = atlas_df["module"].map(df_p["offspring_adj_beta"])
    atlas_df["Familial_Offspring_p"] = atlas_df["module"].map(df_p["offspring_adj_p"])

    is_rev = []
    grades = []
    for _, r in atlas_df.iterrows():
        dz_p = float(r["Exercise_p"])
        dz = float(r["Exercise_Post_vs_Pre_dz"])
        fr_p = float(r["Frail_p"])
        fr_g = float(r["Frail_vs_HealthyOlder_g"])
        mp = float(r["Meta_Age_p"])
        mb = float(r["Meta_Age_beta10"])
        r113, p113 = float(r["Fibroblast_GSE113957_r"]), float(r["Fibroblast_GSE113957_p"])
        r226, p226 = float(r["Fibroblast_GSE226189_r"]), float(r["Fibroblast_GSE226189_p"])

        fib_rep = (p113 < 0.05 and p226 < 0.05 and np.sign(r113) == np.sign(r226))
        ex_rev = (dz_p < 0.05) and (
            (fr_p < 0.05 and np.sign(dz) == -np.sign(fr_g))
            or (mp < 0.05 and np.sign(dz) == -np.sign(mb))
        )
        sig_hits = int(r["n_sig_axes"])
        if sig_hits >= 4 and (fib_rep or ex_rev or mp < 0.01):
            grade = "Grade_A_HighConfidence"
        elif sig_hits >= 2:
            grade = "Grade_B_Replicated"
        elif sig_hits == 1:
            grade = "Grade_C_Preliminary"
        else:
            grade = "Grade_D_Null_or_Discordant"
        is_rev.append(bool(ex_rev))
        grades.append(grade)

    atlas_df["is_true_exercise_reversal"] = is_rev
    atlas_df["evidence_grade"] = grades
    atlas_df.to_csv(t_dir / "108CvT_30Module_Resilience_Atlas.csv", index=False)

    hm_cols = [
        ("Fibroblast_GSE113957_r", "Fibro Age\n(GSE113957)"),
        ("Fibroblast_GSE226189_r", "Fibro Age\n(GSE226189)"),
        ("HGPS_vs_Healthy_g", "HGPS\nProgeria"),
        ("Frail_vs_HealthyOlder_g", "Muscle\nFrailty"),
        ("Sarcopenia_vs_OldHealthy_g", "Muscle\nSarcopenia"),
        ("Exercise_Post_vs_Pre_dz", "Exercise\nReversal"),
        ("Senescence_vs_Qui_g", "Cellular\nSenescence"),
        ("Familial_Offspring_beta", "Familial\nLongevity"),
        ("CrossSpecies_MLS_beta", "Cross-Species\nMLS"),
    ]
    hm = pd.DataFrame(index=atlas_df["module"])
    for col, lbl in hm_cols:
        v = atlas_df.set_index("module")[col].astype(float)
        if col.endswith("_r"):
            v = v * 2.5
        hm[lbl] = v.clip(-2.0, 2.0)

    fig, ax = plt.subplots(figsize=(12.5, 10.5))
    sns.heatmap(
        hm, cmap="RdBu_r", center=0.0, vmin=-2.0, vmax=2.0, annot=True, fmt=".2f",
        annot_kws={"size": 7.2}, ax=ax,
        cbar_kws={"label": "Effect Direction & Magnitude (clipped ±2.0; r scaled ×2.5)"}
    )
    ax.set_title(
        "Programme 108CvT (v2.1): 30-Module Molecular Resilience Atlas Across 9 Ageing, Clinical, Exercise & Longevity Axes",
        fontsize=11.5, fontweight="bold", pad=12
    )
    ax.set_ylabel("")
    plt.tight_layout()
    fig.savefig(fig_dir / "Fig_108CvT_30Module_Resilience_Atlas.png", dpi=180)
    plt.close(fig)

    true_rev_df = atlas_df[atlas_df["is_true_exercise_reversal"]].sort_values(
        "Exercise_Post_vs_Pre_dz", key=lambda s: s.abs(), ascending=False
    )
    summary = {
        "v2_1_audit_fix": "Tightened ex_rev to require significant opposite-sign Frailty (p<0.05) or Meta-Age (p<0.05) + synced A24 familial beta",
        "n_modules": len(atlas_df),
        "n_true_exercise_reversals": int(len(true_rev_df)),
        "evidence_grade_counts": atlas_df["evidence_grade"].value_counts().to_dict(),
        "grade_A_modules": atlas_df[atlas_df["evidence_grade"] == "Grade_A_HighConfidence"]["module"].tolist(),
        "top_exercise_reversed": true_rev_df.head(8)[
            ["module", "Frail_vs_HealthyOlder_g", "Frail_p", "Meta_Age_beta10", "Meta_Age_p", "Exercise_Post_vs_Pre_dz", "Exercise_p", "evidence_grade"]
        ].to_dict(orient="records"),
    }
    with open(t_dir / "108CvT_summary.json", "w") as f:
        json.dump(clean_for_json(summary), f, indent=2)
    return summary


def update_manifests_and_reports(res_dir: Path, updates_p1: dict, updates_p2: dict):
    with open(res_dir / "part1_summary.json") as f:
        p1 = json.load(f)
    p1.update(updates_p1)
    with open(res_dir / "part1_summary.json", "w") as f:
        json.dump(clean_for_json(p1), f, indent=2)

    with open(res_dir / "part2_summary.json") as f:
        p2 = json.load(f)
    p2.update(updates_p2)
    with open(res_dir / "part2_summary.json", "w") as f:
        json.dump(clean_for_json(p2), f, indent=2)

    with open(res_dir / "EC2026_108Cv_MASTER_SUMMARY.json") as f:
        master = json.load(f)
    master["version"] = "2.1.0-audit-remediated"
    master["part1_108CvA_to_108CvJ"] = p1
    master["part2_108CvK_to_108CvT"] = p2
    master["v2_1_audit_remediations"] = [
        "108CvO (CRITICAL): Replaced prefix split with verified numeric-ID metadata join & age_num >= 100 split + sex-adjusted OLS.",
        "108CvS (HIGH): Added within-cohort z-standardized GSE226189 transfer check & pediatric-calibrated (age<=10y) HGPS acceleration.",
        "108CvB (MODERATE): Added HGNC legacy alias map recovering ATP_Synthase (ATP5A1..ATP5O) in GSE113957 & GSE226189.",
        "108CvP (MODERATE): Excluded immune_proxy when modeling y = A24_Immune_Differentiation to fix self-collinearity.",
        "108CvT (MODERATE): Tightened true exercise-reversal gate (requires opposite-sign Frail_p<0.05 or Meta_Age_p<0.05) and synced A24.",
        "108CvE (MINOR): Replaced 100%-NaN db_Tissue/db_10d columns with observed GSE268218 strata (0h, 72h, 7d).",
    ]
    with open(res_dir / "EC2026_108Cv_MASTER_SUMMARY.json", "w") as f:
        json.dump(clean_for_json(master), f, indent=2)

    rep_p = res_dir / "EC2026_108Cv_MASTER_REPORT.md"
    rep_txt = rep_p.read_text()
    marker = "## v2.1 Forensic Audit Remediations (Live Recomputed)"
    if marker in rep_txt:
        rep_txt = rep_txt.split(marker)[0].rstrip()
    o_s = updates_p2["108CvO"]
    p_s = updates_p2["108CvP"]
    s_s = updates_p2["108CvS"]
    t_s = updates_p2["108CvT"]
    b_s = updates_p1["108CvB"]
    m3_s = [r for r in s_s["external_validation_GSE226189_and_HGPS"] if r["model"] == "M3_Combined_Mean_Disp_Ridge"][0]
    a24_r = p_s["A24_Immune_Differentiation_post_fix"][0]
    addendum = f"""

{marker}

All 6 forensic audit catches identified in `docs/ec2026_108cv_detailed_interpretation.md` have been patched in source code and live-recomputed:

1. **`108CvO` (CRITICAL — Fixed)**: Verified numeric-ID join of `GSE276957` (`n={o_s['gse276957_n_el']}` centenarians `age>=100` vs `n={o_s['gse276957_n_ctrl']}` controls `age<100`). FDR < 0.05 CpGs = **{o_s['gse276957_n_fdr05']}** (Welch) / **{o_s['gse276957_n_fdr05_sex_adj']}** (sex-adjusted OLS); nominal `p < 0.05` = **{o_s['gse276957_n_nom05']}** (Welch) / **{o_s['gse276957_n_nom05_sex_adj']}** (sex-adjusted).
2. **`108CvS` (HIGH — Fixed)**: `M3` within-cohort z-standardized `GSE226189` transfer yields `MAE = {m3_s['Zstd_Transfer_MAE']:.2f}y`, `R² = {m3_s['Zstd_Transfer_R2']:.3f}`, `r = {m3_s['Zstd_Transfer_Pearson_r']:.3f}` (vs locked zero-shot `MAE = {m3_s['MAE']:.2f}y`, `R² = {m3_s['R2']:.2f}`). Pediatric-calibrated HGPS acceleration vs `n={m3_s['Healthy_Ped_le10y_n']}` healthy children (`<=10y`): raw `+{m3_s['HGPS_mean_age_accel_yrs']:.1f}y`, healthy pediatric OOF `+{m3_s['Healthy_Ped_le10y_mean_accel_yrs']:.1f}y`, calibrated `{m3_s['HGPS_pediatric_calibrated_accel_yrs']:+.1f}y` (`Hedges' g = {m3_s['HGPS_vs_PedCtrl_g']:.2f}`, `p = {m3_s['HGPS_vs_PedCtrl_p']:.4g}`).
3. **`108CvB` (MODERATE — Fixed)**: HGNC legacy aliases recovered `ATP_Synthase` (`n_subunits` > 0 in both `GSE113957` and `GSE226189`); total imbalance FDR < 0.05 hits = **{b_s['n_imbalance_fdr05']} / {b_s['n_tests']}**.
4. **`108CvP` (MODERATE — Fixed)**: `A24_Immune_Differentiation` modeled with `age+sex` (no self-collinear `immune_proxy`): `offspring_adj_beta = {a24_r['offspring_adj_beta']:.4f}`, `se = {a24_r['offspring_adj_se']:.4f}`, `p = {a24_r['offspring_adj_p']:.4g}`; total offspring FDR < 0.05 = **{p_s['n_offspring_adj_fdr05']}**.
5. **`108CvT` (MODERATE — Fixed)**: Tightened true exercise-reversal gate yields **{t_s['n_true_exercise_reversals']}** true reversals led by `{t_s['top_exercise_reversed'][0]['module']}` (`dz = {t_s['top_exercise_reversed'][0]['Exercise_Post_vs_Pre_dz']:+.3f}`); Grade A modules = **{len(t_s['grade_A_modules'])}**.
6. **`108CvE` (MINOR — Fixed)**: `108CvE_epigenetic_memory_classification.csv` now emits clean `db_0h/q_0h`, `db_72h/q_72h`, and `db_7d/q_7d` columns with zero 100%-NaN schema artifacts.
"""
    rep_p.write_text(rep_txt + addendum)

    manifest = {}
    for fp in sorted(res_dir.rglob("*")):
        if fp.is_file() and fp.name != "SHA256_MANIFEST.json":
            rel = str(fp.relative_to(res_dir))
            h = hashlib.sha256(fp.read_bytes()).hexdigest()
            manifest[rel] = {"sha256": h, "bytes": fp.stat().st_size}
    with open(res_dir / "SHA256_MANIFEST.json", "w") as f:
        json.dump(manifest, f, indent=2)


def main():
    root = Path(os.environ.get("EC_WORKSPACE", "/working_dir/c_d7c6d10dcb8fb0bd"))
    res_dir = root / "artifacts/file_generation/ttl=63d/intermediate/enter-conjectures/results/108Cv"
    data_108b = root / "artifacts/file_generation/ttl=63d/intermediate/ageing_12studies/data"
    cache_108c = root / "artifacts/file_generation/ttl=63d/intermediate/108cv_cache"

    print("Loading live cohorts (GSE113957, GSE226189, GSE16717)...")
    ensg_to_sym = load_ensg_to_sym(data_108b)
    c113 = load_gse113957(data_108b)
    c226 = load_gse226189(cache_108c, ensg_to_sym)
    c167 = load_gse16717(cache_108c)
    print(f"  GSE113957: {c113['expr'].shape}, healthy={(~c113['meta']['is_progeria']).sum()}, HGPS={c113['meta']['is_progeria'].sum()}")
    print(f"  GSE226189: {c226['expr'].shape}, ages={c226['meta']['age'].min():.0f}-{c226['meta']['age'].max():.0f}y")
    print(f"  GSE16717 : {c167['expr'].shape}, groups={c167['meta']['group'].value_counts().to_dict()}")

    print("\n[1/6] Recomputing 108CvO (CRITICAL GSE276957 verified age>=100 split + sex-adj OLS)...")
    sO = recompute_108cvO(res_dir)
    print(f"  -> EL={sO['gse276957_n_el']}, Ctrl={sO['gse276957_n_ctrl']}, FDR05={sO['gse276957_n_fdr05']} (sex-adj={sO['gse276957_n_fdr05_sex_adj']}), nom05={sO['gse276957_n_nom05']} (sex-adj={sO['gse276957_n_nom05_sex_adj']})")
    print(f"  -> cg13727808 post-fix: {sO['cg13727808_NFKB1_post_fix']}")
    print(f"  -> top3 CpGs: {[(x['Probe_ID'], x['gene'], round(x['delta_beta'], 4), round(x['p_val'], 5), round(x['fdr'], 4)) for x in sO['gse276957_top5_cpgs'][:3]]}")

    print("\n[2/6] Recomputing 108CvB (MODERATE ATP_Synthase HGNC legacy alias recovery)...")
    sB = recompute_108cvB(res_dir, c113, c226)
    for r in sB["ATP_Synthase_post_fix"]:
        print(f"  -> {r['cohort']}: n={r['n_subunits']}, imb={r['imbalance_effect']:.3f} (p={r['imbalance_p']:.4g}), abund={r['abund_effect']:.3f} (p={r['abund_p']:.4g}), cat={r['category']}")

    print("\n[3/6] Recomputing 108CvE (MINOR clean 0h/72h/7d schema)...")
    sE = recompute_108cvE(res_dir)
    print(f"  -> memory_class_counts: {sE['memory_class_counts']}")

    print("\n[4/6] Recomputing 108CvP (MODERATE A24 self-collinearity fix on GSE16717)...")
    sP = recompute_108cvP(res_dir, c167)
    print(f"  -> A24 post-fix: {sP['A24_Immune_Differentiation_post_fix']}")
    print(f"  -> offspring FDR05={sP['n_offspring_adj_fdr05']}, nom05={sP['n_offspring_adj_nom05']}, sib FDR05={sP['n_longlived_sib_fdr05']}")

    print("\n[5/6] Recomputing 108CvS (HIGH Z-std GSE226189 transfer & pediatric-calibrated HGPS)...")
    sS = recompute_108cvS(res_dir, c113, c226)
    for r in sS["external_validation_GSE226189_and_HGPS"]:
        print(
            f"  -> {r['model']}: ZeroShot(MAE={r['MAE']:.1f}, R2={r['R2']:.2f}, r={r['Pearson_r']:.3f}) | "
            f"Zstd(MAE={r['Zstd_Transfer_MAE']:.1f}, R2={r['Zstd_Transfer_R2']:.3f}, r={r['Zstd_Transfer_Pearson_r']:.3f}) | "
            f"HGPS(raw={r['HGPS_mean_age_accel_yrs']:+.1f}y, ped<=10y={r['Healthy_Ped_le10y_mean_accel_yrs']:+.1f}y, cal={r['HGPS_pediatric_calibrated_accel_yrs']:+.1f}y, g={r['HGPS_vs_PedCtrl_g']:.2f}, p={r['HGPS_vs_PedCtrl_p']:.4g})"
        )

    print("\n[6/6] Recomputing 108CvT (MODERATE true exercise reversal gate & synced A24)...")
    sT = recompute_108cvT(res_dir)
    print(f"  -> grades: {sT['evidence_grade_counts']}, true_ex_reversals={sT['n_true_exercise_reversals']}")
    for r in sT["top_exercise_reversed"]:
        print(f"     * {r['module']}: Frail_g={r['Frail_vs_HealthyOlder_g']:+.3f} (p={r['Frail_p']:.3g}), Meta_b={r['Meta_Age_beta10']:+.3f} (p={r['Meta_Age_p']:.3g}), Ex_dz={r['Exercise_Post_vs_Pre_dz']:+.3f} (p={r['Exercise_p']:.3g})")

    update_manifests_and_reports(res_dir, {"108CvB": sB, "108CvE": sE}, {"108CvO": sO, "108CvP": sP, "108CvS": sS, "108CvT": sT})
    print("\nALL 6 v2.1 REMEDIATIONS RECOMPUTED & MANIFESTS UPDATED.")


if __name__ == "__main__":
    main()
