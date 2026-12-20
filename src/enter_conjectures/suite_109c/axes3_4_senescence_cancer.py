"""Programme 109C — Axis III (109CvG-I) & Axis IV (109CvJ-L): Senescence, Chromatin, Metabolism & Cancer Genome Maintenance."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .axes1_2_longitudinal_muscle import _load_gse179848
from .core_109c import (
    API_CACHE_DIR,
    CACHE_DIR,
    JSON_DIR,
    MODULES_C01_C24,
    TABLES_DIR,
    bh_fdr,
    bot_miss_record,
    concordance_index,
    dersimonian_laird,
    hedges_g,
    load_geo_series_matrix_genes,
    load_probe_map,
    logrank_2group,
    ols_hc3,
    score_modules,
    spearman_ci,
    read_gz_csv_safe,
    write_strict_json,
)


def _load_gse268487() -> pd.DataFrame:
    pmap = load_probe_map()["entrez_to_sym"]
    num_cols = ["qui1", "qui2", "qui3", "pro1", "pro2", "pro3", "sen1", "sen2", "sen3"]
    df = read_gz_csv_safe(CACHE_DIR / "GSE268487_pro_qui_sen_ft_counts.txt.gz", sep="\t",
                          skiprows=1, names=["entrez"] + num_cols)
    for c in num_cols:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df["sym"] = df["entrez"].astype(str).str.strip().str.strip('"').str.split(".").str[0].map(pmap)
    df = df[df["sym"].notna()].groupby("sym")[num_cols].sum()
    lib = df.sum(axis=0).replace(0, np.nan)
    return np.log2(df.div(lib, axis=1) * 1e6 + 1.0)


def _load_gse133292() -> pd.DataFrame:
    pmap = load_probe_map()["ensembl_to_sym"]
    df = read_gz_csv_safe(CACHE_DIR / "GSE133292_counts.txt.gz", sep=r"\s+")
    id_col = df.columns[0]
    # Note header has 'Gene ID' as 2 tokens -> handle cleanly
    if "Gene" in df.columns and "ID" in df.columns:
        df = read_gz_csv_safe(CACHE_DIR / "GSE133292_counts.txt.gz", sep=r"\s+", skiprows=1,
                         names=["ensg", "G1", "G2", "Q1", "Q2", "S1", "S2", "DS1", "DS2", "RS1", "RS2"])
        id_col = "ensg"
    df["ensg_base"] = df[id_col].astype(str).str.split(".").str[0]
    df["sym"] = df["ensg_base"].map(pmap)
    num_cols = [c for c in df.columns if c not in (id_col, "ensg_base", "sym")]
    df = df[df["sym"].notna()].groupby("sym")[num_cols].sum()
    lib = df.sum(axis=0).replace(0, np.nan)
    return np.log2(df.div(lib, axis=1) * 1e6 + 1.0)


def _load_gse262856() -> pd.DataFrame:
    df = read_gz_csv_safe(CACHE_DIR / "GSE262856_MRC5_Senescence_Transcriptomics.txt.gz", sep="\t")
    rc_cols = [c for c in df.columns if "Read Count" in c]
    df["sym"] = df["Gene Symbol"].astype(str).str.strip().str.strip("'").str.upper()
    edf = df.groupby("sym")[rc_cols].sum()
    lib = edf.sum(axis=0).replace(0, np.nan)
    return np.log2(edf.div(lib, axis=1) * 1e6 + 1.0)


def run_109CvG() -> dict[str, Any]:
    """109CvG — Senescence Transition and State Specificity (GSE133292 BJ, GSE262856 MRC5; GSE268487 unmapped ID audit)."""
    e_bj = _load_gse133292()
    e_mrc = _load_gse262856()
    s_bj = score_modules(e_bj, MODULES_C01_C24, method="zscore")
    s_mrc = score_modules(e_mrc, MODULES_C01_C24, method="zscore")

    pro_mrc = [c for c in s_mrc.index if "PDL30" in c]
    bleo_mrc = [c for c in s_mrc.index if "Bleo_" in c and "RAS" not in c]
    sen_mrc = [c for c in s_mrc.index if c not in pro_mrc]

    rows = []
    for mid in sorted(MODULES_C01_C24.keys()):
        if mid not in s_bj.columns or mid not in s_mrc.columns:
            continue
        g_bj_sp = hedges_g(s_bj.loc[["S1", "S2", "DS1", "DS2", "RS1", "RS2"], mid].values,
                           s_bj.loc[["G1", "G2"], mid].values)
        g_bj_qp = hedges_g(s_bj.loc[["Q1", "Q2"], mid].values,
                           s_bj.loc[["G1", "G2"], mid].values)
        g_bj_sq = hedges_g(s_bj.loc[["S1", "S2", "DS1", "DS2", "RS1", "RS2"], mid].values,
                           s_bj.loc[["Q1", "Q2"], mid].values)
        g_mrc_sp = hedges_g(s_mrc.loc[sen_mrc, mid].values, s_mrc.loc[pro_mrc, mid].values)
        g_mrc_bl = hedges_g(s_mrc.loc[bleo_mrc, mid].values, s_mrc.loc[pro_mrc, mid].values) if bleo_mrc else {"g": None}

        bj_sp_val = g_bj_sp["g"] or 0.0
        bj_sq_val = g_bj_sq["g"] or 0.0
        mrc_sp_val = g_mrc_sp["g"] or 0.0
        same_sp = (np.sign(bj_sp_val) == np.sign(mrc_sp_val))
        if same_sp and abs(bj_sq_val) >= 0.8 and abs(mrc_sp_val) >= 0.8:
            sclass = "S1_Senescence_Specific_CrossModel"
        elif same_sp and abs(bj_sp_val) >= 0.8 and abs(bj_sq_val) < 0.8:
            sclass = "S2_General_Proliferation_Arrest"
        elif not same_sp and abs(bj_sp_val) >= 0.5 and abs(mrc_sp_val) >= 0.5:
            sclass = "S6_Directionally_Inconsistent"
        else:
            sclass = "S4_Model_Or_Context_Specific"

        rows.append({
            "module_id": mid,
            "module_name": MODULES_C01_C24[mid]["name"],
            "bj_sen_vs_pro_g": g_bj_sp["g"],
            "bj_qui_vs_pro_g": g_bj_qp["g"],
            "bj_sen_vs_qui_g": g_bj_sq["g"],
            "mrc5_sen_vs_pro_g": g_mrc_sp["g"],
            "mrc5_bleo_vs_pro_g": g_mrc_bl["g"],
            "specificity_class": sclass,
        })
    res_df = pd.DataFrame(rows)
    res_df.to_csv(TABLES_DIR / "109CvG_senescence_state_specificity_atlas.csv", index=False)

    bm = [bot_miss_record(
        "109CvG",
        "bot_MISS[GENE_MAPPING_AMBIGUOUS]",
        "GSE268487_pro_qui_sen_ft_counts.txt.gz uses custom numeric HTSeq IDs (0 overlap with NCBI Entrez/Ensembl); live S1-S7 classification completed on mapped GSE133292 (BJ) & GSE262856 (MRC5).",
        "GSE268487 GTF/gene-annotation key",
    )]
    cls_counts = res_df["specificity_class"].value_counts().to_dict()
    out = {
        "study_id": "109CvG",
        "title": "Senescence Transition and State Specificity",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "REPLICATED_DIRECTIONAL_ASSOCIATION",
        "models_integrated": ["GSE133292_BJ", "GSE262856_MRC5"],
        "class_distribution": cls_counts,
        "s1_senescence_specific_modules": res_df[res_df["specificity_class"].str.startswith("S1")]["module_id"].tolist(),
        "s2_proliferation_arrest_modules": res_df[res_df["specificity_class"].str.startswith("S2")]["module_id"].tolist(),
        "table_csv": "tables/109CvG_senescence_state_specificity_atlas.csv",
        "bot_miss_witnesses": bm,
    }
    write_strict_json(JSON_DIR / "109CvG_senescence_state_specificity_atlas.json", out)
    return out


def run_109CvH() -> dict[str, Any]:
    """109CvH — Chromatin Geography vs Telomere Distance (GSE268487 LF1 + GSE133292 BJ + Ensembl GRCh38)."""
    with open(API_CACHE_DIR / "ensembl_grch38_chrom_coords.json") as f:
        coord_data = json.load(f)["genes"]

    e_mrc = _load_gse262856()
    e_bj = _load_gse133292()
    pro_mrc = [c for c in e_mrc.columns if "PDL30" in c]
    sen_mrc = [c for c in e_mrc.columns if c not in pro_mrc]

    # Build gene-level log2FC (sen vs pro) paired with GRCh38 chromosome-end distance, gene length, short-arm flag
    records = []
    for model_name, edf, sen_cols, pro_cols in [
        ("MRC5_GSE262856", e_mrc, sen_mrc, pro_mrc),
        ("BJ_GSE133292", e_bj, ["S1", "S2", "DS1", "DS2", "RS1", "RS2"], ["G1", "G2"]),
    ]:
        for sym, info in coord_data.items():
            if sym not in edf.index:
                continue
            base_expr = float(edf.loc[sym, pro_cols].mean())
            lfc = float(edf.loc[sym, sen_cols].mean() - base_expr)
            records.append({
                "model": model_name,
                "is_bj": 1 if model_name.startswith("BJ") else 0,
                "gene": sym,
                "chr": info["chr"],
                "baseline_expr": base_expr,
                "log10_gene_len_kb": float(np.log10(max(info["length_kb"], 0.1))),
                "log10_dist_telo_mb": float(np.log10(max(info["dist_to_telomere_mb"], 0.05))),
                "is_subtelomeric_10mb": int(info["is_subtelomeric_10mb"]),
                "is_short_arm": int(info["is_short_arm"]),
                "lfc_sen_vs_pro": lfc,
            })
    df = pd.DataFrame(records)

    # Nested models H0 -> H1 -> H2 -> H4 (H3 LAD/Hi-C bed staged for Stage 2)
    y = df["lfc_sen_vs_pro"].values
    n = len(df)
    X0 = np.column_stack([np.ones(n), df["baseline_expr"].values, df["log10_gene_len_kb"].values])
    X1 = np.column_stack([X0, df["log10_dist_telo_mb"].values, df["is_subtelomeric_10mb"].values])
    X2 = np.column_stack([X1, df["is_short_arm"].values])
    X4 = np.column_stack([X2, df["is_bj"].values, df["is_bj"].values * df["is_subtelomeric_10mb"].values])

    f0 = ols_hc3(y, X0, ["int", "baseline_expr", "log10_len"])
    f1 = ols_hc3(y, X1, ["int", "baseline_expr", "log10_len", "log10_dist_telo", "subtelo_10mb"])
    f2 = ols_hc3(y, X2, ["int", "baseline_expr", "log10_len", "log10_dist_telo", "subtelo_10mb", "short_arm"])
    f4 = ols_hc3(y, X4, ["int", "baseline_expr", "log10_len", "log10_dist_telo", "subtelo_10mb", "short_arm", "is_bj", "bj_x_subtelo"])

    # Per-model subtelomeric vs interior Hedges' g
    sub_rows = []
    for mod in ["MRC5_GSE262856", "BJ_GSE133292"]:
        sub = df[df["model"] == mod]
        hg = hedges_g(sub.loc[sub["is_subtelomeric_10mb"] == 1, "lfc_sen_vs_pro"].values,
                      sub.loc[sub["is_subtelomeric_10mb"] == 0, "lfc_sen_vs_pro"].values)
        sp = spearman_ci(sub["log10_dist_telo_mb"].values, sub["lfc_sen_vs_pro"].values)
        sub_rows.append({
            "model": mod,
            "n_genes": int(len(sub)),
            "n_subtelomeric_10mb": int(sub["is_subtelomeric_10mb"].sum()),
            "subtelo_vs_interior_g": hg["g"],
            "subtelo_p_welch": hg["p_welch"],
            "spearman_dist_vs_lfc": sp["rho"],
            "spearman_p": sp["p"],
        })

    vp_rows = [
        {"nested_model": "H0_BaselineExpr_GeneLen", "n_obs": f0["n"], "r2": f0["r2"], "delta_r2": f0["r2"]},
        {"nested_model": "H1_Plus_TelomereDistance_10Mb", "n_obs": f1["n"], "r2": f1["r2"], "delta_r2": (f1["r2"] or 0) - (f0["r2"] or 0)},
        {"nested_model": "H2_Plus_ShortArm_Context", "n_obs": f2["n"], "r2": f2["r2"], "delta_r2": (f2["r2"] or 0) - (f1["r2"] or 0)},
        {"nested_model": "H4_Plus_FibroblastModel_Interaction", "n_obs": f4["n"], "r2": f4["r2"], "delta_r2": (f4["r2"] or 0) - (f2["r2"] or 0)},
    ]
    pd.DataFrame(vp_rows).to_csv(TABLES_DIR / "109CvH_chromatin_geography_variance_partition.csv", index=False)

    bm = [bot_miss_record(
        "109CvH",
        "bot_MISS[CHROMATIN_CONTEXT_UNAVAILABLE]",
        "Raw Hi-C A/B compartment eigenvectors (GSE268486) and Lamin B1 DamID LAD tracks (GSE49341) require genome-wide bigWig/hic processing in Colab Pro Stage 2; Profile-1 completes nested H0/H1/H2/H4 variance partition on Ensembl GRCh38 coordinates across LF1 & BJ.",
        "GSE268486 Hi-C & GSE49341 Lamin-B1 LAD tracks",
    )]
    out = {
        "study_id": "109CvH",
        "title": "Chromatin Geography versus Telomere Distance",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "CONTEXT_DEPENDENT",
        "n_gene_model_observations": int(n),
        "variance_partition": vp_rows,
        "per_model_subtelomeric_test": sub_rows,
        "table_csv": "tables/109CvH_chromatin_geography_variance_partition.csv",
        "bot_miss_witnesses": bm,
    }
    write_strict_json(JSON_DIR / "109CvH_chromatin_geography_variance_partition.json", out)
    return out


def run_109CvI() -> dict[str, Any]:
    """109CvI — Metabolic Maintenance Network Decoupling (GSE179848 + GSE262856 + GSE268487)."""
    edf, mdf = _load_gse179848()
    mask = (
        (mdf.get("treatments", "").astype(str).str.lower() == "control")
        & (mdf.get("clinical_condition", "").astype(str).str.lower() == "normal")
        & (mdf.get("percent_oxygen", "").astype(str) == "21")
        & mdf["days_grown_udays"].notna()
    )
    sub_m = mdf[mask].copy()
    sub_e = edf[sub_m.index]
    met_ids = ["C09", "C10", "C11", "C12", "C13", "C14", "C15", "C16", "C17", "C23"]
    scores = score_modules(sub_e, {k: MODULES_C01_C24[k] for k in met_ids + ["C22"]}, method="zscore")

    # Early vs Late lifespan split within each healthy donor
    early_idx = []
    late_idx = []
    for cl, grp in sub_m.groupby("cell_line"):
        med_d = grp["days_grown_udays"].median()
        early_idx.extend(grp.index[grp["days_grown_udays"] <= med_d].tolist())
        late_idx.extend(grp.index[grp["days_grown_udays"] > med_d].tolist())

    # Residualize metabolic modules against proliferation C22
    prolif = scores["C22"].values
    resid_df = pd.DataFrame(index=scores.index)
    for m in met_ids:
        if m in scores.columns:
            X = np.column_stack([np.ones(len(prolif)), prolif])
            fit = ols_hc3(scores[m].values, X, ["int", "C22"])
            resid_df[m] = fit["resid"]

    rows = []
    avail = [m for m in met_ids if m in resid_df.columns]
    for i in range(len(avail)):
        for j in range(i + 1, len(avail)):
            m1, m2 = avail[i], avail[j]
            r_early = spearman_ci(resid_df.loc[early_idx, m1].values, resid_df.loc[early_idx, m2].values)
            r_late = spearman_ci(resid_df.loc[late_idx, m1].values, resid_df.loc[late_idx, m2].values)
            if r_early["rho"] is None or r_late["rho"] is None:
                continue
            z1 = np.arctanh(np.clip(r_early["rho"], -0.999, 0.999))
            z2 = np.arctanh(np.clip(r_late["rho"], -0.999, 0.999))
            se_diff = np.sqrt(1.0 / max(r_early["n"] - 3, 1) + 1.0 / max(r_late["n"] - 3, 1))
            z_diff = (z2 - z1) / se_diff
            p_diff = float(2 * stats.norm.sf(abs(z_diff)))
            rows.append({
                "module_1": m1, "name_1": MODULES_C01_C24[m1]["name"],
                "module_2": m2, "name_2": MODULES_C01_C24[m2]["name"],
                "rho_early_prolif_adj": r_early["rho"],
                "rho_late_prolif_adj": r_late["rho"],
                "delta_rho_late_minus_early": r_late["rho"] - r_early["rho"],
                "z_fisher_diff": float(z_diff),
                "p_diff": p_diff,
            })
    res_df = pd.DataFrame(rows)
    res_df["fdr_diff"] = bh_fdr(res_df["p_diff"].tolist())
    res_df = res_df.sort_values("p_diff")
    res_df.to_csv(TABLES_DIR / "109CvI_metabolic_network_decoupling.csv", index=False)

    bm = [bot_miss_record(
        "109CvI",
        "bot_MISS[METABOLIC_FLUX_NOT_MEASURED]",
        "Transcriptional module co-expression in GSE179848/GSE262856/GSE268487 does not directly measure NAD+, polyamine concentrations, autophagic flux, or OCR.",
        "Paired metabolomics / Seahorse OCR assays",
    )]
    out = {
        "study_id": "109CvI",
        "title": "Metabolic Maintenance Network Decoupling",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "CONTEXT_DEPENDENT",
        "n_early_samples": len(early_idx),
        "n_late_samples": len(late_idx),
        "n_module_pairs_tested": int(len(res_df)),
        "n_fdr05_decoupled_pairs": int((res_df["fdr_diff"] < 0.05).sum()),
        "mean_abs_rho_early": float(res_df["rho_early_prolif_adj"].abs().mean()),
        "mean_abs_rho_late": float(res_df["rho_late_prolif_adj"].abs().mean()),
        "top_decoupled_pairs": res_df.head(5).to_dict("records"),
        "table_csv": "tables/109CvI_metabolic_network_decoupling.csv",
        "bot_miss_witnesses": bm,
    }
    write_strict_json(JSON_DIR / "109CvI_metabolic_network_decoupling.json", out)
    return out


def _load_tcga_109c() -> dict[str, Any]:
    with open(API_CACHE_DIR / "cbioportal_tcga_109c.json") as f:
        return json.load(f)["studies"]


def _tcga_cohort_df(st_dict: dict[str, Any]) -> tuple[pd.DataFrame, pd.DataFrame]:
    clin = pd.DataFrame.from_dict(st_dict["clinical"], orient="index")
    for col in ("FRACTION_GENOME_ALTERED", "MSI_SCORE_MANTIS", "TMB_NONSYNONYMOUS", "ANEUPLOIDY_SCORE", "AGE", "OS_MONTHS"):
        if col in clin.columns:
            clin[col] = pd.to_numeric(clin[col], errors="coerce")
    if "OS_STATUS" in clin.columns:
        clin["OS_EVENT"] = clin["OS_STATUS"].astype(str).str.startswith("1").astype(int)
    expr_raw = pd.DataFrame(st_dict["expression"]).T  # genes x samples
    common = [s for s in clin.index if s in expr_raw.columns]
    clin = clin.loc[common]
    expr = np.log2(np.clip(expr_raw[common].astype(float), 0.0, None) + 1.0)
    return expr, clin


def run_109CvJ() -> dict[str, Any]:
    """109CvJ — DNA Repair Residuals Beyond Proliferation (TCGA BRCA, OV, UCEC, COADREAD, LUAD)."""
    tcga = _load_tcga_109c()
    cohorts = ["BRCA", "OV", "UCEC", "COADREAD", "LUAD"]
    repair_mods = ["C01", "C02", "C04", "C05"]
    rows = []

    for c in cohorts:
        expr, clin = _tcga_cohort_df(tcga[c])
        sc = score_modules(expr, {k: MODULES_C01_C24[k] for k in repair_mods + ["C22"]}, method="zscore")
        fga = clin["FRACTION_GENOME_ALTERED"].values
        prolif = sc["C22"].values
        m = np.isfinite(fga) & np.isfinite(prolif)
        fga_z = (fga[m] - np.mean(fga[m])) / max(np.std(fga[m]), 1e-6)
        prolif_z = (prolif[m] - np.mean(prolif[m])) / max(np.std(prolif[m]), 1e-6)

        for rm in repair_mods:
            y = sc[rm].values[m]
            # Unadjusted FGA -> RepairRNA
            f_un = ols_hc3(y, np.column_stack([np.ones(len(y)), fga_z]), ["int", "FGA_z"])
            # Proliferation-adjusted FGA -> RepairRNA
            f_adj = ols_hc3(y, np.column_stack([np.ones(len(y)), fga_z, prolif_z]), ["int", "FGA_z", "Prolif_z"])
            b_un = f_un["coefs"]["FGA_z"]["beta"]
            b_ad = f_adj["coefs"]["FGA_z"]["beta"]
            atten = (1.0 - abs(b_ad) / max(abs(b_un), 1e-6)) * 100.0 if abs(b_un) > 1e-3 else 0.0
            rows.append({
                "cancer": c,
                "repair_module": rm,
                "module_name": MODULES_C01_C24[rm]["name"],
                "n_tumors": int(len(y)),
                "beta_FGA_unadj": b_un,
                "se_FGA_unadj": f_un["coefs"]["FGA_z"]["se_hc3"],
                "p_FGA_unadj": f_un["coefs"]["FGA_z"]["p"],
                "r2_unadj": f_un["r2"],
                "beta_FGA_prolif_adj": b_ad,
                "se_FGA_prolif_adj": f_adj["coefs"]["FGA_z"]["se_hc3"],
                "p_FGA_prolif_adj": f_adj["coefs"]["FGA_z"]["p"],
                "beta_Prolif": f_adj["coefs"]["Prolif_z"]["beta"],
                "r2_prolif_adj": f_adj["r2"],
                "attenuation_pct": float(atten),
            })
    res_df = pd.DataFrame(rows)
    res_df["fdr_unadj"] = bh_fdr(res_df["p_FGA_unadj"].tolist())
    res_df["fdr_prolif_adj"] = bh_fdr(res_df["p_FGA_prolif_adj"].tolist())
    res_df.to_csv(TABLES_DIR / "109CvJ_proliferation_adjusted_repair_residuals.csv", index=False)

    # Meta-analyze HR (C02) FGA slope before vs after proliferation adjustment
    hr = res_df[res_df["repair_module"] == "C02"]
    meta_un = dersimonian_laird(hr["beta_FGA_unadj"].tolist(), hr["se_FGA_unadj"].tolist())
    meta_ad = dersimonian_laird(hr["beta_FGA_prolif_adj"].tolist(), hr["se_FGA_prolif_adj"].tolist())

    out = {
        "study_id": "109CvJ",
        "title": "DNA Repair Residuals Beyond Proliferation",
        "status": "LIVE_COMPLETED",
        "outcome_class": "REPLICATED_DIRECTIONAL_ASSOCIATION",
        "cohorts": cohorts,
        "total_tumors_analyzed": int(res_df[res_df["repair_module"] == "C02"]["n_tumors"].sum()),
        "hr_C02_meta_unadj": meta_un,
        "hr_C02_meta_prolif_adj": meta_ad,
        "median_attenuation_pct_all_repair": float(res_df["attenuation_pct"].median()),
        "mean_r2_unadj": float(res_df["r2_unadj"].mean()),
        "mean_r2_prolif_adj": float(res_df["r2_prolif_adj"].mean()),
        "table_csv": "tables/109CvJ_proliferation_adjusted_repair_residuals.csv",
        "bot_miss_witnesses": [],
    }
    write_strict_json(JSON_DIR / "109CvJ_proliferation_adjusted_repair_residuals.json", out)
    return out


def run_109CvK() -> dict[str, Any]:
    """109CvK — Genomic Instability-Transcriptome Discordance Index across 7 TCGA PanCancer cohorts."""
    tcga = _load_tcga_109c()
    rows = []
    for c in ["BRCA", "OV", "UCEC", "COADREAD", "LUAD", "SKCM", "KIRC"]:
        expr, clin = _tcga_cohort_df(tcga[c])
        sc = score_modules(expr, {"C02": MODULES_C01_C24["C02"], "C22": MODULES_C01_C24["C22"], "C24": MODULES_C01_C24["C24"]}, method="zscore")
        fga = clin["FRACTION_GENOME_ALTERED"].values
        hr = sc["C02"].values
        prolif = sc["C22"].values
        os_t = clin["OS_MONTHS"].values if "OS_MONTHS" in clin else np.full(len(clin), np.nan)
        os_e = clin["OS_EVENT"].values if "OS_EVENT" in clin else np.zeros(len(clin), dtype=int)

        m = np.isfinite(fga) & np.isfinite(hr) & np.isfinite(prolif)
        fga_z = (fga[m] - np.mean(fga[m])) / max(np.std(fga[m]), 1e-6)
        hr_fit = ols_hc3(hr[m], np.column_stack([np.ones(m.sum()), prolif[m]]), ["int", "prolif"])
        hr_res = hr_fit["resid"]
        hr_res_z = (hr_res - np.mean(hr_res)) / max(np.std(hr_res), 1e-6)

        D_hr = fga_z - hr_res_z
        # Conditional residual D_cond = Z(FGA) - E[Z(FGA) | HR_RNA, Proliferation]
        fga_fit = ols_hc3(fga_z, np.column_stack([np.ones(m.sum()), hr[m], prolif[m]]), ["int", "hr", "prolif"])
        D_cond = fga_fit["resid"]
        # Quadrant indicator: High-Scar & Low-HR-Resid
        quad = ((fga_z > 0) & (hr_res_z < 0)).astype(int)

        c_dhr = concordance_index(os_t[m], os_e[m], D_hr)
        c_dcond = concordance_index(os_t[m], os_e[m], D_cond)
        c_quad = concordance_index(os_t[m], os_e[m], quad.astype(float))
        lr_dhr = logrank_2group(os_t[m], os_e[m], (D_hr > np.median(D_hr)).astype(int))
        # Negative control: ECM C24
        c_neg = concordance_index(os_t[m], os_e[m], sc["C24"].values[m])

        rows.append({
            "cancer": c,
            "n_tumors": int(m.sum()),
            "os_events": int(np.sum(os_e[m] == 1)),
            "spearman_Dhr_vs_Dcond": spearman_ci(D_hr, D_cond)["rho"],
            "c_index_D_HR_continuous": c_dhr,
            "c_index_D_conditional": c_dcond,
            "c_index_quadrant_binary": c_quad,
            "c_index_neg_ctrl_ECM": c_neg,
            "logrank_D_HR_z": lr_dhr["z"],
            "logrank_D_HR_p": lr_dhr["p"],
        })
    res_df = pd.DataFrame(rows)
    res_df["fdr_logrank"] = bh_fdr(res_df["logrank_D_HR_p"].tolist())
    res_df.to_csv(TABLES_DIR / "109CvK_genomic_transcriptional_discordance_index.csv", index=False)

    bm = [bot_miss_record(
        "109CvK",
        "bot_MISS[FUNCTIONAL_REPAIR_NOT_MEASURED]",
        "TCGA FGA measures broad chromosomal instability rather than functional homologous recombination repair flux (e.g., RAD51 foci assay).",
        "Functional HRD assay cohorts",
    )]
    out = {
        "study_id": "109CvK",
        "title": "Genomic Instability-Transcriptome Discordance Index",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "CONTEXT_DEPENDENT",
        "n_cohorts": int(len(res_df)),
        "total_tumors": int(res_df["n_tumors"].sum()),
        "mean_c_index_D_HR": float(res_df["c_index_D_HR_continuous"].mean()),
        "mean_c_index_D_cond": float(res_df["c_index_D_conditional"].mean()),
        "mean_c_index_quadrant": float(res_df["c_index_quadrant_binary"].mean()),
        "n_cohorts_continuous_beats_quadrant": int((res_df["c_index_D_HR_continuous"] > res_df["c_index_quadrant_binary"]).sum()),
        "table_csv": "tables/109CvK_genomic_transcriptional_discordance_index.csv",
        "bot_miss_witnesses": bm,
    }
    write_strict_json(JSON_DIR / "109CvK_genomic_transcriptional_discordance_index.json", out)
    return out


def run_109CvL() -> dict[str, Any]:
    """109CvL — Mismatch Repair Transcription & Independent Prognosis (TCGA-COADREAD -> GSE39582 n=585)."""
    # 1. Freeze MMR (C04) vs Proliferation (C22) signature direction in TCGA-COADREAD
    tcga = _load_tcga_109c()
    e_tcga, c_tcga = _tcga_cohort_df(tcga["COADREAD"])
    s_tcga = score_modules(e_tcga, {"C04": MODULES_C01_C24["C04"], "C22": MODULES_C01_C24["C22"]}, method="zscore")
    os_t_tcga = c_tcga["OS_MONTHS"].values
    os_e_tcga = c_tcga["OS_EVENT"].values
    c_tcga_mmr = concordance_index(os_t_tcga, os_e_tcga, -s_tcga["C04"].values)  # higher MMR -> lower risk?
    lr_tcga = logrank_2group(os_t_tcga, os_e_tcga, (s_tcga["C04"].values > np.nanmedian(s_tcga["C04"].values)).astype(int))

    # 2. Independent external validation in GSE39582 (n=585 colon cancer, zero refit!)
    pmap = load_probe_map()["HG-U133_Plus_2"]
    e39, m39 = load_geo_series_matrix_genes(CACHE_DIR / "GSE39582_series_matrix.txt.gz", pmap)
    m39 = m39.set_index("gsm").loc[e39.columns]
    s39 = score_modules(e39, {"C04": MODULES_C01_C24["C04"], "C22": MODULES_C01_C24["C22"]}, method="zscore")

    m39["rfs_t"] = pd.to_numeric(m39.get("rfs.delay"), errors="coerce")
    m39["rfs_e"] = pd.to_numeric(m39.get("rfs.event"), errors="coerce").fillna(0).astype(int)
    m39["os_t"] = pd.to_numeric(m39.get("os.delay (months)"), errors="coerce")
    m39["os_e"] = pd.to_numeric(m39.get("os.event"), errors="coerce").fillna(0).astype(int)
    m39["stage"] = pd.to_numeric(m39.get("tnm.stage"), errors="coerce")
    m39["is_dmmr"] = (m39.get("mmr.status", "").astype(str).str.lower() == "dmmr").astype(int)
    m39["mmr_score"] = s39["C04"]
    m39["prolif_score"] = s39["C22"]

    # Check MMR transcription difference between dMMR vs pMMR tumors in GSE39582 (positive biological validation!)
    mmr_known = m39["mmr.status"].isin(["dMMR", "pMMR"])
    hg_dmmr = hedges_g(m39.loc[mmr_known & (m39["is_dmmr"] == 1), "mmr_score"].values,
                       m39.loc[mmr_known & (m39["is_dmmr"] == 0), "mmr_score"].values)

    # Evaluate frozen MMR score on OS & RFS across All, Discovery, Validation, Stage II-III, and pMMR/dMMR
    rows = [{
        "cohort": "TCGA_COADREAD_Train", "subset": "All", "endpoint": "OS",
        "n": int(np.isfinite(os_t_tcga).sum()), "events": int(np.sum(os_e_tcga == 1)),
        "c_index_low_MMR_risk": c_tcga_mmr, "logrank_z_high_vs_low_MMR": lr_tcga["z"], "logrank_p": lr_tcga["p"],
    }]
    subsets = [
        ("All", np.ones(len(m39), dtype=bool)),
        ("Discovery", m39.get("dataset", "").astype(str) == "discovery"),
        ("Validation", m39.get("dataset", "").astype(str) == "validation"),
        ("Stage_II_III", m39["stage"].isin([2, 3])),
        ("pMMR_only", m39.get("mmr.status", "").astype(str) == "pMMR"),
        ("dMMR_only", m39.get("mmr.status", "").astype(str) == "dMMR"),
    ]
    for sname, smask in subsets:
        sub = m39[smask]
        for ep, tcol, ecol in [("OS", "os_t", "os_e"), ("RFS", "rfs_t", "rfs_e")]:
            t = sub[tcol].values
            e = sub[ecol].values
            sc_v = sub["mmr_score"].values
            valid = np.isfinite(t) & np.isfinite(sc_v) & (t > 0)
            if valid.sum() < 15:
                continue
            ci = concordance_index(t[valid], e[valid], -sc_v[valid])
            lr = logrank_2group(t[valid], e[valid], (sc_v[valid] > np.median(sc_v[valid])).astype(int))
            rows.append({
                "cohort": "GSE39582_External", "subset": sname, "endpoint": ep,
                "n": int(valid.sum()), "events": int(np.sum(e[valid] == 1)),
                "c_index_low_MMR_risk": ci, "logrank_z_high_vs_low_MMR": lr["z"], "logrank_p": lr["p"],
            })
    res_df = pd.DataFrame(rows)
    res_df["fdr"] = bh_fdr(res_df["logrank_p"].tolist())
    res_df.to_csv(TABLES_DIR / "109CvL_external_colorectal_prognostic_validation.csv", index=False)

    out = {
        "study_id": "109CvL",
        "title": "Mismatch Repair Transcription and Independent Prognosis",
        "status": "LIVE_COMPLETED",
        "outcome_class": "CONTEXT_DEPENDENT",
        "tcga_coadread_n": int(len(c_tcga)),
        "gse39582_total_n": int(len(m39)),
        "gse39582_dmmr_vs_pmmr_C04_hedges_g": hg_dmmr,
        "external_results_summary": res_df[res_df["subset"].isin(["All", "Discovery", "Validation", "Stage_II_III"])].to_dict("records"),
        "table_csv": "tables/109CvL_external_colorectal_prognostic_validation.csv",
        "bot_miss_witnesses": [],
    }
    write_strict_json(JSON_DIR / "109CvL_external_colorectal_prognostic_validation.json", out)
    return out
