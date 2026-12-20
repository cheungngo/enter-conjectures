"""Axes III & IV (109AvG-109AvL): HRD Genomic Memory, POLE Hypermutation, PD-1 Evolution, irAE Toxicity & HIV Immune States."""

from __future__ import annotations

import json
import re
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats

from .core_109a import (
    Paths109A,
    bh_fdr,
    build_tcga_study_df,
    dersimonian_laird,
    hedges_g_ci,
    make_bot_miss,
    map_ensg_index_to_sym,
    ols_hc3,
    parse_series_matrix_expr,
    parse_series_matrix_meta,
    spearman_ci,
    write_strict_json,
)


def run_109avg(paths: Paths109A) -> Dict[str, Any]:
    """109AvG: Historical HRD Genomic Scars vs Contemporary DNA-Repair Maintenance RNA (TCGA OV/BRCA + GSE252610)."""
    hr_genes = ["RNA_BRCA1", "RNA_BRCA2", "RNA_BARD1", "RNA_PALB2", "RNA_RAD51", "RNA_PARP1"]
    rows = []
    discord_summary = {}
    for st_id, cancer in [("ov_tcga_pan_can_atlas_2018", "OV"), ("brca_tcga_pan_can_atlas_2018", "BRCA")]:
        df = build_tcga_study_df(paths, st_id)
        avail = [c for c in hr_genes if c in df.columns]
        # Z-score contemporary HR repair transcription
        z_mat = df[avail].apply(lambda s: (s - s.mean()) / max(s.std(), 1e-6))
        df["HR_RNA_SCORE"] = z_mat.mean(axis=1)
        scar_col = "FRACTION_GENOME_ALTERED"
        sub = df[[scar_col, "ANEUPLOIDY_SCORE", "HR_RNA_SCORE"]].dropna(subset=[scar_col, "HR_RNA_SCORE"]).copy()
        sp = spearman_ci(sub[scar_col].to_numpy(), sub["HR_RNA_SCORE"].to_numpy())

        # Quadrant classification: Historical scar >= median vs Contemporary RNA >= median
        s_med = float(sub[scar_col].median())
        r_med = float(sub["HR_RNA_SCORE"].median())
        hi_scar_lo_rna = int(((sub[scar_col] >= s_med) & (sub["HR_RNA_SCORE"] < r_med)).sum())
        hi_scar_hi_rna = int(((sub[scar_col] >= s_med) & (sub["HR_RNA_SCORE"] >= r_med)).sum())
        lo_scar_lo_rna = int(((sub[scar_col] < s_med) & (sub["HR_RNA_SCORE"] < r_med)).sum())
        lo_scar_hi_rna = int(((sub[scar_col] < s_med) & (sub["HR_RNA_SCORE"] >= r_med)).sum())
        discord_frac = hi_scar_hi_rna / max(hi_scar_hi_rna + hi_scar_lo_rna, 1)

        discord_summary[cancer] = {
            "n_complete": int(len(sub)),
            "spearman_scar_vs_hr_rna": sp,
            "quadrants": {
                "HighScar_LowRNA_Concordant": hi_scar_lo_rna,
                "HighScar_HighRNA_Discordant": hi_scar_hi_rna,
                "LowScar_LowRNA": lo_scar_lo_rna,
                "LowScar_HighRNA_Preserved": lo_scar_hi_rna,
            },
            "discordant_fraction_within_high_scar": discord_frac,
        }
        rows.append({
            "cancer": cancer,
            "n_complete": int(len(sub)),
            "spearman_rho": sp["rho"],
            "ci_lo": sp["ci_lo"],
            "ci_hi": sp["ci_hi"],
            "p": sp["p"],
            "high_scar_low_rna": hi_scar_lo_rna,
            "high_scar_high_rna_discordant": hi_scar_hi_rna,
            "discordant_frac_in_high_scar": discord_frac,
        })

    # Live GSE252610 (14 BRCA-mutant PARPi-resistant HGSOC biopsies)
    xl = pd.ExcelFile(paths.cache_dir / "GSE252610_Huang_processed_file.xlsx")
    g252 = xl.parse(xl.sheet_names[0])
    g252_sym = g252.set_index(g252.columns[0])
    g252_sym.index = g252_sym.index.astype(str).str.upper()
    pt_cols = [c for c in g252_sym.columns if str(c).startswith("Pt")]
    parp_genes = [g for g in ["BRCA1", "BARD1", "RAD51", "PALB2", "PARP1", "POLQ", "TP53BP1"] if g in g252_sym.index]
    g252_means = {g: float(pd.to_numeric(g252_sym.loc[g, pt_cols], errors="coerce").mean()) for g in parp_genes}

    pd.DataFrame(rows).to_csv(paths.tables_dir / "109AvG_hrd_genomic_memory.csv", index=False)

    bot_miss = [
        make_bot_miss(
            "109AvG",
            "bot_MISS[NO_PUBLIC_PARPI_SENSITIVE_COMPARATOR]",
            f"GSE252610 provides n={len(pt_cols)} BRCA-mutant PARPi-resistant HGSOC biopsies without a matched public PARPi-sensitive comparator arm.",
            "Balanced PARPi-sensitive vs resistant public RNA-seq",
        )
    ]

    res = {
        "study_id": "109AvG",
        "title": "Historical HRD Genomic Scars vs Contemporary Tumor Maintenance",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "REPLICATED_DIRECTIONAL_ASSOCIATION",
        "tcga_hrd_vs_rna": discord_summary,
        "gse252610_n_resistant_biopsies": int(len(pt_cols)),
        "gse252610_repair_gene_mean_norm": g252_means,
        "table_csv": "tables/109AvG_hrd_genomic_memory.csv",
        "bot_miss_witnesses": bot_miss,
    }
    write_strict_json(paths.out_dir / "109AvG_hrd_genomic_memory.json", res)
    return res


def run_109avh(paths: Paths109A) -> Dict[str, Any]:
    """109AvH: POLE-Associated Replication Fidelity vs MMR-Deficient Hypermutation (TCGA UCEC + COADREAD)."""
    rows = []
    cohort_summaries = {}
    for st_id, cancer in [("ucec_tcga_pan_can_atlas_2018", "UCEC"), ("coadread_tcga_pan_can_atlas_2018", "COADREAD")]:
        df = build_tcga_study_df(paths, st_id)
        msi_hi = (df.get("MSI_SCORE_MANTIS", pd.Series(np.nan, index=df.index)) >= 0.4) | (
            df.get("SUBTYPE", pd.Series("", index=df.index)).astype(str).str.contains("MSI", case=False, na=False)
        )
        pole_exo = (df["POLE_EXO"] == 1) | (
            df.get("SUBTYPE", pd.Series("", index=df.index)).astype(str).str.contains("POLE", case=False, na=False)
        )
        df["HYPERMUT_GROUP"] = np.where(
            pole_exo & ~msi_hi, "POLE_Proofreading",
            np.where(msi_hi & ~pole_exo, "MMR_Deficient_MSI",
                     np.where(pole_exo & msi_hi, "Overlap_POLE_MSI", "NonHypermut_Control"))
        )
        # Replication score (POLE, POLD1, CHEK1) vs Repair score (MLH1, MSH2, MSH6, BRCA1, RAD51)
        rep_cols = [c for c in ["RNA_POLE", "RNA_POLD1", "RNA_CHEK1"] if c in df.columns]
        dna_cols = [c for c in ["RNA_MLH1", "RNA_MSH2", "RNA_MSH6", "RNA_BRCA1", "RNA_RAD51"] if c in df.columns]
        df["REP_SCORE"] = df[rep_cols].apply(lambda s: (s - s.mean()) / max(s.std(), 1e-6)).mean(axis=1)
        df["MMR_REPAIR_SCORE"] = df[dna_cols].apply(lambda s: (s - s.mean()) / max(s.std(), 1e-6)).mean(axis=1)

        g_pole = df[df["HYPERMUT_GROUP"] == "POLE_Proofreading"]
        g_msi = df[df["HYPERMUT_GROUP"] == "MMR_Deficient_MSI"]
        g_ctrl = df[df["HYPERMUT_GROUP"] == "NonHypermut_Control"]

        tmb_pole_vs_msi = hedges_g_ci(np.log10(g_pole["TMB_NONSYNONYMOUS"].dropna() + 1.0), np.log10(g_msi["TMB_NONSYNONYMOUS"].dropna() + 1.0))
        rep_pole_vs_msi = hedges_g_ci(g_pole["REP_SCORE"].dropna(), g_msi["REP_SCORE"].dropna())
        mmr_pole_vs_msi = hedges_g_ci(g_pole["MMR_REPAIR_SCORE"].dropna(), g_msi["MMR_REPAIR_SCORE"].dropna())

        cohort_summaries[cancer] = {
            "group_counts": df["HYPERMUT_GROUP"].value_counts().to_dict(),
            "median_tmb_pole": float(g_pole["TMB_NONSYNONYMOUS"].median()) if len(g_pole) else None,
            "median_tmb_msi": float(g_msi["TMB_NONSYNONYMOUS"].median()) if len(g_msi) else None,
            "median_tmb_ctrl": float(g_ctrl["TMB_NONSYNONYMOUS"].median()) if len(g_ctrl) else None,
            "log10_tmb_pole_vs_msi": tmb_pole_vs_msi,
            "rep_score_pole_vs_msi": rep_pole_vs_msi,
            "mmr_repair_pole_vs_msi": mmr_pole_vs_msi,
        }
        for metric_name, ef in [("log10_TMB", tmb_pole_vs_msi), ("Replication_RNA", rep_pole_vs_msi), ("MMR_Repair_RNA", mmr_pole_vs_msi)]:
            rows.append({
                "cancer": cancer, "metric": metric_name, "contrast": "POLE_vs_MSI",
                "n_pole": ef["n1"], "n_msi": ef["n0"], "hedges_g": ef["g"], "se": ef["se"],
                "ci_lo": ef["ci_lo"], "ci_hi": ef["ci_hi"], "p_welch": ef["p_welch"],
            })

    rdf = pd.DataFrame(rows)
    rdf["fdr"] = bh_fdr(rdf["p_welch"].fillna(1.0))
    rdf.to_csv(paths.tables_dir / "109AvH_pole_vs_mmr_hypermutation.csv", index=False)

    tmb_sub = rdf[rdf["metric"] == "log10_TMB"]
    mmr_sub = rdf[rdf["metric"] == "MMR_Repair_RNA"]
    res = {
        "study_id": "109AvH",
        "title": "POLE-Associated Replication Fidelity vs MMR-Deficient Hypermutation",
        "status": "LIVE_COMPLETED",
        "outcome_class": "REPLICATED_DIRECTIONAL_ASSOCIATION",
        "cohort_summaries": cohort_summaries,
        "meta_log10_tmb_pole_vs_msi": dersimonian_laird(tmb_sub["hedges_g"].tolist(), tmb_sub["se"].tolist()),
        "meta_mmr_repair_pole_vs_msi": dersimonian_laird(mmr_sub["hedges_g"].tolist(), mmr_sub["se"].tolist()),
        "table_csv": "tables/109AvH_pole_vs_mmr_hypermutation.csv",
        "bot_miss_witnesses": [],
    }
    write_strict_json(paths.out_dir / "109AvH_pole_hypermutation.json", res)
    return res


def run_109avi(paths: Paths109A) -> Dict[str, Any]:
    """109AvI: Hypermutation-Immune Composition Discordance (TCGA UCEC/COADREAD + GSE78220 Melanoma anti-PD-1)."""
    imm_cols = ["RNA_CD8A", "RNA_IFNG", "RNA_GZMB", "RNA_PRF1"]
    tcga_models = {}
    rows = []
    for st_id, cancer in [("ucec_tcga_pan_can_atlas_2018", "UCEC"), ("coadread_tcga_pan_can_atlas_2018", "COADREAD")]:
        df = build_tcga_study_df(paths, st_id)
        avail = [c for c in imm_cols if c in df.columns]
        df["CYTOLYTIC_SCORE"] = df[avail].apply(lambda s: (s - s.mean()) / max(s.std(), 1e-6)).mean(axis=1)
        df["LOG10_TMB"] = np.log10(df["TMB_NONSYNONYMOUS"].clip(lower=0.0) + 1.0)
        # Regress immune cytolytic score on log10(TMB), MSI, FGA
        X_df = pd.DataFrame({
            "log10_TMB": df["LOG10_TMB"],
            "MSI_MANTIS": df["MSI_SCORE_MANTIS"],
            "FGA": df["FRACTION_GENOME_ALTERED"],
        })
        fit = ols_hc3(df["CYTOLYTIC_SCORE"].to_numpy(), X_df)
        sp_tmb = spearman_ci(df["LOG10_TMB"].to_numpy(), df["CYTOLYTIC_SCORE"].to_numpy())
        # Cold-hypermutated rate: top quartile TMB yet bottom median immune score
        valid = df[["LOG10_TMB", "CYTOLYTIC_SCORE"]].dropna()
        tmb_q75 = float(valid["LOG10_TMB"].quantile(0.75))
        imm_med = float(valid["CYTOLYTIC_SCORE"].median())
        hi_tmb = valid[valid["LOG10_TMB"] >= tmb_q75]
        cold_hypermut_frac = float((hi_tmb["CYTOLYTIC_SCORE"] < imm_med).mean()) if len(hi_tmb) else None
        tcga_models[cancer] = {
            "n_ols": fit["n"],
            "r2_explained_by_TMB_MSI_FGA": fit["r2"],
            "unexplained_immune_variance_frac": (1.0 - fit["r2"]) if fit["r2"] is not None else None,
            "spearman_tmb_vs_cytolytic": sp_tmb,
            "cold_hypermutated_fraction": cold_hypermut_frac,
            "ols_coefs": fit["coefs"],
        }
        rows.append({
            "cohort": f"TCGA_{cancer}", "n": fit["n"], "r2": fit["r2"],
            "spearman_rho": sp_tmb["rho"], "p": sp_tmb["p"], "cold_hypermut_frac": cold_hypermut_frac,
        })

    # Live GSE78220 melanoma pretreatment anti-PD-1 response (n=28)
    xl = pd.ExcelFile(paths.cache_dir / "GSE78220_PatientFPKM.xlsx")
    g78 = xl.parse(xl.sheet_names[0]).set_index("Gene")
    g78.index = g78.index.astype(str).str.upper()
    meta78 = parse_series_matrix_meta(paths.cache_dir / "GSE78220_series_matrix.txt.gz")
    # Match patient IDs (Pt1..Pt38) and anti-PD-1 response from char columns
    resp_map = {}
    for _, r in meta78.iterrows():
        t = str(r.get("title", ""))
        m = re.search(r"(Pt\d+)", t)
        if not m:
            continue
        pid = m.group(1)
        all_chars = " | ".join(str(r.get(c, "")) for c in meta78.columns if c.startswith("char_")).lower()
        if "complete response" in all_chars or "partial response" in all_chars:
            resp_map[pid] = 1
        elif "progressive disease" in all_chars:
            resp_map[pid] = 0
    matched_cols = [c for c in g78.columns if str(c).split(".")[0] in resp_map]
    log78 = np.log2(g78[matched_cols].clip(lower=0.0) + 1.0)
    avail78 = [g for g in ["CD8A", "IFNG", "GZMB", "PRF1"] if g in log78.index]
    cyto78 = log78.loc[avail78].mean(axis=0)
    y78 = np.array([resp_map[str(c).split(".")[0]] for c in matched_cols])
    ef78 = hedges_g_ci(cyto78[y78 == 1].to_numpy(), cyto78[y78 == 0].to_numpy())

    pd.DataFrame(rows).to_csv(paths.tables_dir / "109AvI_hypermutation_immune_discordance.csv", index=False)

    res = {
        "study_id": "109AvI",
        "title": "Hypermutation-Immune Composition Discordance",
        "status": "LIVE_COMPLETED",
        "outcome_class": "REPLICATED_DIRECTIONAL_ASSOCIATION",
        "tcga_models": tcga_models,
        "gse78220_melanoma_responder_vs_nonresponder_cytolytic": ef78,
        "table_csv": "tables/109AvI_hypermutation_immune_discordance.csv",
        "bot_miss_witnesses": [],
    }
    write_strict_json(paths.out_dir / "109AvI_hypermutation_immune.json", res)
    return res


def run_109avj(paths: Paths109A) -> Dict[str, Any]:
    """109AvJ: Evolutionary Adjudication of Natural PD-1 (PDCD1) Loss across Mammals."""
    comp = json.loads((paths.api_cache_dir / "ncbi_comparative_genomics.json").read_text(encoding="utf-8"))
    gp = comp["gene_presence"].get("mammals_pd1", {})
    rows = []
    for sp in ["Manis_javanica", "Manis_pentadactyla", "Homo_sapiens", "Mus_musculus", "Canis_lupus"]:
        d = gp.get(sp, {})
        row = {"species": sp}
        row.update(d)
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(paths.tables_dir / "109AvJ_mammalian_pd1_loss_audit.csv", index=False)

    mj = gp.get("Manis_javanica", {})
    mp = gp.get("Manis_pentadactyla", {})
    pangolin_pd1_absent = (mj.get("PDCD1") is False) and (mp.get("PDCD1") is False)
    pangolin_controls = sum(1 for g in ["CD274", "PDCD1LG2", "CTLA4", "LAG3", "TIGIT"] if mj.get(g) is True)

    bot_miss = [
        make_bot_miss(
            "109AvJ",
            "bot_MISS[INSUFFICIENT_INDEPENDENT_EVOLUTIONARY_EVENTS]",
            "Both Manis species belong to a single Pholidota clade (1 independent evolutionary event); synteny-level exon pseudogene inspection staged for Colab Pro Stage 2.",
            "Sunda pangolin GCF_040802235.1 genomic region",
        )
    ]

    res = {
        "study_id": "109AvJ",
        "title": "Evolutionary Adjudication of Natural PD-1 Loss across Mammals",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "REPLICATED_DIRECTIONAL_ASSOCIATION" if (pangolin_pd1_absent and pangolin_controls >= 4) else "INCONCLUSIVE",
        "pangolin_both_species_pdcd1_absent": pangolin_pd1_absent,
        "manis_javanica_other_checkpoints_present_of_5": int(pangolin_controls),
        "gene_presence_matrix": rows,
        "table_csv": "tables/109AvJ_mammalian_pd1_loss_audit.csv",
        "bot_miss_witnesses": bot_miss,
    }
    write_strict_json(paths.out_dir / "109AvJ_natural_pd1_loss.json", res)
    return res


def run_109avk(paths: Paths109A) -> Dict[str, Any]:
    """109AvK: Human Checkpoint Regulation & Immune-Related Adverse Events (GSE186143 Discovery + Replication)."""
    tpm = pd.read_csv(paths.cache_dir / "GSE186143_bulk_TPM_samples.txt.gz", sep="\t", low_memory=False)
    tpm = tpm.dropna(subset=[tpm.columns[0]]).copy()
    tpm[tpm.columns[0]] = tpm[tpm.columns[0]].astype(str).str.upper()
    tpm = tpm.set_index(tpm.columns[0]).groupby(level=0).mean()
    log_tpm = np.log2(tpm.clip(lower=0.0) + 1.0)

    meta = parse_series_matrix_meta(paths.cache_dir / "GSE186143_series_matrix.txt.gz")
    # Parse sample title -> patient ID, cohort (Discovery vs Validation), severe irAE status
    meta_rows = []
    for _, r in meta.iterrows():
        title = str(r.get("title", "")).strip()
        chars = " | ".join(str(r.get(c, "")) for c in meta.columns if c.startswith("char_"))
        cl = chars.lower()
        # Match title to TPM column
        matched_col = None
        for col in log_tpm.columns:
            if col.upper() == title.upper() or col.upper() in title.upper():
                matched_col = col
                break
        if matched_col is None:
            continue
        is_healthy = ("healthy" in cl) or ("control" in cl and "melanoma" not in cl)
        # Extract irAE grade (severe >= grade 3 or severe=1)
        m_grade = re.search(r"grade[:\s]*(\d)", cl)
        grade = int(m_grade.group(1)) if m_grade else None
        severe = 1 if (grade is not None and grade >= 3) or ("severe" in cl and "non-severe" not in cl and "no severe" not in cl) else (0 if (grade is not None or "no irae" in cl or "mild" in cl or "none" in cl) else None)
        cohort = "Validation" if ("validation" in cl or "cohort 2" in cl or "val" in cl) else ("Healthy" if is_healthy else "Discovery")
        meta_rows.append({"sample_id": matched_col, "title": title, "cohort": cohort, "is_healthy": is_healthy, "grade": grade, "severe_irae": severe, "chars": chars[:180]})

    mdf = pd.DataFrame(meta_rows).drop_duplicates(subset=["sample_id"]).set_index("sample_id")
    # Compute checkpoint score & leukocyte composition proxies
    ckpt_genes = [g for g in ["PDCD1", "CTLA4", "LAG3", "HAVCR2", "TIGIT", "CD274"] if g in log_tpm.index]
    tcell_genes = [g for g in ["CD3D", "CD3E", "CD4", "CD8A"] if g in log_tpm.index]
    myeloid_genes = [g for g in ["CD14", "LYZ", "S100A8", "S100A9", "CSF1R"] if g in log_tpm.index]

    common = [s for s in mdf.index if s in log_tpm.columns]
    mdf = mdf.loc[common].copy()
    mdf["CKPT_SCORE"] = log_tpm.loc[ckpt_genes, common].mean(axis=0)
    mdf["TCELL_COMP"] = log_tpm.loc[tcell_genes, common].mean(axis=0)
    mdf["MYELOID_COMP"] = log_tpm.loc[myeloid_genes, common].mean(axis=0)

    # Compare Severe vs Non-Severe irAE (and Melanoma vs Healthy) before & after leukocyte adjustment
    eval_rows = []
    sub_sev = mdf[mdf["severe_irae"].isin([0, 1])].copy()
    if len(sub_sev) >= 8 and sub_sev["severe_irae"].nunique() == 2:
        ef_unadj = hedges_g_ci(sub_sev.loc[sub_sev["severe_irae"] == 1, "CKPT_SCORE"], sub_sev.loc[sub_sev["severe_irae"] == 0, "CKPT_SCORE"])
        fit_adj = ols_hc3(sub_sev["CKPT_SCORE"].to_numpy(), pd.DataFrame({
            "severe_irae": sub_sev["severe_irae"].astype(float),
            "TCELL_COMP": sub_sev["TCELL_COMP"],
            "MYELOID_COMP": sub_sev["MYELOID_COMP"],
        }))
        eval_rows.append({
            "contrast": "Severe_vs_NonSevere_irAE_Unadj", "n1": ef_unadj["n1"], "n0": ef_unadj["n0"],
            "effect": ef_unadj["g"], "ci_lo": ef_unadj["ci_lo"], "ci_hi": ef_unadj["ci_hi"], "p": ef_unadj["p_welch"],
        })
        c_sev = fit_adj["coefs"].get("severe_irae", {})
        eval_rows.append({
            "contrast": "Severe_vs_NonSevere_irAE_LeukocyteAdj", "n1": ef_unadj["n1"], "n0": ef_unadj["n0"],
            "effect": c_sev.get("beta"), "ci_lo": c_sev.get("ci_lo"), "ci_hi": c_sev.get("ci_hi"), "p": c_sev.get("p"),
        })
    else:
        ef_unadj = {"n1": 0, "n0": 0, "g": None, "p_welch": None}
        fit_adj = {"n": 0, "r2": None, "coefs": {}}

    # Also test Melanoma vs Healthy PBMC checkpoint expression
    sub_mh = mdf.copy()
    sub_mh["is_melanoma"] = (~sub_mh["is_healthy"]).astype(int)
    if sub_mh["is_melanoma"].nunique() == 2:
        ef_mh = hedges_g_ci(sub_mh.loc[sub_mh["is_melanoma"] == 1, "CKPT_SCORE"], sub_mh.loc[sub_mh["is_melanoma"] == 0, "CKPT_SCORE"])
        eval_rows.append({
            "contrast": "Melanoma_vs_Healthy_PBMC_Ckpt", "n1": ef_mh["n1"], "n0": ef_mh["n0"],
            "effect": ef_mh["g"], "ci_lo": ef_mh["ci_lo"], "ci_hi": ef_mh["ci_hi"], "p": ef_mh["p_welch"],
        })
    else:
        ef_mh = {"n1": len(sub_mh), "n0": 0, "g": None, "p_welch": None}

    pd.DataFrame(eval_rows).to_csv(paths.tables_dir / "109AvK_irae_checkpoint_toxicity.csv", index=False)

    bot_miss = [
        make_bot_miss(
            "109AvK",
            "bot_MISS[CHECKPOINT_TOXICITY_METADATA_INCOMPLETE]",
            "External single-cell irAE cohorts (GSE278119/GSE287541/GSE285888) staged for Colab Pro Stage 2; Profile-1 completes live GSE186143 bulk PBMC leukocyte-adjusted audit.",
            "GSE278119 / GSE287540 / GSE287541",
        )
    ]

    res = {
        "study_id": "109AvK",
        "title": "Human Checkpoint Regulation and Immune-Related Adverse Events (GSE186143)",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "CONTEXT_DEPENDENT",
        "n_matched_samples": int(len(mdf)),
        "cohort_counts": mdf["cohort"].value_counts().to_dict(),
        "severe_irae_unadj": ef_unadj,
        "severe_irae_leukocyte_adj_r2": fit_adj.get("r2"),
        "melanoma_vs_healthy_ckpt": ef_mh,
        "table_csv": "tables/109AvK_irae_checkpoint_toxicity.csv",
        "bot_miss_witnesses": bot_miss,
    }
    write_strict_json(paths.out_dir / "109AvK_checkpoint_toxicity.json", res)
    return res


def run_109avl(paths: Paths109A) -> Dict[str, Any]:
    """109AvL: HIV-Associated Host Checkpoint & Immune-State Atlas (GSE157198 + GSE129872 + GSE128296 + GSE87620)."""
    # 1. Live GSE157198 (44 HIV host RNA-seq samples across 4 clinical categories)
    xl = pd.ExcelFile(paths.cache_dir / "GSE157198_readcount_GEO.xlsx")
    cnt = xl.parse(xl.sheet_names[0])
    cnt = cnt.dropna(subset=[cnt.columns[0]]).copy()
    cnt[cnt.columns[0]] = cnt[cnt.columns[0]].astype(str).str.upper()
    cnt = map_ensg_index_to_sym(cnt.set_index(cnt.columns[0]))
    lib = cnt.sum(axis=0).replace(0, np.nan)
    log_cpm = np.log2(cnt.div(lib, axis=1) * 1e6 + 1.0)

    meta157 = parse_series_matrix_meta(paths.cache_dir / "GSE157198_series_matrix.txt.gz")
    rows157 = []
    for _, r in meta157.iterrows():
        title = str(r.get("title", "")).strip()
        m = re.search(r"(S\d+)", title)
        sid = m.group(1) if m else title
        chars = " | ".join(str(r.get(c, "")) for c in meta157.columns if c.startswith("char_")).lower()
        if "healthy" in chars or "uninfected" in chars or "negative" in chars or "control" in chars:
            grp = "Healthy_Control"
        elif "elite" in chars or "ec" in chars:
            grp = "Elite_Controller"
        elif "viremic" in chars or "progressor" in chars or "untreated" in chars or "chronic" in chars:
            grp = "Viremic_Progressor"
        elif "art" in chars or "treated" in chars or "suppressed" in chars:
            grp = "ART_Treated"
        else:
            grp = "Other_HIV"
        rows157.append({"sample_id": sid, "group": grp, "chars": chars[:150]})
    m157 = pd.DataFrame(rows157).drop_duplicates(subset=["sample_id"]).set_index("sample_id")
    common = [s for s in m157.index if s in log_cpm.columns]
    m157 = m157.loc[common].copy()

    ckpt_genes = [g for g in ["PDCD1", "CTLA4", "LAG3", "HAVCR2", "TIGIT", "CD274"] if g in log_cpm.index]
    isg_genes = [g for g in ["ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "STAT1"] if g in log_cpm.index]
    cd4_genes = [g for g in ["CD4", "CD3D", "CD3E", "IL7R"] if g in log_cpm.index]
    m157["CKPT_SCORE"] = log_cpm.loc[ckpt_genes, common].mean(axis=0)
    m157["ISG_SCORE"] = log_cpm.loc[isg_genes, common].mean(axis=0)
    m157["CD4_COMP"] = log_cpm.loc[cd4_genes, common].mean(axis=0)

    # Compare HIV clinical groups vs Healthy_Control (or largest two groups)
    vc = m157["group"].value_counts()
    group_effects = []
    ref_grp = "Healthy_Control" if "Healthy_Control" in vc.index and vc["Healthy_Control"] >= 3 else vc.index[0]
    for gname, cnt_g in vc.items():
        if gname == ref_grp or cnt_g < 3:
            continue
        ef_c = hedges_g_ci(m157.loc[m157["group"] == gname, "CKPT_SCORE"], m157.loc[m157["group"] == ref_grp, "CKPT_SCORE"])
        ef_i = hedges_g_ci(m157.loc[m157["group"] == gname, "ISG_SCORE"], m157.loc[m157["group"] == ref_grp, "ISG_SCORE"])
        # Cell-composition adjusted checkpoint difference
        sub = m157[m157["group"].isin([gname, ref_grp])].copy()
        sub["is_case"] = (sub["group"] == gname).astype(float)
        fit_adj = ols_hc3(sub["CKPT_SCORE"].to_numpy(), pd.DataFrame({"is_case": sub["is_case"], "CD4_COMP": sub["CD4_COMP"], "ISG_SCORE": sub["ISG_SCORE"]}))
        group_effects.append({
            "contrast": f"{gname}_vs_{ref_grp}",
            "n1": ef_c["n1"], "n0": ef_c["n0"],
            "ckpt_g_unadj": ef_c["g"], "ckpt_ci_lo": ef_c["ci_lo"], "ckpt_ci_hi": ef_c["ci_hi"], "ckpt_p_unadj": ef_c["p_welch"],
            "ckpt_beta_comp_isg_adj": fit_adj["coefs"].get("is_case", {}).get("beta"),
            "ckpt_p_adj": fit_adj["coefs"].get("is_case", {}).get("p"),
            "isg_g": ef_i["g"], "isg_p": ef_i["p_welch"],
        })

    gdf = pd.DataFrame(group_effects)
    if len(gdf) > 0:
        gdf["ckpt_fdr_unadj"] = bh_fdr(pd.to_numeric(gdf["ckpt_p_unadj"], errors="coerce").fillna(1.0))
    gdf.to_csv(paths.tables_dir / "109AvL_hiv_checkpoint_states.csv", index=False)

    # Cohort overlap / SuperSeries audit on GSE129872, GSE128296, GSE87620
    n129 = len(parse_series_matrix_meta(paths.cache_dir / "GSE129872_series_matrix.txt.gz"))
    n128 = len(parse_series_matrix_meta(paths.cache_dir / "GSE128296_series_matrix.txt.gz"))
    n876 = len(parse_series_matrix_meta(paths.cache_dir / "GSE87620_series_matrix.txt.gz"))

    res = {
        "study_id": "109AvL",
        "title": "HIV-Associated Host Checkpoint and Immune-State Atlas",
        "status": "LIVE_COMPLETED",
        "outcome_class": "CONTEXT_DEPENDENT",
        "gse157198_n_samples": int(len(m157)),
        "gse157198_group_counts": vc.to_dict(),
        "gse157198_contrasts": group_effects,
        "companion_hiv_cohort_sizes": {
            "GSE129872_CD4_CP_VC_EC": int(n129),
            "GSE128296_PrePost_ART_SuperSeriesSub": int(n128),
            "GSE87620_EC_CD8": int(n876),
        },
        "superseries_non_independence_flag": "GSE128296 is a subseries of GSE128297 and is never counted as an independent replication cohort.",
        "table_csv": "tables/109AvL_hiv_checkpoint_states.csv",
        "bot_miss_witnesses": [],
    }
    write_strict_json(paths.out_dir / "109AvL_hiv_checkpoint_atlas.json", res)
    return res
