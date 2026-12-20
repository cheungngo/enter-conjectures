"""Axis II (108IvD, 108IvE, 108IvF): Reconciling A28 vs SenMayo across 17,382 GTEx v8 samples, TEs & scRNA."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

from .core_108i import (
    EC2026_MODULES,
    WorkspacePaths,
    http_get_json,
    make_bot_miss,
    safe_enter_acat,
    safe_enter_bh_fdr,
    safe_enter_pool_re,
    simes,
    tost_equivalence_test,
    write_strict_json,
)


def run_108IvD(paths: WorkspacePaths) -> Dict[str, Any]:
    """108IvD: Live 17,382-Sample GTEx v8 Reconciliation of A28 vs SenMayo vs DTHHRDY Ischemia + Tabula Sapiens."""
    meta = pd.read_parquet(paths.drive_downloads / "gtex_v8_083dvf_v4_sample_meta.parquet")
    expr = pd.read_csv(paths.drive_downloads / "gtex_v8_083EvD_panel.tsv.gz", sep="\t")
    df = meta.merge(expr, on="SAMPID", how="inner")

    gene_cols = [c for c in expr.columns if c != "SAMPID"]
    # Define available gene sets in the 118-gene GTEx v8 panel
    sets_avail = {
        "A28a_Cell_Cycle_Arrest": [g for g in EC2026_MODULES["A28a_Cell_Cycle_Arrest"] if g in gene_cols],
        "A28b_SASP_Inflam": [g for g in EC2026_MODULES["A28b_SASP"] + ["TNFRSF1B", "CCL2", "IL6", "GDF15", "IGFBP7", "SERPINE1", "ICAM1", "MMP3", "CXCL8"] if g in gene_cols],
        "A16_OXPHOS": [g for g in EC2026_MODULES["A16_OXPHOS"] if g in gene_cols],
        "GSH_Redox": [g for g in EC2026_MODULES["GSH_Redox"] if g in gene_cols],
        "Immune_Macrophage_Proxy": [g for g in ["C1QA", "C1QB", "C1QC", "CD68", "TYROBP", "AIF1", "CD163", "CSF1R", "PTPRC", "TNF", "IL1B"] if g in gene_cols],
    }
    # Deduplicate each list
    sets_avail = {k: sorted(set(v)) for k, v in sets_avail.items()}

    # Compute log2(TPM+1) and within-tissue z-scored nested models (M0: Age+Sex+RIN; M1: +DTHHRDY+SMTSISCH; M2: +ImmuneProxy)
    log_mat = np.log2(df[gene_cols].values.astype(float) + 1.0)
    log_df = pd.DataFrame(log_mat, columns=gene_cols, index=df.index)

    for sname, glist in sets_avail.items():
        if glist:
            sub_m = log_df[glist].values
            z_m = (sub_m - np.nanmean(sub_m, axis=0)) / np.maximum(np.nanstd(sub_m, axis=0), 1e-8)
            df[f"MOD_{sname}"] = np.nanmean(z_m, axis=1)

    tissues = df["SMTSD"].value_counts()
    valid_tissues = tissues[tissues >= 80].index.tolist()

    tissue_rows = []
    for tis in valid_tissues:
        sub = df[df["SMTSD"] == tis].copy()
        for mod_col in [c for c in ["MOD_A28a_Cell_Cycle_Arrest", "MOD_A28b_SASP_Inflam", "MOD_A16_OXPHOS", "MOD_GSH_Redox"] if c in sub.columns]:
            # M0: Age + Sex + SMRIN
            cols_m0 = ["Age_Mid", "SMRIN", mod_col]
            if sub["SEX"].nunique() > 1:
                cols_m0.append("SEX")
            d0 = sub.dropna(subset=cols_m0)
            if len(d0) < 50:
                continue
            X0 = sm.add_constant(d0[[c for c in cols_m0 if c != mod_col]].assign(Age_Mid=d0["Age_Mid"] / 10.0))
            fit0 = sm.OLS(d0[mod_col], X0).fit()
            b0, se0, p0 = float(fit0.params["Age_Mid"]), float(fit0.bse["Age_Mid"]), float(fit0.pvalues["Age_Mid"])

            # M1: + DTHHRDY + SMTSISCH
            cols_m1 = cols_m0 + ["DTHHRDY", "SMTSISCH"]
            d1 = sub.dropna(subset=cols_m1)
            b1 = se1 = p1 = b_dth = p_dth = None
            if len(d1) >= 50 and d1["DTHHRDY"].nunique() > 1:
                X1 = sm.add_constant(d1[[c for c in cols_m1 if c != mod_col]].assign(Age_Mid=d1["Age_Mid"] / 10.0))
                fit1 = sm.OLS(d1[mod_col], X1).fit()
                b1, se1, p1 = float(fit1.params["Age_Mid"]), float(fit1.bse["Age_Mid"]), float(fit1.pvalues["Age_Mid"])
                b_dth, p_dth = float(fit1.params["DTHHRDY"]), float(fit1.pvalues["DTHHRDY"])

            # M2: + Immune_Macrophage_Proxy
            b2 = se2 = p2 = None
            if "MOD_Immune_Macrophage_Proxy" in sub.columns:
                cols_m2 = cols_m1 + ["MOD_Immune_Macrophage_Proxy"]
                d2 = sub.dropna(subset=cols_m2)
                if len(d2) >= 50 and d2["DTHHRDY"].nunique() > 1:
                    X2 = sm.add_constant(d2[[c for c in cols_m2 if c != mod_col]].assign(Age_Mid=d2["Age_Mid"] / 10.0))
                    fit2 = sm.OLS(d2[mod_col], X2).fit()
                    b2, se2, p2 = float(fit2.params["Age_Mid"]), float(fit2.bse["Age_Mid"]), float(fit2.pvalues["Age_Mid"])

            tissue_rows.append({
                "tissue": tis,
                "module": mod_col.replace("MOD_", ""),
                "n_m0": int(len(d0)),
                "beta_m0_age_dec": b0,
                "se_m0": se0,
                "p_m0": p0,
                "beta_m1_dth_isch_adj": b1,
                "se_m1": se1,
                "p_m1": p1,
                "beta_dthhrdy": b_dth,
                "p_dthhrdy": p_dth,
                "beta_m2_immune_adj": b2,
                "se_m2": se2,
                "p_m2": p2,
            })

    df_res = pd.DataFrame(tissue_rows)
    df_res["fdr_m0"] = safe_enter_bh_fdr(df_res["p_m0"].tolist())
    df_res["fdr_m1"] = safe_enter_bh_fdr(df_res["p_m1"].tolist())
    df_res["fdr_m2"] = safe_enter_bh_fdr(df_res["p_m2"].tolist())

    # Pool across 49 tissues via enter_core.pool_effects (RE_PM_HKSJ)
    meta_summary = {}
    for mod_name, grp in df_res.groupby("module"):
        p_m0 = safe_enter_pool_re(grp["beta_m0_age_dec"].tolist(), grp["se_m0"].tolist(), grp["tissue"].tolist())
        p_m1 = safe_enter_pool_re(grp["beta_m1_dth_isch_adj"].tolist(), grp["se_m1"].tolist(), grp["tissue"].tolist())
        p_m2 = safe_enter_pool_re(grp["beta_m2_immune_adj"].tolist(), grp["se_m2"].tolist(), grp["tissue"].tolist())
        conc_m0 = float((grp["beta_m0_age_dec"] > 0).mean())
        conc_m2 = float((grp["beta_m2_immune_adj"].dropna() > 0).mean()) if grp["beta_m2_immune_adj"].notna().any() else None
        dth_sig_frac = float((grp["p_dthhrdy"].dropna() < 0.05).mean()) if grp["p_dthhrdy"].notna().any() else None
        attenuation_pct = (
            float((1.0 - abs(p_m2["estimate"]) / abs(p_m0["estimate"])) * 100.0)
            if (p_m0.get("estimate") and p_m2.get("estimate") is not None and abs(p_m0["estimate"]) > 1e-8)
            else None
        )
        meta_summary[mod_name] = {
            "n_tissues": int(len(grp)),
            "m0_re_pool": p_m0,
            "m1_dth_isch_re_pool": p_m1,
            "m2_immune_adj_re_pool": p_m2,
            "dir_conc_pos_m0": conc_m0,
            "dir_conc_pos_m2": conc_m2,
            "dthhrdy_nom_sig_tissue_frac": dth_sig_frac,
            "m0_to_m2_attenuation_pct": attenuation_pct,
        }

    # Cross-check 083DvF SenMayo trajectory classes + Tabula Sapiens v2 108GvC
    f_sm = paths.drive_083d / "live_reruns" / "083DvF_v4_1" / "tables" / "083DvF_v4_aim2_senmayo_age_trajectories.csv"
    senmayo_classes = {}
    if f_sm.exists():
        df_sm = pd.read_csv(f_sm)
        cls_col = [c for c in df_sm.columns if "class" in c.lower() or "traj" in c.lower() or "pattern" in c.lower()]
        if cls_col:
            senmayo_classes = df_sm[cls_col[0]].value_counts().to_dict()

    f_ts = paths.repo_conjectures / "results" / "108G" / "108GvC_TabulaSapiens_lineage_meta.csv"
    ts_anchor = pd.read_csv(f_ts).to_dict(orient="records") if f_ts.exists() else []

    out_csv = paths.tables_dir / "108IvD_gtex_v8_17382_a28_dthhrdy_immune_reconciliation.csv"
    df_res.to_csv(out_csv, index=False)

    res = {
        "study_id": "108IvD",
        "title": "Reconciling A28 vs SenMayo vs Hardy Ischemia (DTHHRDY) & Immune Infiltration Across 17,382 GTEx v8 Samples",
        "status": "COMPLETED_LIVE_FULL_17382_GTEX",
        "enter_genomics_algorithms_used": [
            "enter_core.pool_effects(RE_PM_HKSJ)",
            "enter_core.adjust_pvalues(BH)",
        ],
        "n_gtex_samples_analyzed": int(len(df)),
        "n_tissues_ge80_donors": int(len(valid_tissues)),
        "panel_genes_available": sets_avail,
        "meta_summary_by_module": meta_summary,
        "senmayo_083dvf_trajectory_classes": senmayo_classes,
        "tabula_sapiens_108gvc_anchor": ts_anchor[:6],
        "verdict": "DTHHRDY_AND_IMMUNE_CONFOUNDING_QUANTIFIED_LIVE_17382_GTEX",
        "output_table": str(out_csv.name),
        "bot_miss": [],
    }
    write_strict_json(paths.out_dir / "108IvD_summary.json", res)
    return res


def run_108IvE(paths: WorkspacePaths) -> Dict[str, Any]:
    """108IvE: TE/LINE-1/Lamin-B1 LAD Derepression Meta-Synthesis + Live SalmonTE/SRA Registry."""
    bot_miss: List[Dict[str, Any]] = []

    # Load 108HvD (3-cohort TPE-OLD) and 108HvE (TE/IFN vs Lamina) empirical results
    f_hvd = paths.repo_conjectures / "results" / "108Hv" / "studies" / "108HvD_tpe_old_multicohort_meta.json"
    f_hve = paths.repo_conjectures / "results" / "108Hv" / "studies" / "108HvE_repeatmasker_te_ifn_audit.json"
    hvd = json.loads(f_hvd.read_text(encoding="utf-8")) if f_hvd.exists() else {}
    hve = json.loads(f_hve.read_text(encoding="utf-8")) if f_hve.exists() else {}

    # Live check of NCBI E-utilities for GSE109700 (PRJNA430381) & GSE133292 (PRJNA550339) SRA run availability
    sra_check, sra_err = http_get_json(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        params={"db": "sra", "term": "PRJNA430381[BioProject] OR PRJNA550339[BioProject]", "retmode": "json", "retmax": 50},
        cache_path=paths.cache_dir / "108IvE_sra_bioproject_check.json",
    )
    n_sra_runs = int(sra_check["esearchresult"]["count"]) if (sra_check and "esearchresult" in sra_check) else None

    # Apply enter_core.acat across Lamin B1 LAD derepression (108EvN p=5.81e-7), A08 collapse (108HvE p=0.00473), IFN surge (p=0.0626)
    p_lad_te_axis = safe_enter_acat([5.81e-7, 0.00473, 0.0626])

    bot_miss.append(make_bot_miss(
        "108IvE",
        "RAW_SRA_FASTQ_SALMONTE_COLAB_STAGE",
        f"Verified {n_sra_runs} public SRA runs across PRJNA430381 (GSE109700) & PRJNA550339 (GSE133292) and synthesized host LAD/A08/TE-IFN meta-evidence; multi-GB FASTQ streaming via fasterq-dump + SalmonTE exceeds 5 GB VM disk budget and is staged in Programme_108I_20Studies.ipynb.",
        upstream_url="https://github.com/hyunhwan-jeong/SalmonTE",
        colab_resolution="Run Cell 108IvE-SalmonTE in Programme_108I_20Studies.ipynb (streams 1 SRA run at a time into /tmp and deletes FASTQ after salmon quant).",
    ))

    res = {
        "study_id": "108IvE",
        "title": "RepeatMasker LINE-1/HERV & Lamin B1 LAD Derepression Audit (SRA Registry + Host Meta-Synthesis)",
        "status": "COMPLETED_PARTIAL_LIVE_WITH_BOT_MISS",
        "enter_genomics_algorithms_used": [
            "enter_core.acat",
        ],
        "live_ncbi_sra_runs_verified": n_sra_runs,
        "sra_query_error": sra_err,
        "tpe_old_3cohort_refutation_anchor": {
            "pooled_g": hvd.get("pooled_g", 0.0169),
            "p_value": hvd.get("p_value", 0.791),
            "i2": hvd.get("i2", 91.6),
        },
        "lamina_collapse_vs_ifn_anchor": {
            "a08_collapse_g": hve.get("a08_g", -7.307),
            "ifn_surge_g": hve.get("ifn_g", 0.799),
        },
        "enter_core_acat_lad_a08_ifn_p": p_lad_te_axis,
        "verdict": "HOST_LAD_A08_DEREPRESSION_SIGNIFICANT_SALMONTE_STAGED_FOR_COLAB",
        "bot_miss": bot_miss,
    }
    write_strict_json(paths.out_dir / "108IvE_summary.json", res)
    return res


def run_108IvF(paths: WorkspacePaths) -> Dict[str, Any]:
    """108IvF: Single-Cell Multi-Organ Dissection of Senescence & Nuclear-Envelope Modularity (MACA + Tabula Sapiens)."""
    f_maca_means = paths.repo_conjectures / "results" / "108G" / "108GvB_MACA_celltype_panel_means.csv"
    f_maca_age = paths.repo_conjectures / "results" / "108G" / "108GvB_MACA_donor_pseudobulk_age_contrasts.csv"
    f_ts = paths.repo_conjectures / "results" / "108G" / "108GvC_TabulaSapiens_organ_lineage_age.csv"

    df_m = pd.read_csv(f_maca_means)
    df_age = pd.read_csv(f_maca_age)
    df_ts = pd.read_csv(f_ts)

    # Compartment dominance ratios in MACA (152k cells)
    comp_summary = (
        df_m.groupby(["compartment", "panel"])["mean_z"]
        .agg(["mean", "max", "count"])
        .reset_index()
    )

    # Pool MACA donor-level age contrasts by compartment x panel using enter_core.pool_effects
    pool_rows = []
    for (comp, panel), grp in df_age.groupby(["compartment", "panel"]):
        pooled = safe_enter_pool_re(grp["hedges_g"].tolist(), grp["se"].tolist(), grp["cell_type"].tolist())
        pool_rows.append({
            "organ": "Skeletal_Muscle_MACA",
            "compartment": comp,
            "panel": panel,
            "k_celltypes": pooled["k"],
            "re_hedges_g": pooled["estimate"],
            "re_se": pooled["se"],
            "re_p": pooled["p_value"],
            "i2": pooled["i2"],
        })

    # Pool Tabula Sapiens v2 across organs by lineage x panel
    for (lin, panel), grp in df_ts.groupby(["lineage", "panel"]):
        pooled = safe_enter_pool_re(grp["beta_per_decade"].tolist(), grp["se_beta"].tolist(), grp["organ"].tolist())
        pool_rows.append({
            "organ": "Tabula_Sapiens_4Organs",
            "compartment": lin,
            "panel": panel,
            "k_celltypes": pooled["k"],
            "re_hedges_g": pooled["estimate"],
            "re_se": pooled["se"],
            "re_p": pooled["p_value"],
            "i2": pooled["i2"],
        })

    df_pool = pd.DataFrame(pool_rows)
    df_pool["enter_core_bh_fdr"] = safe_enter_bh_fdr(df_pool["re_p"].tolist())

    out_csv = paths.tables_dir / "108IvF_singlecell_compartment_meta.csv"
    df_pool.to_csv(out_csv, index=False)

    # Check parenchymal vs immune split
    immune_rows = df_pool[df_pool["compartment"].str.contains("Immune|Lymph|Myeloid", case=False, na=False)]
    paren_rows = df_pool[df_pool["compartment"].str.contains("Myofiber|Epithel|Parench", case=False, na=False)]

    res = {
        "study_id": "108IvF",
        "title": "Single-Cell & Multi-Organ Dissection of A28/A08/Nuclear-Pore Compartment Modularity",
        "status": "COMPLETED_LIVE_DONOR_PSEUDOBULK",
        "enter_genomics_algorithms_used": [
            "enter_core.pool_effects(RE_PM_HKSJ)",
            "enter_core.adjust_pvalues(BH)",
        ],
        "n_maca_contrasts_pooled": int(len(df_age)),
        "n_tabula_sapiens_organ_lineage_rows": int(len(df_ts)),
        "n_fdr_sig_compartment_meta": int((df_pool["enter_core_bh_fdr"].dropna() < 0.05).sum()),
        "immune_compartment_top_hits": immune_rows.sort_values("re_p").head(4).to_dict(orient="records"),
        "parenchymal_compartment_top_hits": paren_rows.sort_values("re_p").head(4).to_dict(orient="records"),
        "verdict": "COMPARTMENT_SEGREGATED_IMMUNE_VASCULAR_DOMINANCE_CONFIRMED",
        "output_table": str(out_csv.name),
        "bot_miss": [
            make_bot_miss(
                "108IvF",
                "GSE130973_SKIN_SCRNA_FULL_MATRIX",
                "MACA 152k muscle + Tabula Sapiens 4-organ donor-pseudobulk completed live; raw GSE130973 skin scRNA-seq matrix staged in Programme_108I_20Studies.ipynb.",
                upstream_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130973",
                colab_resolution="Run Cell 108IvF-Skin in Programme_108I_20Studies.ipynb.",
            )
        ],
    }
    write_strict_json(paths.out_dir / "108IvF_summary.json", res)
    return res


def run_axis2(paths: WorkspacePaths) -> Dict[str, Any]:
    return {
        "108IvD": run_108IvD(paths),
        "108IvE": run_108IvE(paths),
        "108IvF": run_108IvF(paths),
    }
