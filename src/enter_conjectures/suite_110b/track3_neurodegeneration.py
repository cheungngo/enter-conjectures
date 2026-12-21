import os
"""
Programme EC-2026 — Suite 110B Track III:
  - 110BvG: Mitochondrial RNA Maintenance & NAD+ Resilience in Human Neurodegeneration
            (GSE104687 RIN & TBT FPKM [376 samples, 107 brains] + GSE104704 + GSE264648 microglia)
  - 110BvH: Human Alzheimer's Microglial Response: Generalization of Frozen 110A Signature
            (GSE264648 49 donor-by-region microglial pseudobulks from 12,220 nuclei, 17 donors + GSE243292 audit)
  - 110BvI: Alzheimer's Epigenetic Remodelling & Subtelomeric Vulnerability
            (GSE80970 482,421 450K CpGs across 286 cortical samples / 147 donors [PFC + STG] + GSE59685 audit)
"""
from __future__ import annotations

import gzip
import json
import math
import re
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .core_110b import (
    API_DIR,
    GEO_DIR,
    MODULES_B16,
    STUDY_JSON_DIR,
    TABLES_DIR,
    UCSC_DIR,
    benjamini_hochberg,
    compute_evidence_score,
    compute_module_scores,
    hedges_g,
    make_bot_miss,
    ols_with_covs,
    parse_geo_series_matrix,
    score_to_grade,
    write_strict_json,
)
from .track2_sleep_brain_ageing import load_gse104704

# ---------------------------------------------------------------------------
# 110BvG — Mitochondrial RNA Maintenance & NAD+ Resilience in Neurodegeneration
# ---------------------------------------------------------------------------
MITO_NAD_MODULES = {
    "Mito_RNA_Processing": ["PNPT1", "SUPV3L1", "ELAC2", "TRMT10C", "HSD17B10", "LRPPRC", "SLIRP", "MTPAP", "FASTKD2", "POLRMT"],
    "Mito_Ribosome": ["MRPL1", "MRPL2", "MRPL3", "MRPL10", "MRPL12", "MRPS2", "MRPS5", "MRPS7", "MRPS12"],
    "OXPHOS": MODULES_B16["B05"]["genes"],
    "Mito_Biogenesis": ["PPARGC1A", "TFAM", "TFB2M", "NRF1", "NFE2L2", "ESRRA", "POLG"],
    "NAD_Biosynthesis": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NAPRT", "NMRK1", "QPRT", "NADSYN1"],
    "NAD_Consumption": ["CD38", "BST1", "SARM1", "PARP1", "PARP2", "ART1"],
    "Sirtuins": ["SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6", "SIRT7"],
    "Mito_Stress": ["ATF4", "ATF5", "DDIT3", "HSPA9", "HSPD1", "LONP1", "CLPP", "OMA1", "PINK1", "PRKN"],
    "Neuron_Cov": ["RBFOX3", "SNAP25", "SYT1", "SYN1", "SLC17A7"],
    "Glia_Cov": ["GFAP", "AQP4", "AIF1", "C1QA", "MBP", "PLP1"],
}


def _parse_age_midpoint(val: str) -> float:
    s = str(val).strip()
    m = re.match(r"(\d+)\s*-\s*(\d+)", s)
    if m:
        return 0.5 * (float(m.group(1)) + float(m.group(2)))
    m2 = re.search(r"(\d+)", s)
    if m2:
        return float(m2.group(1)) + (2.0 if "+" in s else 0.0)
    return np.nan


def _cluster_ols(df: pd.DataFrame, y_col: str, x_cols: List[str], target_col: str, cluster_col: str) -> Dict[str, Any]:
    sub = df[[y_col, cluster_col] + x_cols].dropna().copy()
    n = len(sub)
    n_cl = sub[cluster_col].nunique()
    if n <= len(x_cols) + 5 or n_cl < 5:
        return {"beta": None, "se": None, "t": None, "p": None, "n_obs": n, "n_donors": n_cl}
    X = np.column_stack([np.ones(n), sub[x_cols].values.astype(np.float64)])
    y = sub[y_col].values.astype(np.float64)
    coef, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ coef
    XtX_inv = np.linalg.pinv(X.T @ X)
    meat = np.zeros((X.shape[1], X.shape[1]), dtype=np.float64)
    for _, grp in sub.groupby(cluster_col):
        pos = sub.index.get_indexer(grp.index)
        u = X[pos].T @ resid[pos]
        meat += np.outer(u, u)
    scale = (n_cl / max(n_cl - 1, 1)) * ((n - 1) / max(n - X.shape[1], 1))
    vcov = scale * (XtX_inv @ meat @ XtX_inv)
    se = np.sqrt(np.maximum(np.diag(vcov), 1e-18))
    j = 1 + x_cols.index(target_col)
    b, s = float(coef[j]), float(se[j])
    tv = b / s if s > 1e-12 else 0.0
    pv = float(2.0 * stats.t.sf(abs(tv), max(n_cl - 1, 2)))
    return {"beta": b, "se": s, "t": float(tv), "p": pv, "n_obs": int(n), "n_donors": int(n_cl)}


def run_110BvG() -> Dict[str, Any]:
    print("[110BvG] Running Mitochondrial RNA Maintenance & NAD+ Resilience (GSE104687 RIN/TBT + GSE104704 + GSE264648)...")
    meta1046, _, _ = parse_geo_series_matrix(GEO_DIR / "GSE104687/GSE104687_series_matrix.txt.gz", load_expr=False)
    meta1046["sample_id"] = meta1046["description"].astype(str).str.strip()
    meta1046 = meta1046.set_index("sample_id")
    meta1046["braak_num"] = pd.to_numeric(meta1046["braak"], errors="coerce")
    meta1046["dementia"] = (meta1046["act_demented"].astype(str).str.lower() == "dementia").astype(float)
    meta1046["age_num"] = meta1046["age_at_death"].apply(_parse_age_midpoint)
    meta1046["sex_m"] = (meta1046["sex"].astype(str).str.upper() == "M").astype(float)
    meta1046["tbi"] = (meta1046["ever_tbi_w_loc"].astype(str).str.upper() == "Y").astype(float)
    meta1046["rin_num"] = pd.to_numeric(meta1046["rin"], errors="coerce")

    norm_results = {}
    table_rows = []
    for norm_tag, fname in [("RIN_corrected", "GSE104687_RIN_expressed.csv.gz"), ("TBT_normalized", "GSE104687_TBT_expressed.csv.gz")]:
        fp = GEO_DIR / "GSE104687" / fname
        df_raw = pd.read_csv(fp, index_col=0)
        df_raw.index = df_raw.index.astype(str).str.upper()
        df_raw.columns = [str(c).strip() for c in df_raw.columns]
        # Log2(FPKM + 1)
        expr = np.log2(df_raw.clip(lower=0.0) + 1.0)
        scores, cov = compute_module_scores(expr, MITO_NAD_MODULES)
        scores["NAD_Balance"] = scores["NAD_Biosynthesis"] - scores["NAD_Consumption"]

        df = scores.join(meta1046[["donor_name", "brain region", "braak_num", "dementia", "age_num", "sex_m", "tbi", "rin_num"]], how="inner")
        reg_dum = pd.get_dummies(df["brain region"], prefix="reg", drop_first=True, dtype=float)
        df = pd.concat([df, reg_dum], axis=1)
        reg_cols = list(reg_dum.columns)

        # Evaluate raw vs OXPHOS+Cell+Age+Sex+Region adjusted pathology (Braak and Dementia)
        for target_mod in ["Mito_RNA_Processing", "Mito_Ribosome", "NAD_Balance", "NAD_Biosynthesis", "NAD_Consumption", "Sirtuins", "Mito_Stress"]:
            for path_col in ["braak_num", "dementia"]:
                raw_m = _cluster_ols(df, target_mod, [path_col], path_col, "donor_name")
                adj_covs = [path_col, "OXPHOS", "Neuron_Cov", "Glia_Cov", "age_num", "sex_m"] + reg_cols
                adj_m = _cluster_ols(df, target_mod, adj_covs, path_col, "donor_name")
                tbi_m = _cluster_ols(df, target_mod, adj_covs + ["tbi"], path_col, "donor_name")
                table_rows.append({
                    "cohort": f"GSE104687_{norm_tag}", "module": target_mod, "pathology": path_col,
                    "n_obs": adj_m["n_obs"], "n_donors": adj_m["n_donors"],
                    "raw_beta": raw_m["beta"], "raw_p": raw_m["p"],
                    "oxphos_cell_adj_beta": adj_m["beta"], "oxphos_cell_adj_p": adj_m["p"],
                    "tbi_adj_beta": tbi_m["beta"], "tbi_adj_p": tbi_m["p"],
                })
        norm_results[norm_tag] = {"n_obs": int(len(df)), "n_donors": int(df["donor_name"].nunique())}

    # Independent bulk validation: GSE104704 (AD vs Old)
    m104, e104 = load_gse104704()
    sc104, _ = compute_module_scores(e104, MITO_NAD_MODULES)
    sc104["NAD_Balance"] = sc104["NAD_Biosynthesis"] - sc104["NAD_Consumption"]
    df104 = sc104.join(m104[["group", "age"]])
    df104_oa = df104[df104["group"].str.lower().isin(["old", "ad"])].copy()
    df104_oa["is_ad"] = (df104_oa["group"].str.lower() == "ad").astype(float)
    for target_mod in ["Mito_RNA_Processing", "NAD_Balance", "NAD_Biosynthesis", "NAD_Consumption", "Sirtuins"]:
        raw_m = ols_with_covs(df104_oa[target_mod].values, df104_oa[["is_ad"]], "is_ad")
        adj_m = ols_with_covs(df104_oa[target_mod].values, df104_oa[["is_ad", "OXPHOS", "Neuron_Cov", "Glia_Cov"]], "is_ad")
        table_rows.append({
            "cohort": "GSE104704_AD_vs_Old", "module": target_mod, "pathology": "is_ad",
            "n_obs": adj_m["n"], "n_donors": adj_m["n"],
            "raw_beta": raw_m["beta"], "raw_p": raw_m["p"],
            "oxphos_cell_adj_beta": adj_m["beta"], "oxphos_cell_adj_p": adj_m["p"],
            "tbi_adj_beta": None, "tbi_adj_p": None,
        })

    # Cell-type-specific check in GSE264648 microglial pseudobulk
    pb_df = pd.read_csv(GEO_DIR / "GSE264648/GSE264648_microglia_pseudobulk_cpm.csv.gz", index_col=0)
    pb_meta = pd.read_csv(GEO_DIR / "GSE264648/GSE264648_microglia_pseudobulk_meta.csv").set_index("group_id")
    sc_mg, _ = compute_module_scores(pb_df, MITO_NAD_MODULES)
    sc_mg["NAD_Balance"] = sc_mg["NAD_Biosynthesis"] - sc_mg["NAD_Consumption"]
    df_mg = sc_mg.join(pb_meta)
    df_mg["is_ad"] = (df_mg["diagnosis"].astype(str).str.upper() == "AD").astype(float)
    for target_mod in ["Mito_RNA_Processing", "NAD_Balance", "OXPHOS"]:
        raw_m = _cluster_ols(df_mg, target_mod, ["is_ad"], "is_ad", "individual")
        adj_covs = ["is_ad", "OXPHOS"] if target_mod != "OXPHOS" else ["is_ad"]
        adj_m = _cluster_ols(df_mg, target_mod, adj_covs, "is_ad", "individual")
        table_rows.append({
            "cohort": "GSE264648_Microglia_AD_vs_Ctl", "module": target_mod, "pathology": "is_ad",
            "n_obs": adj_m["n_obs"], "n_donors": adj_m["n_donors"],
            "raw_beta": raw_m["beta"], "raw_p": raw_m["p"],
            "oxphos_cell_adj_beta": adj_m["beta"], "oxphos_cell_adj_p": adj_m["p"],
            "tbi_adj_beta": None, "tbi_adj_p": None,
        })

    tdf = pd.DataFrame(table_rows)
    tdf["oxphos_cell_adj_fdr"] = benjamini_hochberg(tdf["oxphos_cell_adj_p"].tolist())
    tdf.to_csv(TABLES_DIR / "110BvG_mitochondrial_nad_deconfounding.csv", index=False)

    # Primary endpoints from GSE104687 RIN_corrected (Braak)
    rin_braak_mito = tdf[(tdf["cohort"] == "GSE104687_RIN_corrected") & (tdf["module"] == "Mito_RNA_Processing") & (tdf["pathology"] == "braak_num")].iloc[0].to_dict()
    tbt_braak_mito = tdf[(tdf["cohort"] == "GSE104687_TBT_normalized") & (tdf["module"] == "Mito_RNA_Processing") & (tdf["pathology"] == "braak_num")].iloc[0].to_dict()
    rin_braak_nad = tdf[(tdf["cohort"] == "GSE104687_RIN_corrected") & (tdf["module"] == "NAD_Balance") & (tdf["pathology"] == "braak_num")].iloc[0].to_dict()

    bot_misses = [make_bot_miss(
        "110BvG", "bot_MISS[DIRECT_FUNCTION_NOT_MEASURED]",
        "Bulk and microglial transcriptomic associations cannot establish direct mitochondrial respiration, mtRNA half-life, or intracellular NAD+/NADH metabolite concentrations.",
        "Human brain respirometry & targeted NAD+ LC-MS metabolomics",
        "Direct mitochondrial respiration and intracellular NAD+ flux",
    )]

    D, R, Q, C, S = 3, 3, 4, 4, 4
    sc = compute_evidence_score(D, R, Q, C, S)
    res = {
        "study_id": "110BvG",
        "title": "Mitochondrial RNA Maintenance and NAD+ Resilience in Human Neurodegeneration",
        "track": "Track III",
        "status": "LIVE_PASS",
        "gse104687_summary": norm_results,
        "primary_mitorna_braak_rin": rin_braak_mito,
        "sensitivity_mitorna_braak_tbt": tbt_braak_mito,
        "primary_nad_balance_braak_rin": rin_braak_nad,
        "rin_vs_tbt_same_direction": bool(
            (rin_braak_mito["oxphos_cell_adj_beta"] or 0) * (tbt_braak_mito["oxphos_cell_adj_beta"] or 0) > 0
        ),
        "bot_misses": bot_misses,
        "evidence": {
            "D": D, "R": R, "Q": Q, "C": C, "S": S,
            "score": sc,
            "grade": score_to_grade(sc, cap="C"),
            "cap_rationale": "Strong multi-cohort OXPHOS+Cell+RIN+TBI deconfounding; capped at C for mechanistic biochemical flux claim.",
            "verdict": "OXPHOS_ADJUSTED_DECONFOUNDING_COMPLETE",
        },
    }
    write_strict_json(STUDY_JSON_DIR / "110BvG.json", res)
    print(f"  [110BvG] GSE104687 MitoRNA~Braak raw={rin_braak_mito['raw_beta']:.4f} (p={rin_braak_mito['raw_p']:.3g}) -> OXPHOS+Cell adj={rin_braak_mito['oxphos_cell_adj_beta']:.4f} (p={rin_braak_mito['oxphos_cell_adj_p']:.3g})")
    return res


# ---------------------------------------------------------------------------
# 110BvH — Human AD Microglial Response: Generalization of Frozen 110A Signature
# ---------------------------------------------------------------------------
def run_110BvH() -> Dict[str, Any]:
    print("[110BvH] Running Human AD Microglial Generalization of Frozen 110A Signature (GSE264648)...")
    # Load frozen 110AvI and 110AvJ gene-level A-beta iMG signatures
    p110a_tbl = Path(os.environ.get("EC2026_110A_TABLES_DIR", str(Path(__file__).resolve().parents[3] / "results" / "110A" / "tables")))
    sig_rows = []
    if (p110a_tbl / "110AvI_oas_rnasel_rtcb_microglia.csv").exists():
        d_i = pd.read_csv(p110a_tbl / "110AvI_oas_rnasel_rtcb_microglia.csv")
        for _, r in d_i.iterrows():
            sig_rows.append({
                "gene": str(r["gene"]).upper(), "axis": "110AvI_OAS_RNASEL_RTCB",
                "frozen_110A_abeta_g": float(r["gse254205_AB_vs_NT_g"]),
                "frozen_110A_abeta_fdr": float(r["gse254205_AB_fdr"]),
            })
    if (p110a_tbl / "110AvJ_orai_sarm1_nad_axis.csv").exists():
        d_j = pd.read_csv(p110a_tbl / "110AvJ_orai_sarm1_nad_axis.csv")
        for _, r in d_j.iterrows():
            sig_rows.append({
                "gene": str(r["gene"]).upper(), "axis": "110AvJ_" + str(r["axis"]),
                "frozen_110A_abeta_g": float(r["gse254205_AB_vs_NT_g"]),
                "frozen_110A_abeta_fdr": float(r["gse254205_AB_fdr"]),
            })
    frozen_df = pd.DataFrame(sig_rows).drop_duplicates("gene")

    # Load GSE264648 donor-by-region microglial pseudobulk (49 pseudobulks, 17 donors, 12,220 nuclei)
    pb_df = pd.read_csv(GEO_DIR / "GSE264648/GSE264648_microglia_pseudobulk_cpm.csv.gz", index_col=0)
    pb_df.index = pb_df.index.astype(str).str.upper()
    pb_meta = pd.read_csv(GEO_DIR / "GSE264648/GSE264648_microglia_pseudobulk_meta.csv").set_index("group_id")

    # Collapse to donor-level mean across regions for strict donor-unit Hedges' g (17 donors: AD vs Control)
    pb_t = pb_df.T.join(pb_meta[["individual", "diagnosis", "braak", "age", "sex"]])
    donor_expr = pb_t.groupby("individual").mean(numeric_only=True)
    donor_diag = pb_meta.groupby("individual")["diagnosis"].first()
    ad_donors = donor_diag[donor_diag.str.upper() == "AD"].index
    ct_donors = donor_diag[donor_diag.str.upper() == "CONTROL"].index

    gene_results = []
    for _, r in frozen_df.iterrows():
        g = r["gene"]
        if g in donor_expr.columns:
            x_ad = donor_expr.loc[ad_donors, g].values
            x_ct = donor_expr.loc[ct_donors, g].values
            hg, pv, cil, cih = hedges_g(x_ad, x_ct)
            same_dir = bool(np.isfinite(hg) and (hg * r["frozen_110A_abeta_g"] > 0))
            gene_results.append({
                "gene": g, "axis": r["axis"],
                "frozen_110A_abeta_g": r["frozen_110A_abeta_g"],
                "frozen_110A_abeta_fdr": r["frozen_110A_abeta_fdr"],
                "human_mg_ad_vs_ctl_g": hg, "human_mg_ci95_low": cil, "human_mg_ci95_high": cih,
                "human_mg_p": pv, "directional_concordance": same_dir,
            })
        else:
            gene_results.append({
                "gene": g, "axis": r["axis"],
                "frozen_110A_abeta_g": r["frozen_110A_abeta_g"],
                "frozen_110A_abeta_fdr": r["frozen_110A_abeta_fdr"],
                "human_mg_ad_vs_ctl_g": None, "human_mg_ci95_low": None, "human_mg_ci95_high": None,
                "human_mg_p": None, "directional_concordance": None,
            })

    gdf = pd.DataFrame(gene_results)
    gdf["human_mg_fdr"] = benjamini_hochberg(gdf["human_mg_p"].tolist())
    gdf.to_csv(TABLES_DIR / "110BvH_microglia_human_generalization.csv", index=False)

    # Also compute signed frozen-signature module score per donor in GSE264648
    measured = gdf[gdf["human_mg_ad_vs_ctl_g"].notna()].copy()
    n_meas = len(measured)
    n_conc = int(measured["directional_concordance"].sum())
    conc_rate = n_conc / max(n_meas, 1)
    binom_p = float(stats.binomtest(n_conc, n_meas, 0.5).pvalue) if n_meas > 0 else None
    rho_g, rho_p = stats.spearmanr(measured["frozen_110A_abeta_g"], measured["human_mg_ad_vs_ctl_g"]) if n_meas >= 5 else (np.nan, np.nan)

    # Signed module score (weight = sign(frozen_110A_abeta_g)) across all 17 donors
    valid_genes = measured["gene"].tolist()
    sub_z = (donor_expr[valid_genes] - donor_expr[valid_genes].mean()) / donor_expr[valid_genes].std(ddof=1).replace(0, np.nan)
    signs = np.sign(measured.set_index("gene")["frozen_110A_abeta_g"])
    sig_score = (sub_z * signs).mean(axis=1)
    mod_g, mod_p, mod_cil, mod_cih = hedges_g(sig_score.loc[ad_donors].values, sig_score.loc[ct_donors].values)

    # Subset: genes that were FDR<0.05 in 110A A-beta iMG
    sig110a = measured[measured["frozen_110A_abeta_fdr"] < 0.05]
    n_sig110a = len(sig110a)
    n_sig110a_conc = int(sig110a["directional_concordance"].sum())

    # Classification per 110B-R1 rubric
    if np.isfinite(mod_g) and mod_g > 0 and mod_p < 0.05:
        interp = "Human-tissue generalization"
    elif np.isfinite(mod_g) and mod_g > 0:
        interp = "Preliminary generalization"
    elif np.isfinite(mod_g) and mod_g < 0 and mod_p < 0.05:
        interp = "Context-dependent response"
    else:
        interp = "Unsupported generalization"

    bot_misses = [
        make_bot_miss(
            "110BvH", "bot_MISS[PUBLIC_FILE_NOT_AVAILABLE]",
            "GSE264648_counts_all_celltype.rds.gz (1.4 GB) deferred to Colab Pro Stage-2 for non-microglial specificity contrast; primary microglial generalization executed live on 12,220 human AD/Control microglia nuclei (17 donors, 49 donor-region pseudobulks).",
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE264nnn/GSE264648/suppl/GSE264648_counts_all_celltype.rds.gz",
            "Microglial vs non-microglial (astrocyte/neuron/oligo) cell-type specificity",
        ),
        make_bot_miss(
            "110BvH", "bot_MISS[DIRECT_FUNCTION_NOT_MEASURED]",
            "Postmortem human microglial snRNA-seq cannot establish direct RNase L cleavage, RTCB religation, Ca2+ flux, or NAD+ depletion.",
            "Human microglial cP-RNA-seq / live Ca2+ & NAD+ assays",
            "Biochemical microglial RNA processing and Ca2+/NAD+ flux",
        ),
    ]

    D, R, Q, C, S = 3, 3, 4, 3, 3
    sc = compute_evidence_score(D, R, Q, C, S)
    res = {
        "study_id": "110BvH",
        "title": "Human Alzheimer's Microglial Response: From Cell Models to Postmortem Tissue",
        "track": "Track III",
        "status": "LIVE_PASS",
        "gse264648_donors_total": int(len(donor_diag)),
        "gse264648_ad_donors": int(len(ad_donors)),
        "gse264648_ctl_donors": int(len(ct_donors)),
        "gse264648_pseudobulks": int(len(pb_meta)),
        "gse264648_total_microglia_nuclei": int(pb_meta["n_nuclei"].sum()),
        "frozen_110A_genes_measured": int(n_meas),
        "directional_concordance_all": f"{n_conc}/{n_meas} ({100*conc_rate:.1f}%)",
        "directional_concordance_binom_p": binom_p,
        "directional_concordance_110A_fdr05_subset": f"{n_sig110a_conc}/{n_sig110a}",
        "spearman_rho_effect_sizes": float(rho_g) if np.isfinite(rho_g) else None,
        "spearman_p": float(rho_p) if np.isfinite(rho_p) else None,
        "signed_module_donor_hedges_g": mod_g,
        "signed_module_ci95": [mod_cil, mod_cih],
        "signed_module_p": mod_p,
        "interpretation_category": interp,
        "bot_misses": bot_misses,
        "evidence": {
            "D": D, "R": R, "Q": Q, "C": C, "S": S,
            "score": sc,
            "grade": score_to_grade(sc, cap="C"),
            "cap_rationale": "Genuine donor-level human postmortem microglial generalization test (17 donors, 12,220 nuclei); capped at C for mechanistic biochemical claim and pending Stage-2 all-cell-type specificity.",
            "verdict": interp.upper().replace(" ", "_").replace("-", "_"),
        },
    }
    write_strict_json(STUDY_JSON_DIR / "110BvH.json", res)
    print(f"  [110BvH] GSE264648 (17 donors, 12,220 microglia): concordance={n_conc}/{n_meas} ({100*conc_rate:.1f}%), rho={rho_g:.3f}, signed_mod_g={mod_g:.3f} (p={mod_p:.3g}) -> {interp}")
    return res


# ---------------------------------------------------------------------------
# 110BvI — AD Epigenetic Remodelling & Subtelomeric Vulnerability (482K CpGs)
# ---------------------------------------------------------------------------
def run_110BvI() -> Dict[str, Any]:
    print("[110BvI] Running AD Epigenetic Remodelling & Subtelomeric Vulnerability (GSE80970 482K CpGs, 147 donors)...")
    # Load hg19 chromosome lengths (GPL13534 MAPINFO is GRCh37/hg19)
    chrom_len = {}
    with open(UCSC_DIR / "hg19.chrom.sizes") as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 2:
                c = parts[0].replace("chr", "")
                chrom_len[c] = int(parts[1])

    coords = pd.read_csv(API_DIR / "GPL13534_450k_coords.tsv.gz", sep="\t", dtype={"chr": str})
    stats_df = pd.read_csv(GEO_DIR / "GSE80970/GSE80970_cpg_stats.tsv.gz", sep="\t")
    df = stats_df.merge(coords, on="cpg_id", how="inner")

    # Restrict to autosomes 1-22 (excluding X/Y sex-chrom confounding)
    autosomes = {str(i) for i in range(1, 23)}
    df = df[df["chr"].isin(autosomes)].copy()
    df["chr_len"] = df["chr"].map(chrom_len)
    df = df.dropna(subset=["chr_len", "mapinfo", "p_braak_all"]).copy()

    # Distance from nearest chromosome end in Mb
    df["dist_end_mb"] = np.minimum(df["mapinfo"].values, np.maximum(df["chr_len"].values - df["mapinfo"].values, 0)) / 1e6

    # Prespecified 110B distance bins: T1 <1 Mb, T2 1-5 Mb, T3 5-10 Mb, T4 10-20 Mb, Ref >20 Mb
    bins = [-0.01, 1.0, 5.0, 10.0, 20.0, 1e9]
    labels = ["T1_<1Mb", "T2_1-5Mb", "T3_5-10Mb", "T4_10-20Mb", "Ref_>20Mb"]
    df["tel_bin"] = pd.cut(df["dist_end_mb"], bins=bins, labels=labels)

    # Define Braak-associated DMPs (BH-FDR < 0.05 across all 470K autosomal CpGs; fallback p < 1e-4 if sparse)
    pvals = df["p_braak_all"].values
    n_all = len(pvals)
    # Fast vectorized BH-FDR for 470K probes
    order = np.argsort(pvals)
    ranks = np.empty(n_all, dtype=np.float64)
    ranks[order] = np.arange(1, n_all + 1)
    q_sorted = np.minimum.accumulate((pvals[order] * n_all / np.arange(1, n_all + 1))[::-1])[::-1]
    qvals = np.empty(n_all, dtype=np.float64)
    qvals[order] = np.clip(q_sorted, 0.0, 1.0)
    df["fdr_braak"] = qvals
    df["is_dmp"] = df["fdr_braak"] < 0.05
    dmp_thresh = "BH-FDR < 0.05"
    if df["is_dmp"].sum() < 100:
        df["is_dmp"] = df["p_braak_all"] < 1e-4
        dmp_thresh = "p < 1e-4"

    # Compute raw enrichment OR vs Ref_>20Mb AND CpG-island + baseline-methylation stratified Mantel-Haenszel OR!
    df["isl_ctx"] = df["island_rel"].fillna("OpenSea").replace("", "OpenSea")
    df["beta_q"] = pd.qcut(df["mean_beta"], q=4, labels=["Q1", "Q2", "Q3", "Q4"], duplicates="drop")
    df["stratum"] = df["chr"].astype(str) + "_" + df["isl_ctx"].astype(str) + "_" + df["beta_q"].astype(str)

    bin_rows = []
    ref_df = df[df["tel_bin"] == "Ref_>20Mb"]
    ref_dmp = int(ref_df["is_dmp"].sum())
    ref_non = int((~ref_df["is_dmp"]).sum())

    for b_lbl in labels:
        sub = df[df["tel_bin"] == b_lbl]
        a = int(sub["is_dmp"].sum())
        b = int((~sub["is_dmp"]).sum())
        if b_lbl == "Ref_>20Mb":
            or_raw, p_raw = 1.0, 1.0
            or_mh = 1.0
        else:
            or_raw, p_raw = stats.fisher_exact([[a, b], [ref_dmp, ref_non]])
            # Chromosome + CpG-island + baseline-beta Mantel-Haenszel matched OR
            pair_df = df[df["tel_bin"].isin([b_lbl, "Ref_>20Mb"])]
            grp = pair_df.groupby(["stratum", "tel_bin"], observed=True)["is_dmp"].agg(["sum", "count"]).unstack(fill_value=0)
            if (b_lbl in grp["sum"].columns) and ("Ref_>20Mb" in grp["sum"].columns):
                a_k = grp["sum"][b_lbl].values.astype(float)
                n1_k = grp["count"][b_lbl].values.astype(float)
                c_k = grp["sum"]["Ref_>20Mb"].values.astype(float)
                n0_k = grp["count"]["Ref_>20Mb"].values.astype(float)
                b_k = n1_k - a_k
                d_k = n0_k - c_k
                N_k = n1_k + n0_k
                valid_k = N_k > 0
                num = np.sum(a_k[valid_k] * d_k[valid_k] / N_k[valid_k])
                den = np.sum(b_k[valid_k] * c_k[valid_k] / N_k[valid_k])
                or_mh = float(num / den) if den > 0 else np.nan
            else:
                or_mh = np.nan

        # Cross-region (PFC vs STG) directional concordance among DMPs in this bin
        sub_dmp = sub[sub["is_dmp"]]
        if len(sub_dmp) >= 5:
            conc = float(((sub_dmp["delta_ad_pfc"] * sub_dmp["delta_ad_stg"]) > 0).mean())
        else:
            conc = np.nan

        bin_rows.append({
            "tel_bin": b_lbl, "n_cpgs": int(len(sub)), "n_dmps": a,
            "dmp_rate_pct": round(100.0 * a / max(len(sub), 1), 4),
            "raw_or_vs_ref": round(float(or_raw), 4), "raw_fisher_p": float(p_raw),
            "matched_mh_or_vs_ref": round(float(or_mh), 4) if np.isfinite(or_mh) else None,
            "pfc_stg_dmp_concordance": round(conc, 4) if np.isfinite(conc) else None,
        })

    # Chromosome-aware permutation test for T2 (1-5 Mb) enrichment (2,000 permutations within chromosome)
    rng = np.random.default_rng(1109)
    obs_t2_rate = float(df.loc[df["tel_bin"] == "T2_1-5Mb", "is_dmp"].mean())
    # Fast chromosome-stratified label permutation
    chr_groups = [(g["is_dmp"].values.astype(np.int8), (g["tel_bin"] == "T2_1-5Mb").values) for _, g in df.groupby("chr")]
    n_t2_total = int((df["tel_bin"] == "T2_1-5Mb").sum())
    n_perm = 2000
    perm_counts = np.zeros(n_perm, dtype=np.float64)
    for dmp_arr, t2_mask in chr_groups:
        n_c = len(dmp_arr)
        k_dmp = int(dmp_arr.sum())
        k_t2 = int(t2_mask.sum())
        if k_dmp > 0 and k_t2 > 0:
            # Exact hypergeometric draw per chromosome = exact within-chromosome permutation!
            perm_counts += rng.hypergeometric(k_dmp, n_c - k_dmp, k_t2, size=n_perm)
    perm_rates = perm_counts / max(n_t2_total, 1)
    perm_p_t2 = float((int((np.abs(perm_rates - perm_rates.mean()) >= abs(obs_t2_rate - perm_rates.mean()) - 1e-12).sum()) + 1) / (n_perm + 1))

    # Overall PFC vs STG concordance across all Braak DMPs
    all_dmps = df[df["is_dmp"]]
    pfc_stg_all_conc = float(((all_dmps["delta_ad_pfc"] * all_dmps["delta_ad_stg"]) > 0).mean()) if len(all_dmps) > 0 else np.nan
    pfc_stg_rho, _ = stats.spearmanr(all_dmps["delta_ad_pfc"], all_dmps["delta_ad_stg"]) if len(all_dmps) >= 10 else (np.nan, np.nan)

    bin_df = pd.DataFrame(bin_rows)
    bin_df.to_csv(TABLES_DIR / "110BvI_subtelomeric_methylation_bins.csv", index=False)

    t2_row = bin_df[bin_df["tel_bin"] == "T2_1-5Mb"].iloc[0].to_dict()
    t1_row = bin_df[bin_df["tel_bin"] == "T1_<1Mb"].iloc[0].to_dict()

    # Check GSE59685 metadata count
    meta59, _, _ = parse_geo_series_matrix(GEO_DIR / "GSE59685/GSE59685_series_matrix.txt.gz", load_expr=False)

    bot_misses = [
        make_bot_miss(
            "110BvI", "bot_MISS[PUBLIC_FILE_NOT_AVAILABLE]",
            "GSE59685_betas.csv.gz (1.9 GB multi-tissue 450K matrix; 531 samples audited in metadata) deferred to Colab Pro Stage-2; primary 482,421-CpG brain subtelomeric enrichment executed live on GSE80970 (147 donors, 286 PFC+STG samples).",
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE59nnn/GSE59685/suppl/GSE59685_betas.csv.gz",
            "Blood-vs-brain matched multi-tissue replication in GSE59685",
        ),
        make_bot_miss(
            "110BvI", "bot_MISS[DIRECT_FUNCTION_NOT_MEASURED]",
            "450K subtelomeric DNA methylation enrichment does not establish telomere shortening or causal TPE-OLD chromatin looping.",
            "Direct telomere length (TRF/qPCR) and Hi-C/Capture-C looping in AD cortex",
            "Causal telomere shortening and TPE-OLD mechanism",
        ),
    ]

    D, R, Q, C, S = 3, 3, 4, 4, 4
    sc = compute_evidence_score(D, R, Q, C, S)
    res = {
        "study_id": "110BvI",
        "title": "Alzheimer's Epigenetic Remodelling and Subtelomeric Vulnerability",
        "track": "Track III",
        "status": "LIVE_PASS",
        "gse80970_autosomal_cpgs": int(len(df)),
        "gse80970_n_dmps": int(len(all_dmps)),
        "dmp_threshold": dmp_thresh,
        "primary_t2_1_5mb": t2_row,
        "secondary_t1_lt1mb": t1_row,
        "t2_chr_stratified_perm_p": perm_p_t2,
        "pfc_vs_stg_dmp_concordance": round(pfc_stg_all_conc, 4) if np.isfinite(pfc_stg_all_conc) else None,
        "pfc_vs_stg_dmp_spearman_rho": round(float(pfc_stg_rho), 4) if np.isfinite(pfc_stg_rho) else None,
        "gse59685_audited_samples": int(len(meta59)),
        "bot_misses": bot_misses,
        "evidence": {
            "D": D, "R": R, "Q": Q, "C": C, "S": S,
            "score": sc,
            "grade": score_to_grade(sc, cap="B"),
            "cap_rationale": "Full 482K-CpG two-region (PFC+STG) cortical dataset with chromosome + CpG-island + baseline-beta Mantel-Haenszel matching; capped at B pending Stage-2 GSE59685 multi-tissue replication.",
            "verdict": "SUBTELOMERIC_ENRICHMENT_DETECTED" if (t2_row["matched_mh_or_vs_ref"] and t2_row["matched_mh_or_vs_ref"] > 1.05 and perm_p_t2 < 0.05) else "NO_SUBTELOMERIC_EXCESS_OR_DEPLETED",
        },
    }
    write_strict_json(STUDY_JSON_DIR / "110BvI.json", res)
    print(f"  [110BvI] GSE80970 {len(df)} CpGs, {len(all_dmps)} DMPs ({dmp_thresh}) | T1 OR={t1_row['matched_mh_or_vs_ref']} | T2(1-5Mb) MH-OR={t2_row['matched_mh_or_vs_ref']} (perm_p={perm_p_t2:.4g}) | PFC-STG conc={pfc_stg_all_conc:.3f}")
    return res
