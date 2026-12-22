"""Study 107A vNext — Arms 107AvA (v8.0), 107AvB (v11.0), and 107AvC (v7.0)."""
from __future__ import annotations

import json
import math
import re
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .governance import (
    GOVERNANCE_FLAGS,
    bh_fdr,
    bot_miss,
    dersimonian_laird,
    dump_strict_json,
    hedges_g,
    holm_fwer,
    parse_geo_series_matrix,
)


def _wakefield_abf_log(beta: float, se: float, w_sd: float = 0.2) -> float:
    """Log Wakefield Approximate Bayes Factor (log ABF) for a cis-eQTL signal."""
    if se <= 0 or not np.isfinite(beta) or not np.isfinite(se):
        return float("nan")
    v = se * se
    w = w_sd * w_sd
    r = w / (v + w)
    z = beta / se
    return 0.5 * (math.log(1.0 - r) + r * (z * z))


# =============================================================================
# 107AvA v8.0 — Live GTEx v10 (eQTL Catalogue R8) Multi-Tissue cis-eQTL & sQTL
# =============================================================================
def run_107avA_v8(
    cache_dir: Path,
    module_genes: Dict[str, List[str]],
    out_dir: Path,
) -> Dict[str, Any]:
    eqtl_path = cache_dir / "api_live" / "eqtl_107a_live.json"
    ensembl_path = cache_dir / "api_live" / "ensembl_coords_107a.json"
    with eqtl_path.open() as fh:
        eqtl_raw = json.load(fh)
    with ensembl_path.open() as fh:
        ensembl_raw = json.load(fh)

    gene_to_mod = {g: m for m, gs in module_genes.items() for g in gs}
    rows: List[Dict[str, Any]] = []

    for ds_key, ds_obj in eqtl_raw.items():
        qtd = ds_obj["dataset_id"]
        tissue = ds_obj["sample_group"]
        qmethod = ds_obj["quant_method"]
        n_samp = ds_obj["sample_size"]
        for gene, locus in ds_obj.get("loci", {}).items():
            lead = locus.get("lead")
            n_vars = int(locus.get("n_cis_variants", 0))
            if not lead or not lead.get("se") or lead["se"] <= 0:
                rows.append(
                    {
                        "dataset_key": ds_key,
                        "dataset_id": qtd,
                        "tissue": tissue,
                        "quant_method": qmethod,
                        "sample_size": n_samp,
                        "gene": gene,
                        "module": gene_to_mod.get(gene, "Sensitivity"),
                        "n_cis_variants": n_vars,
                        "lead_rsid": None,
                        "lead_variant": None,
                        "beta": None,
                        "se": None,
                        "pvalue": None,
                        "z_score": None,
                        "f_stat": None,
                        "weak_iv_flag": None,
                        "log_abf": None,
                        "pip_approx": None,
                        "status": bot_miss("NO_CIS_SIGNAL_IN_WINDOW"),
                    }
                )
                continue
            beta = float(lead["beta"])
            se = float(lead["se"])
            pval = float(lead["pvalue"])
            z = beta / se
            f_stat = z * z
            labf = _wakefield_abf_log(beta, se, w_sd=0.2)
            # Single-causal-variant posterior inclusion vs null prior pi1=1e-4
            prior_odds = 1e-4 / (1.0 - 1e-4)
            log_post_odds = math.log(prior_odds) + labf
            pip = 1.0 / (1.0 + math.exp(-max(min(log_post_odds, 500.0), -500.0)))
            rows.append(
                {
                    "dataset_key": ds_key,
                    "dataset_id": qtd,
                    "tissue": tissue,
                    "quant_method": qmethod,
                    "sample_size": n_samp,
                    "gene": gene,
                    "module": gene_to_mod.get(gene, "Sensitivity"),
                    "n_cis_variants": n_vars,
                    "lead_rsid": lead.get("rsid"),
                    "lead_variant": lead.get("variant"),
                    "beta": beta,
                    "se": se,
                    "pvalue": pval,
                    "z_score": z,
                    "f_stat": f_stat,
                    "weak_iv_flag": bool(f_stat < 10.0),
                    "log_abf": labf,
                    "pip_approx": pip,
                    "status": "OK",
                }
            )

    df = pd.DataFrame(rows)
    df["q_bh_all"] = bh_fdr(df["pvalue"].tolist())
    # Tissue-specific BH-FDR
    df["q_bh_tissue"] = None
    for dk, idx in df.groupby("dataset_key").groups.items():
        q_vals = bh_fdr(df.loc[idx, "pvalue"].tolist())
        df.loc[idx, "q_bh_tissue"] = q_vals

    # Strong instrument summary (F >= 10 and p < 1e-3)
    ok_df = df[df["status"] == "OK"].copy()
    strong_iv_df = ok_df[(ok_df["f_stat"] >= 10.0) & (ok_df["pvalue"] < 1e-3)].sort_values("pvalue")
    tissue_summary = {}
    for dk, grp in df.groupby("dataset_key"):
        g_ok = grp[grp["status"] == "OK"]
        tissue_summary[dk] = {
            "dataset_id": str(grp["dataset_id"].iloc[0]),
            "sample_size": int(grp["sample_size"].iloc[0]),
            "n_loci_queried": int(len(grp)),
            "n_loci_with_signal": int(len(g_ok)),
            "n_f_ge_10": int((g_ok["f_stat"] >= 10.0).sum()),
            "n_fdr_lt_005": int((g_ok["q_bh_tissue"].astype(float) < 0.05).sum()) if len(g_ok) else 0,
            "top_gene": str(g_ok.sort_values("pvalue").iloc[0]["gene"]) if len(g_ok) else None,
            "top_pvalue": float(g_ok.sort_values("pvalue").iloc[0]["pvalue"]) if len(g_ok) else None,
            "top_f_stat": float(g_ok.sort_values("pvalue").iloc[0]["f_stat"]) if len(g_ok) else None,
        }

    # Cross-tissue brain vs ovary concordance on the 18 flagship loci
    piv_z = ok_df.pivot_table(index="gene", columns="dataset_key", values="z_score", aggfunc="first")
    brain_vs_ovary_r = None
    brain_vs_ovary_p = None
    if "brain_frontal_cortex_ge" in piv_z.columns and "ovary_ge" in piv_z.columns:
        sub = piv_z[["brain_frontal_cortex_ge", "ovary_ge"]].dropna()
        if len(sub) >= 5:
            r_val, p_val = stats.spearmanr(sub["brain_frontal_cortex_ge"].abs(), sub["ovary_ge"].abs())
            brain_vs_ovary_r = float(r_val)
            brain_vs_ovary_p = float(p_val)

    csv_path = out_dir / "107AvA_v8_eqtl_sqtl_audit.csv"
    df.to_csv(csv_path, index=False)

    summary = {
        "arm": "107AvA",
        "version": "v8.0",
        "governance": GOVERNANCE_FLAGS,
        "ensembl_coverage": {
            "grch37_mapped": len(ensembl_raw.get("GRCh37", {})),
            "grch38_mapped": len(ensembl_raw.get("GRCh38", {})),
        },
        "datasets_queried": list(eqtl_raw.keys()),
        "n_total_locus_tissue_tests": int(len(df)),
        "n_valid_cis_signals": int(len(ok_df)),
        "n_strong_iv_f_ge_10_p_lt_1e3": int(len(strong_iv_df)),
        "tissue_summary": tissue_summary,
        "top_10_cis_signals": strong_iv_df[
            ["dataset_key", "gene", "module", "lead_rsid", "beta", "se", "pvalue", "f_stat", "log_abf", "q_bh_tissue"]
        ]
        .head(10)
        .to_dict(orient="records"),
        "brain_ba9_vs_ovary_abs_z_spearman": {
            "rho": brain_vs_ovary_r,
            "pvalue": brain_vs_ovary_p,
        },
        "stage2_drive_archive_gates": {
            "pgc_mdd_bd_scz_ilae_gwas_hyprcoloc": bot_miss("STAGE2_DRIVE_GWAS_ARCHIVE"),
            "bryois_2022_celltype_eqtl_8_celltypes": bot_miss("STAGE2_DRIVE_BRYOIS_ARCHIVE"),
            "pcos_3way_coloc_full_sumstats": bot_miss("STAGE2_DRIVE_PCOS_GWAS_ARCHIVE"),
        },
        "status": "PASS",
    }
    dump_strict_json(summary, out_dir / "107AvA_v8_summary.json")
    return summary


# =============================================================================
# 107AvB v11.0 — Live GSE53987 Multi-Region Brain Transcriptomics (n=205)
# =============================================================================
def run_107avB_v11(
    cache_dir: Path,
    probe_to_gene: Dict[str, str],
    module_genes: Dict[str, List[str]],
    out_dir: Path,
) -> Dict[str, Any]:
    all_genes = {g for gs in module_genes.values() for g in gs} | {"HOXA1", "HOXB1"}
    gene_df, meta_df = parse_geo_series_matrix(
        cache_dir / "GSE53987_matrix.txt.gz", probe_to_gene, target_genes=all_genes
    )

    # Parse clean metadata fields from GSE53987 characteristics
    def _extract_val(s: str) -> str:
        return s.split(":", 1)[1].strip() if ":" in s else s.strip()

    meta_df["sex"] = meta_df["c1"].map(_extract_val).str.upper()
    meta_df["tissue"] = meta_df["c6"].map(_extract_val)
    meta_df["dx"] = meta_df["c7"].map(_extract_val).str.lower()

    # Map region short names
    def _region_code(t: str) -> str:
        tl = t.lower()
        if "pre-frontal" in tl or "ba46" in tl:
            return "BA46_PFC"
        if "hippocampus" in tl:
            return "Hippocampus"
        if "striatum" in tl:
            return "Assoc_Striatum"
        return t

    def _dx_code(d: str) -> str:
        if "control" in d:
            return "CTRL"
        if "major depressive" in d:
            return "MDD"
        if "bipolar" in d:
            return "BD"
        if "schizophrenia" in d:
            return "SCZ"
        return d

    meta_df["region"] = meta_df["tissue"].map(_region_code)
    meta_df["dx_code"] = meta_df["dx"].map(_dx_code)

    # Compute exact Tonic_Bypass_Ratio = log2(2^ABAT + 2^ALDH5A1) - log2(2^GAD1 + 2^GAD2)
    # on log2 expression scale: mean(ABAT, ALDH5A1) - mean(GAD1, GAD2) AND exact linear-sum log2 ratio
    required_tbr = ["ABAT", "ALDH5A1", "GAD1", "GAD2"]
    present_tbr = [g for g in required_tbr if g in gene_df.index]
    if len(present_tbr) == 4:
        lin_catab = np.power(2.0, gene_df.loc["ABAT"]) + np.power(2.0, gene_df.loc["ALDH5A1"])
        lin_synth = np.power(2.0, gene_df.loc["GAD1"]) + np.power(2.0, gene_df.loc["GAD2"])
        tbr_exact = np.log2(lin_catab) - np.log2(lin_synth)
        tbr_logmean = 0.5 * (gene_df.loc["ABAT"] + gene_df.loc["ALDH5A1"]) - 0.5 * (
            gene_df.loc["GAD1"] + gene_df.loc["GAD2"]
        )
    else:
        raise RuntimeError(f"Missing TBR genes in GSE53987: {set(required_tbr) - set(present_tbr)}")

    # Compute per-sample module Z-scores (standardized within each region against CTRL mean/sd)
    mod_scores: Dict[str, pd.Series] = {}
    for mod, gs in module_genes.items():
        g_in = [g for g in gs if g in gene_df.index]
        if not g_in:
            continue
        sub = gene_df.loc[g_in]
        z_sub = pd.DataFrame(index=sub.index, columns=sub.columns, dtype=float)
        for reg in meta_df["region"].unique():
            reg_samps = meta_df.index[meta_df["region"] == reg]
            ctrl_samps = meta_df.index[(meta_df["region"] == reg) & (meta_df["dx_code"] == "CTRL")]
            mu = sub[ctrl_samps].mean(axis=1)
            sd = sub[ctrl_samps].std(axis=1, ddof=1).replace(0, np.nan)
            z_sub[reg_samps] = sub[reg_samps].sub(mu, axis=0).div(sd, axis=0)
        mod_scores[mod] = z_sub.mean(axis=0, skipna=True)

    # Evaluate TBR + all 7 modules across 3 regions x 3 disorders x (All, Female, Male)
    tbr_rows: List[Dict[str, Any]] = []
    mod_rows: List[Dict[str, Any]] = []
    gene_rows: List[Dict[str, Any]] = []

    for reg in ["BA46_PFC", "Hippocampus", "Assoc_Striatum"]:
        for dx in ["MDD", "BD", "SCZ"]:
            for sex_grp in ["ALL", "F", "M"]:
                if sex_grp == "ALL":
                    s_case = meta_df.index[(meta_df["region"] == reg) & (meta_df["dx_code"] == dx)]
                    s_ctrl = meta_df.index[(meta_df["region"] == reg) & (meta_df["dx_code"] == "CTRL")]
                else:
                    s_case = meta_df.index[
                        (meta_df["region"] == reg) & (meta_df["dx_code"] == dx) & (meta_df["sex"] == sex_grp)
                    ]
                    s_ctrl = meta_df.index[
                        (meta_df["region"] == reg) & (meta_df["dx_code"] == "CTRL") & (meta_df["sex"] == sex_grp)
                    ]

                st_exact = hedges_g(tbr_exact[s_case].to_numpy(), tbr_exact[s_ctrl].to_numpy())
                st_logm = hedges_g(tbr_logmean[s_case].to_numpy(), tbr_logmean[s_ctrl].to_numpy())
                tbr_rows.append(
                    {
                        "region": reg,
                        "disorder": dx,
                        "sex_stratum": sex_grp,
                        "n_case": st_exact["n_case"],
                        "n_ctrl": st_exact["n_ctrl"],
                        "tbr_exact_g": st_exact["hedges_g"],
                        "tbr_exact_se": st_exact["se_g"],
                        "tbr_exact_p": st_exact["p_welch"],
                        "tbr_logmean_g": st_logm["hedges_g"],
                        "tbr_logmean_p": st_logm["p_welch"],
                    }
                )

                if sex_grp in {"ALL", "F"}:
                    for mod, ser in mod_scores.items():
                        ms = hedges_g(ser[s_case].to_numpy(), ser[s_ctrl].to_numpy())
                        mod_rows.append(
                            {
                                "region": reg,
                                "disorder": dx,
                                "sex_stratum": sex_grp,
                                "module": mod,
                                "n_genes": sum(1 for g in module_genes[mod] if g in gene_df.index),
                                "n_case": ms["n_case"],
                                "n_ctrl": ms["n_ctrl"],
                                "hedges_g": ms["hedges_g"],
                                "se_g": ms["se_g"],
                                "p_welch": ms["p_welch"],
                            }
                        )

            # Component gene decomposition in ALL stratum
            s_case_all = meta_df.index[(meta_df["region"] == reg) & (meta_df["dx_code"] == dx)]
            s_ctrl_all = meta_df.index[(meta_df["region"] == reg) & (meta_df["dx_code"] == "CTRL")]
            for g in ["ABAT", "ALDH5A1", "GAD1", "GAD2", "GABRA4", "GABRD", "SLC12A5", "SCN8A", "PTGS2", "HDAC4", "CLOCK"]:
                if g not in gene_df.index:
                    continue
                gs_stat = hedges_g(gene_df.loc[g, s_case_all].to_numpy(), gene_df.loc[g, s_ctrl_all].to_numpy())
                gene_rows.append(
                    {
                        "region": reg,
                        "disorder": dx,
                        "gene": g,
                        "hedges_g": gs_stat["hedges_g"],
                        "se_g": gs_stat["se_g"],
                        "p_welch": gs_stat["p_welch"],
                    }
                )

    tbr_df = pd.DataFrame(tbr_rows)
    tbr_df["p_holm_all"] = holm_fwer(tbr_df["tbr_exact_p"].tolist())
    tbr_df["q_bh_all"] = bh_fdr(tbr_df["tbr_exact_p"].tolist())

    mod_df = pd.DataFrame(mod_rows)
    mod_df["q_bh"] = bh_fdr(mod_df["p_welch"].tolist())
    mod_df["p_holm"] = holm_fwer(mod_df["p_welch"].tolist())

    gene_df_out = pd.DataFrame(gene_rows)
    gene_df_out["q_bh"] = bh_fdr(gene_df_out["p_welch"].tolist())

    # Formal sex-by-diagnosis interaction in BA46 MDD (OLS: TBR ~ dx + sex + dx:sex)
    ba46_mdd_ctrl = meta_df[(meta_df["region"] == "BA46_PFC") & (meta_df["dx_code"].isin(["MDD", "CTRL"]))].copy()
    y_int = tbr_exact[ba46_mdd_ctrl.index].to_numpy(dtype=float)
    x_dx = (ba46_mdd_ctrl["dx_code"] == "MDD").astype(float).to_numpy()
    x_f = (ba46_mdd_ctrl["sex"] == "F").astype(float).to_numpy()
    X = np.column_stack([np.ones_like(x_dx), x_dx, x_f, x_dx * x_f])
    beta_ols, _, _, _ = np.linalg.lstsq(X, y_int, rcond=None)
    resid = y_int - X @ beta_ols
    dof = len(y_int) - X.shape[1]
    s2 = float(np.sum(resid ** 2) / max(dof, 1))
    cov_b = s2 * np.linalg.inv(X.T @ X)
    se_int = math.sqrt(float(cov_b[3, 3]))
    t_int = float(beta_ols[3] / se_int)
    p_int = float(2.0 * stats.t.sf(abs(t_int), df=dof))

    tbr_df.to_csv(out_dir / "107AvB_v11_tonic_bypass_ratio.csv", index=False)
    mod_df.to_csv(out_dir / "107AvB_v11_module_zscores.csv", index=False)
    gene_df_out.to_csv(out_dir / "107AvB_v11_component_genes.csv", index=False)

    # Extract key highlights
    ba46_tbr = tbr_df[(tbr_df["region"] == "BA46_PFC") & (tbr_df["sex_stratum"] == "ALL")].to_dict(orient="records")
    ba46_f_tbr = tbr_df[(tbr_df["region"] == "BA46_PFC") & (tbr_df["sex_stratum"] == "F")].to_dict(orient="records")

    summary = {
        "arm": "107AvB",
        "version": "v11.0",
        "governance": GOVERNANCE_FLAGS,
        "dataset": "GSE53987 (GPL570)",
        "n_samples_total": int(len(meta_df)),
        "n_study_genes_mapped": int(len(gene_df)),
        "sample_breakdown": {
            "by_region": meta_df["region"].value_counts().to_dict(),
            "by_dx": meta_df["dx_code"].value_counts().to_dict(),
            "by_sex": meta_df["sex"].value_counts().to_dict(),
        },
        "ba46_tbr_all": ba46_tbr,
        "ba46_tbr_female": ba46_f_tbr,
        "ba46_mdd_sex_interaction": {
            "beta_mdd_x_female": float(beta_ols[3]),
            "se": float(se_int),
            "t": t_int,
            "p": p_int,
            "df": int(dof),
        },
        "top_module_shifts": mod_df.sort_values("p_welch").head(12).to_dict(orient="records"),
        "replication_stage2_gates": {
            "gse80655_dlpfc_rnaseq": bot_miss("STAGE2_DRIVE_GSE80655_COUNTS"),
            "rosmap_dlPFC_pseudobulk": bot_miss("STAGE2_CONTROLLED_ROSMAP"),
        },
        "status": "PASS",
    }
    dump_strict_json(summary, out_dir / "107AvB_v11_summary.json")
    return summary


# =============================================================================
# 107AvC v7.0 — Live GSE4888/GSE6364 Luteal Withdrawal + GSE10946/GSE34526 PCOS
# =============================================================================
def run_107avC_v7(
    cache_dir: Path,
    probe_to_gene: Dict[str, str],
    module_genes: Dict[str, List[str]],
    out_dir: Path,
) -> Dict[str, Any]:
    all_genes = {g for gs in module_genes.values() for g in gs} | {"HOXA1", "HOXB1"}

    # --- 1. GSE4888: Human Endometrial Cycle (PE vs ESE vs MSE vs LSE) ---
    g4888, m4888 = parse_geo_series_matrix(
        cache_dir / "GSE4888_matrix.txt.gz", probe_to_gene, target_genes=all_genes
    )

    def _phase_4888(s: str) -> str:
        sl = s.lower()
        if "proliferative" in sl:
            return "PE"
        if "early secretory" in sl:
            return "ESE"
        if "mid secretory" in sl:
            return "MSE"
        if "late secretory" in sl:
            return "LSE"
        return "AMBIG"

    m4888["phase"] = m4888["c0"].map(_phase_4888)
    lse_ids = m4888.index[m4888["phase"] == "LSE"]
    mse_ids = m4888.index[m4888["phase"] == "MSE"]
    pe_ids = m4888.index[m4888["phase"] == "PE"]

    luteal_rows: List[Dict[str, Any]] = []
    gene_to_mod = {g: m for m, gs in module_genes.items() for g in gs}
    for g in sorted(g4888.index):
        st_lse_pe = hedges_g(g4888.loc[g, lse_ids].to_numpy(), g4888.loc[g, pe_ids].to_numpy())
        st_lse_mse = hedges_g(g4888.loc[g, lse_ids].to_numpy(), g4888.loc[g, mse_ids].to_numpy())
        luteal_rows.append(
            {
                "gene": g,
                "module": gene_to_mod.get(g, "Sensitivity"),
                "gse4888_lse_vs_pe_g": st_lse_pe["hedges_g"],
                "gse4888_lse_vs_pe_p": st_lse_pe["p_welch"],
                "gse4888_lse_vs_mse_g": st_lse_mse["hedges_g"],
                "gse4888_lse_vs_mse_p": st_lse_mse["p_welch"],
            }
        )
    luteal_df = pd.DataFrame(luteal_rows)
    luteal_df["gse4888_lse_vs_pe_q"] = bh_fdr(luteal_df["gse4888_lse_vs_pe_p"].tolist())
    luteal_df["gse4888_lse_vs_mse_q"] = bh_fdr(luteal_df["gse4888_lse_vs_mse_p"].tolist())

    # --- 2. GSE6364: Independent Endometrial Replication (MSE vs PE, Normal) ---
    g6364, m6364 = parse_geo_series_matrix(
        cache_dir / "GSE6364_matrix.txt.gz", probe_to_gene, target_genes=all_genes
    )

    def _grp_6364(s: str) -> Tuple[str, str]:
        sl = s.lower()
        cond = "Endometriosis" if "endometriosis" in sl else "Normal"
        if "proliferative" in sl:
            ph = "PE"
        elif "early secretory" in sl:
            ph = "ESE"
        elif "mid secretory" in sl:
            ph = "MSE"
        else:
            ph = "OTHER"
        return ph, cond

    parsed_6364 = m6364["c0"].map(_grp_6364)
    m6364["phase"] = [p[0] for p in parsed_6364]
    m6364["cond"] = [p[1] for p in parsed_6364]

    n_mse_6364 = m6364.index[(m6364["phase"] == "MSE") & (m6364["cond"] == "Normal")]
    n_pe_6364 = m6364.index[(m6364["phase"] == "PE") & (m6364["cond"] == "Normal")]

    rep_map = {}
    for g in sorted(g6364.index):
        st = hedges_g(g6364.loc[g, n_mse_6364].to_numpy(), g6364.loc[g, n_pe_6364].to_numpy())
        rep_map[g] = (st["hedges_g"], st["p_welch"])

    luteal_df["gse6364_mse_vs_pe_g"] = luteal_df["gene"].map(lambda g: rep_map.get(g, (None, None))[0])
    luteal_df["gse6364_mse_vs_pe_p"] = luteal_df["gene"].map(lambda g: rep_map.get(g, (None, None))[1])
    luteal_df["gse6364_mse_vs_pe_q"] = bh_fdr(luteal_df["gse6364_mse_vs_pe_p"].tolist())

    # Cross-cohort luteal concordance (GSE4888 MSE vs PE vs GSE6364 Normal MSE vs PE)
    mse4888_g = {}
    for g in sorted(g4888.index):
        st = hedges_g(g4888.loc[g, mse_ids].to_numpy(), g4888.loc[g, pe_ids].to_numpy())
        mse4888_g[g] = st["hedges_g"]
    luteal_df["gse4888_mse_vs_pe_g"] = luteal_df["gene"].map(mse4888_g)

    conc_sub = luteal_df[["gse4888_mse_vs_pe_g", "gse6364_mse_vs_pe_g"]].dropna()
    luteal_rho, luteal_rho_p = stats.spearmanr(conc_sub["gse4888_mse_vs_pe_g"], conc_sub["gse6364_mse_vs_pe_g"])
    sign_conc = float(
        np.mean(np.sign(conc_sub["gse4888_mse_vs_pe_g"]) == np.sign(conc_sub["gse6364_mse_vs_pe_g"]))
    )

    # --- 3. Two-Cohort PCOS Ovarian Granulosa Meta-Analysis (GSE10946 + GSE34526) ---
    g10946, m10946 = parse_geo_series_matrix(
        cache_dir / "GSE10946_matrix.txt.gz", probe_to_gene, target_genes=all_genes
    )

    # CRITICAL FIX: match nonPCOS/normal/control BEFORE pcos!
    def _pcos_10946(title: str) -> str:
        tl = title.lower()
        if re.search(r"non[-_ ]?pcos|normal|control", tl):
            return "CTRL"
        if "pcos" in tl:
            return "PCOS"
        return "UNKNOWN"

    m10946["group"] = m10946["title"].map(_pcos_10946)
    g34526, m34526 = parse_geo_series_matrix(
        cache_dir / "GSE34526_matrix.txt.gz", probe_to_gene, target_genes=all_genes
    )

    def _pcos_34526(s: str) -> str:
        sl = s.lower()
        if "normal" in sl or "control" in sl:
            return "CTRL"
        if "polycystic" in sl or "pcos" in sl:
            return "PCOS"
        return "UNKNOWN"

    m34526["group"] = m34526["c1"].map(_pcos_34526)

    p10946_case = m10946.index[m10946["group"] == "PCOS"]
    p10946_ctrl = m10946.index[m10946["group"] == "CTRL"]
    p34526_case = m34526.index[m34526["group"] == "PCOS"]
    p34526_ctrl = m34526.index[m34526["group"] == "CTRL"]

    common_pcos_genes = sorted(set(g10946.index) & set(g34526.index))
    pcos_rows: List[Dict[str, Any]] = []
    for g in common_pcos_genes:
        s1 = hedges_g(g10946.loc[g, p10946_case].to_numpy(), g10946.loc[g, p10946_ctrl].to_numpy())
        s2 = hedges_g(g34526.loc[g, p34526_case].to_numpy(), g34526.loc[g, p34526_ctrl].to_numpy())
        dl = dersimonian_laird([s1["hedges_g"], s2["hedges_g"]], [s1["se_g"], s2["se_g"]])
        pcos_rows.append(
            {
                "gene": g,
                "module": gene_to_mod.get(g, "Sensitivity"),
                "gse10946_g": s1["hedges_g"],
                "gse10946_se": s1["se_g"],
                "gse10946_p": s1["p_welch"],
                "gse34526_g": s2["hedges_g"],
                "gse34526_se": s2["se_g"],
                "gse34526_p": s2["p_welch"],
                "meta_dl_g": dl["effect"],
                "meta_dl_se": dl["se"],
                "meta_dl_z": dl["z"],
                "meta_dl_p": dl["p"],
                "meta_I2": dl["I2"],
                "same_direction": bool(
                    s1["hedges_g"] is not None
                    and s2["hedges_g"] is not None
                    and np.sign(s1["hedges_g"]) == np.sign(s2["hedges_g"])
                ),
            }
        )
    pcos_df = pd.DataFrame(pcos_rows)
    pcos_df["meta_dl_q"] = bh_fdr(pcos_df["meta_dl_p"].tolist())

    # Module-level PCOS enrichment with 10,000x permutation calibration
    rng = np.random.default_rng(GOVERNANCE_FLAGS["SEED"])
    all_meta_z = pcos_df["meta_dl_z"].dropna().to_numpy(dtype=float)
    pcos_mod_rows: List[Dict[str, Any]] = []
    for mod in module_genes.keys():
        sub_m = pcos_df[pcos_df["module"] == mod]["meta_dl_z"].dropna().to_numpy(dtype=float)
        k_m = len(sub_m)
        if k_m == 0:
            continue
        obs_mean_z = float(np.mean(sub_m))
        obs_abs_z = float(np.mean(np.abs(sub_m)))
        # 10,000 random subsets of size k_m from the 95-gene panel
        perm_idx = rng.integers(0, len(all_meta_z), size=(10000, k_m))
        perm_means = all_meta_z[perm_idx].mean(axis=1)
        p_perm_two = float((np.sum(np.abs(perm_means) >= abs(obs_mean_z)) + 1) / 10001.0)
        pcos_mod_rows.append(
            {
                "module": mod,
                "n_genes": k_m,
                "mean_meta_z": obs_mean_z,
                "mean_abs_meta_z": obs_abs_z,
                "p_perm_10k": p_perm_two,
            }
        )
    pcos_mod_df = pd.DataFrame(pcos_mod_rows)

    luteal_df.to_csv(out_dir / "107AvC_v7_luteal_withdrawal.csv", index=False)
    pcos_df.to_csv(out_dir / "107AvC_v7_pcos_meta.csv", index=False)
    pcos_mod_df.to_csv(out_dir / "107AvC_v7_pcos_module_perm.csv", index=False)

    # Flagship luteal withdrawal markers
    flagship_genes = ["IL1B", "PTGS2", "PER2", "CLOCK", "ABAT", "ALDH5A1", "HDAC4", "CYP17A1", "CYP19A1", "LHCGR", "FSHR"]
    luteal_flagship = luteal_df[luteal_df["gene"].isin(flagship_genes)].to_dict(orient="records")
    pcos_top = pcos_df.sort_values("meta_dl_p").head(12).to_dict(orient="records")

    summary = {
        "arm": "107AvC",
        "version": "v7.0",
        "governance": GOVERNANCE_FLAGS,
        "cohorts": {
            "GSE4888": m4888["phase"].value_counts().to_dict(),
            "GSE6364": {
                "normal_mse": int(len(n_mse_6364)),
                "normal_pe": int(len(n_pe_6364)),
                "total": int(len(m6364)),
            },
            "GSE10946": m10946["group"].value_counts().to_dict(),
            "GSE34526": m34526["group"].value_counts().to_dict(),
        },
        "luteal_cross_cohort_concordance": {
            "n_genes": int(len(conc_sub)),
            "spearman_rho": float(luteal_rho),
            "spearman_p": float(luteal_rho_p),
            "sign_concordance": sign_conc,
        },
        "luteal_flagship_markers": luteal_flagship,
        "pcos_meta_top12": pcos_top,
        "pcos_module_permutation_10k": pcos_mod_rows,
        "status": "PASS",
    }
    dump_strict_json(summary, out_dir / "107AvC_v7_summary.json")
    return summary
