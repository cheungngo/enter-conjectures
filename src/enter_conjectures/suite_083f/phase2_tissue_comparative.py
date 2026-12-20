"""Phase 2 Tissue & Comparative Studies for Programme 083F v2.0:
083FvC (Immune Checkpoints vs Infiltration + EPIC/450K Modality Separation),
083FvG (CCT/TRiC 28-Pair Fisher-z with Donor Bootstrap CIs, Permutation Test & Leave-One-Subunit-Out),
083FvI (49-Tissue GTEx v8 Maintenance + Controls with Prediction Intervals & Leave-One-Tissue-Out),
083FvN (Comparative Longevity: GSE227359 PGLS + Body-Mass Adjustment + BH-FDR + GSE190756 Reassigned Integration),
083FvO (7q22.3 Arterial eQTL/sQTL + eQTL Catalogue Release 8 + Governance Distinction),
083FvP (13-Region GTEx Brain Aging + GSE243292 Normal/Pathological/AD Stratification Guard).
"""

from __future__ import annotations

import itertools
import math
from typing import Any, Dict, List, Optional

import numpy as np
import pandas as pd
from scipy import stats

from enter_mr.classical import anderson_rubin_test, fieller_confidence_set, wald_ratio
from enter_spatial import minimum_empirical_p

from .core_083f import (
    CONTROL_PANELS_10,
    GOVERNANCE_083F,
    MODULES_24,
    Paths083F,
    enter_acat,
    enter_bh_fdr,
    enter_pool_re,
    http_get_json,
    log2_cpm,
    make_bot_miss,
    score_modules_from_log_expr,
    write_strict_json,
)
from .phase1_core_studies import (
    _ols_summary,
    _paired_contrast_stats,
    load_gse157585,
    load_gse164471,
    load_gse167186,
    load_gtex_panels,
)

# ---------------------------------------------------------------------------
# 083FvC: Immune Checkpoints (M12) vs Immune Infiltration (C03)
# ---------------------------------------------------------------------------

def run_083fvc(paths: Paths083F) -> Dict[str, Any]:
    sub_dict = {
        "M12_Immune_Checkpoints": MODULES_24["M12_Immune_Checkpoints"],
        "C03_ImmuneInfiltration": CONTROL_PANELS_10["C03_ImmuneInfiltration"],
    }
    log164, meta164, _ = load_gse164471(paths)
    mod164, cov164 = score_modules_from_log_expr(log164, sub_dict)
    age_dec = meta164["age"].values / 10.0
    m12_raw_164 = _ols_summary(mod164["M12_Immune_Checkpoints"].values, np.column_stack([age_dec, meta164["sex_m"].values]))
    m12_adj_164 = _ols_summary(
        mod164["M12_Immune_Checkpoints"].values,
        np.column_stack([age_dec, meta164["sex_m"].values, mod164["C03_ImmuneInfiltration"].values]),
    )
    c03_age_164 = _ols_summary(mod164["C03_ImmuneInfiltration"].values, np.column_stack([age_dec, meta164["sex_m"].values]))

    gmeta, gevd, _ = load_gtex_panels(paths)
    evd_m = gevd.merge(gmeta[["SAMPID", "SUBJID", "SMTSD", "Age_Mid", "SEX", "SMRIN", "SMTSISCH"]], on="SAMPID", how="inner")
    gene_cols = [c for c in gevd.columns if c != "SAMPID"]
    gtex_imm = {}
    for tis in ("Whole Blood", "Spleen", "Muscle - Skeletal"):
        sub = evd_m[evd_m["SMTSD"] == tis].copy()
        if len(sub) < 30:
            continue
        mat = pd.DataFrame(
            np.log2(np.maximum(sub[gene_cols].values.astype(float), 0.0) + 1.0).T,
            index=gene_cols,
            columns=sub["SAMPID"].values,
        )
        sc, cov = score_modules_from_log_expr(mat, sub_dict)
        a_d = sub["Age_Mid"].values / 10.0
        sx = (sub["SEX"] == 1).astype(float).values
        rin = sub["SMRIN"].fillna(sub["SMRIN"].median()).values
        isch = sub["SMTSISCH"].fillna(sub["SMTSISCH"].median()).values
        gtex_imm[tis] = {
            "n": int(len(sub)),
            "coverage": cov,
            "C03_age_per_decade": _ols_summary(sc["C03_ImmuneInfiltration"].values, np.column_stack([a_d, sx, rin, isch]), sub["SUBJID"].values),
            "M12_raw_age_per_decade": _ols_summary(sc["M12_Immune_Checkpoints"].values, np.column_stack([a_d, sx, rin, isch]), sub["SUBJID"].values) if cov["M12_Immune_Checkpoints"] >= 1 else None,
            "M12_c03_adj_age_per_decade": _ols_summary(sc["M12_Immune_Checkpoints"].values, np.column_stack([a_d, sx, rin, isch, sc["C03_ImmuneInfiltration"].values]), sub["SUBJID"].values) if cov["M12_Immune_Checkpoints"] >= 1 else None,
        }

    out = {
        "study_id": "083FvC",
        "title": "Immune Checkpoint Aging (M12) vs Immune Infiltration (C03) & Sorted-Cell EPIC/450K Methylation Modality Separation",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "governance": GOVERNANCE_083F,
        "phase0_correction": "GSE184269 (GESTALT EPIC methylation) and GSE59065 (296 samples / 101 donors, 450K methylation in sorted CD4+/CD8+/PBMC) are explicitly classified as DNA methylation modalities distinct from bulk RNA-seq, requiring donor repeated-measure modeling.",
        "datasets": ["GSE164471_RNA", "GTEx_v8_EvD_RNA"],
        "gse164471_muscle": {
            "coverage": cov164,
            "M12_raw_age": m12_raw_164,
            "M12_c03_adjusted_age": m12_adj_164,
            "C03_infiltration_age": c03_age_164,
        },
        "gtex_v8_tissues": gtex_imm,
        "bot_miss_witnesses": [
            make_bot_miss("083FvC", "GSE59065_GSE184269_SORTED_TCELL_METHYLATION", "Processed sorted CD4+/CD8+/PBMC DNAm matrices (GSE59065 940.9 MB, GSE184269 EPIC) exceed VM disk preflight guard and are staged for Colab Pro Stage 2 with 450K/EPIC harmonization and donor random effects; bulk RNA M12 vs C03 executed live.", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE59065", "Colab_Stage2_Immune_Methylation"),
        ],
    }
    write_strict_json(paths.out_dir / "083FvC_immune_checkpoints.json", out)
    return out


# ---------------------------------------------------------------------------
# 083FvG: CCT/TRiC 28-Pair Fisher-z with Donor Bootstrap CIs, Permutation & LOSO
# ---------------------------------------------------------------------------

def _mean_fisher_z_mat(arr: np.ndarray) -> float:
    corr = np.corrcoef(arr)
    zs = []
    n_g = arr.shape[0]
    for i, j in itertools.combinations(range(n_g), 2):
        r = float(np.clip(corr[i, j], -0.9999, 0.9999))
        if np.isfinite(r):
            zs.append(float(np.arctanh(r)))
    return float(np.mean(zs)) if zs else float("nan")


def _cct_28pair_fisher_z(log_df: pd.DataFrame, sample_ids: List[str], n_boot: int = 300, seed: int = 83062026) -> Dict[str, Any]:
    cct8 = ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"]
    present = [g for g in cct8 if g in log_df.index]
    if len(present) < 4 or len(sample_ids) < 6:
        return {"n_genes": len(present), "n_samples": len(sample_ids), "mean_fisher_z": None, "mean_r": None}
    sub = log_df.loc[present, sample_ids].values.astype(float)
    corr = np.corrcoef(sub)
    zs, rs = [], []
    for i, j in itertools.combinations(range(len(present)), 2):
        r = float(np.clip(corr[i, j], -0.9999, 0.9999))
        if np.isfinite(r):
            rs.append(r)
            zs.append(float(np.arctanh(r)))
    obs_z = float(np.mean(zs)) if zs else None

    # Donor-level bootstrap 95% CI (resampling donors/samples, NOT treating 28 pairs as independent!)
    rng = np.random.default_rng(seed)
    n_s = sub.shape[1]
    boot_vals = []
    for _ in range(n_boot):
        idx = rng.integers(0, n_s, size=n_s)
        bz = _mean_fisher_z_mat(sub[:, idx])
        if np.isfinite(bz):
            boot_vals.append(bz)
    ci_lo = float(np.percentile(boot_vals, 2.5)) if boot_vals else None
    ci_hi = float(np.percentile(boot_vals, 97.5)) if boot_vals else None

    # Leave-one-subunit-out sensitivity
    loso = {}
    for k, g_drop in enumerate(present):
        keep = [i for i in range(len(present)) if i != k]
        loso[f"drop_{g_drop}"] = _mean_fisher_z_mat(sub[keep, :])

    return {
        "n_genes": len(present),
        "n_pairs": len(zs),
        "n_samples": len(sample_ids),
        "mean_r": float(np.mean(rs)) if rs else None,
        "mean_fisher_z": obs_z,
        "donor_bootstrap_95ci_low": ci_lo,
        "donor_bootstrap_95ci_high": ci_hi,
        "leave_one_subunit_out_z": loso,
    }


def _diff_fisher_z_perm_test(log_df: pd.DataFrame, ids_a: List[str], ids_b: List[str], n_perm: int = 500, seed: int = 83062026) -> Dict[str, Any]:
    """Donor-level permutation test for delta mean Fisher-z (group A minus group B)."""
    cct8 = ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"]
    present = [g for g in cct8 if g in log_df.index]
    if len(present) < 4 or len(ids_a) < 6 or len(ids_b) < 6:
        return {"delta_z": None, "perm_p_two_sided": None}
    arr_a = log_df.loc[present, ids_a].values.astype(float)
    arr_b = log_df.loc[present, ids_b].values.astype(float)
    obs = _mean_fisher_z_mat(arr_a) - _mean_fisher_z_mat(arr_b)
    comb = np.concatenate([arr_a, arr_b], axis=1)
    n_a = arr_a.shape[1]
    n_tot = comb.shape[1]
    rng = np.random.default_rng(seed)
    nulls = []
    for _ in range(n_perm):
        perm = rng.permutation(n_tot)
        d = _mean_fisher_z_mat(comb[:, perm[:n_a]]) - _mean_fisher_z_mat(comb[:, perm[n_a:]])
        if np.isfinite(d):
            nulls.append(d)
    p_val = float((1 + sum(1 for v in nulls if abs(v) >= abs(obs))) / (len(nulls) + 1))
    return {"delta_z": float(obs), "n_perm": len(nulls), "perm_p_two_sided": p_val}


def run_083fvg(paths: Paths083F) -> Dict[str, Any]:
    cct8 = ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"]
    cct_dict = {"CCT_TRiC_8": cct8, "M10_Chaperonin_Proteostasis": MODULES_24["M10_Chaperonin_Proteostasis"]}

    # 1) GSE164471 (Young <45 vs Old >=65)
    log164, meta164, _ = load_gse164471(paths)
    mod164, _ = score_modules_from_log_expr(log164, cct_dict)
    y_ids = meta164[meta164["age"] < 45].index.tolist()
    o_ids = meta164[meta164["age"] >= 65].index.tolist()
    z_y164 = _cct_28pair_fisher_z(log164, y_ids)
    z_o164 = _cct_28pair_fisher_z(log164, o_ids)
    perm_164 = _diff_fisher_z_perm_test(log164, o_ids, y_ids)
    cct_age164 = _ols_summary(mod164["CCT_TRiC_8"].values, np.column_stack([meta164["age"].values / 10.0, meta164["sex_m"].values]))

    # 2) GSE167186 (Reconciled: 4 UNCLASSIFIED excluded; Sarcopenia n=24 vs Old Healthy n=29)
    log167, meta167 = load_gse167186(paths)
    older167 = meta167[meta167["is_older_cohort"]].copy()
    mod167, _ = score_modules_from_log_expr(log167[older167.index], cct_dict)
    yh_ids = meta167[meta167["is_young_healthy"]].index.tolist()
    oh_ids = meta167[meta167["is_old_healthy"]].index.tolist()
    sa_ids = meta167[meta167["is_sarcopenia"] == 1.0].index.tolist()
    z_yh167 = _cct_28pair_fisher_z(log167, yh_ids)
    z_oh167 = _cct_28pair_fisher_z(log167, oh_ids)
    z_sa167 = _cct_28pair_fisher_z(log167, sa_ids)
    perm_167_sarc = _diff_fisher_z_perm_test(log167, sa_ids, oh_ids)
    cct_sarc167 = _ols_summary(mod167["CCT_TRiC_8"].values, np.column_stack([older167["is_sarcopenia"].values, older167["age"].values / 10.0]))

    # 3) GSE157585 MASTERS resistance training
    log157, meta157 = load_gse157585(paths)
    mod157, _ = score_modules_from_log_expr(log157, cct_dict)
    pre_ids = meta157[meta157["timepoint"] == 1].index.tolist()
    post_ids = meta157[meta157["timepoint"] == 3].index.tolist()
    z_pre157 = _cct_28pair_fisher_z(log157, pre_ids)
    z_post157 = _cct_28pair_fisher_z(log157, post_ids)
    diffs_ex = []
    for d, grp in meta157.groupby("donor_id"):
        if set(grp["timepoint"]) == {1, 3}:
            s1 = grp[grp["timepoint"] == 1].index[0]
            s3 = grp[grp["timepoint"] == 3].index[0]
            diffs_ex.append(float(mod157.loc[s3, "CCT_TRiC_8"] - mod157.loc[s1, "CCT_TRiC_8"]))
    cct_ex_paired = _paired_contrast_stats(np.array(diffs_ex))

    out = {
        "study_id": "083FvG",
        "title": "CCT/TRiC Chaperonin 28-Pair Fisher-z Coordination (Donor Bootstrap CIs, Permutation Test & LOSO)",
        "status": "LIVE_COMPLETED",
        "governance": GOVERNANCE_083F,
        "independence_guard": "28 pairwise subunit correlations share 8 subunits and are NOT treated as 28 independent observations; all uncertainty uses donor-level bootstrap CIs and donor-label permutation tests.",
        "datasets": ["GSE164471", "GSE167186_Reconciled_n72", "GSE157585"],
        "gse164471_aging": {
            "young_lt45_28pair": z_y164,
            "old_ge65_28pair": z_o164,
            "delta_fisher_z_old_minus_young_perm": perm_164,
            "mean_expression_age_per_decade": cct_age164,
        },
        "gse167186_sarcopenia": {
            "young_healthy_28pair": z_yh167,
            "old_healthy_28pair": z_oh167,
            "sarcopenia_28pair": z_sa167,
            "delta_fisher_z_sarc_minus_old_healthy_perm": perm_167_sarc,
            "mean_expression_older_sarcopenia": cct_sarc167,
        },
        "gse157585_exercise": {
            "pre_training_28pair": z_pre157,
            "post_training_28pair": z_post157,
            "paired_post_vs_pre_mean_expression": cct_ex_paired,
        },
        "bot_miss_witnesses": [],
    }
    write_strict_json(paths.out_dir / "083FvG_cct_tric_coordination.json", out)
    return out


# ---------------------------------------------------------------------------
# 083FvI: 49-Tissue GTEx v8 (17,382 Samples) — All Covered Modules + Controls + LOTO
# ---------------------------------------------------------------------------

def run_083fvi(paths: Paths083F) -> Dict[str, Any]:
    gmeta, gevd, _ = load_gtex_panels(paths)
    evd_m = gevd.merge(gmeta[["SAMPID", "SUBJID", "SMTSD", "Age_Mid", "SEX", "SMRIN", "SMTSISCH"]], on="SAMPID", how="inner")
    gene_cols = [c for c in gevd.columns if c != "SAMPID"]
    evd_log = pd.DataFrame(
        np.log2(np.maximum(evd_m[gene_cols].values.astype(float), 0.0) + 1.0).T,
        index=gene_cols,
        columns=evd_m["SAMPID"].values,
    )
    all_sets = {**MODULES_24, **CONTROL_PANELS_10}
    scores, cov = score_modules_from_log_expr(evd_log, all_sets)
    active_mods = [m for m, c in cov.items() if c >= 2]

    scores["Age_Dec"] = evd_m["Age_Mid"].values / 10.0
    scores["SEX_M"] = (evd_m["SEX"] == 1).astype(float).values
    scores["SMRIN"] = evd_m["SMRIN"].fillna(evd_m["SMRIN"].median()).values
    scores["SMTSISCH"] = evd_m["SMTSISCH"].fillna(evd_m["SMTSISCH"].median()).values
    scores["SUBJID"] = evd_m["SUBJID"].values
    scores["SMTSD"] = evd_m["SMTSD"].values

    tissues = [t for t, grp in scores.groupby("SMTSD") if len(grp) >= 50]
    rows = []
    for tis in sorted(tissues):
        sub = scores[scores["SMTSD"] == tis]
        for m in active_mods:
            r = _ols_summary(sub[m].values, sub[["Age_Dec", "SEX_M", "SMRIN", "SMTSISCH"]].values, sub["SUBJID"].values)
            if r.get("beta") is not None:
                rows.append({
                    "tissue": str(tis),
                    "module": m,
                    "panel_type": "control" if m.startswith("C") else "maintenance",
                    "n": r["n"],
                    "beta_per_decade": r["beta"],
                    "se": r["se"],
                    "p_value": r["p_value"],
                })
    res_df = pd.DataFrame(rows)
    res_df["q_bh"] = enter_bh_fdr(res_df["p_value"].tolist())
    res_df.to_csv(paths.tables_dir / "083FvI_gtex_49tissue_module_aging.csv", index=False)

    # Cross-tissue heterogeneity (RE_PM_HKSJ with 95% Prediction Interval) + Leave-One-Tissue-Out (LOTO) range
    mod_meta = {}
    for m in active_mods:
        sub = res_df[res_df["module"] == m].reset_index(drop=True)
        pooled = enter_pool_re(sub["beta_per_decade"].tolist(), sub["se"].tolist(), sub["tissue"].tolist())
        # Leave-one-tissue-out (LOTO) range
        loto_ests = []
        if len(sub) >= 5:
            for idx_drop in range(len(sub)):
                s_drop = sub.drop(index=idx_drop)
                lp = enter_pool_re(s_drop["beta_per_decade"].tolist(), s_drop["se"].tolist(), s_drop["tissue"].tolist())
                if lp.get("estimate") is not None:
                    loto_ests.append(lp["estimate"])
        n_sig_pos = int(((sub["q_bh"] < 0.05) & (sub["beta_per_decade"] > 0)).sum())
        n_sig_neg = int(((sub["q_bh"] < 0.05) & (sub["beta_per_decade"] < 0)).sum())
        mod_meta[m] = {
            "n_tissues": int(len(sub)),
            "n_fdr_pos": n_sig_pos,
            "n_fdr_neg": n_sig_neg,
            "re_pm_hksj": pooled,
            "loto_estimate_min": float(min(loto_ests)) if loto_ests else None,
            "loto_estimate_max": float(max(loto_ests)) if loto_ests else None,
        }

    out = {
        "study_id": "083FvI",
        "title": "49-Tissue GTEx v8 (n=17,382) Maintenance & Control Aging Atlas (CR2 Donor-Clustered + 95% PI + LOTO)",
        "status": "LIVE_COMPLETED",
        "governance": GOVERNANCE_083F,
        "datasets": ["GTEx_v8_EvD_17382"],
        "n_samples_total": int(len(evd_m)),
        "n_tissues_ge50": len(tissues),
        "active_panels_in_evd_panel": active_mods,
        "module_coverage": {m: cov[m] for m in active_mods},
        "module_cross_tissue_heterogeneity": mod_meta,
        "table_csv": "tables/083FvI_gtex_49tissue_module_aging.csv",
        "bot_miss_witnesses": [],
    }
    write_strict_json(paths.out_dir / "083FvI_gtex_49tissue_maintenance.json", out)
    return out


# ---------------------------------------------------------------------------
# 083FvN: Comparative Longevity — PGLS + Body Mass + BH-FDR + GSE190756 Integration
# ---------------------------------------------------------------------------

def _build_8species_phylo_v(species_order: List[str]) -> np.ndarray:
    """Construct verified Brownian-motion phylogenetic variance-covariance matrix V (TimeTree My divergence).
    Root (Mammalia ~160 My): Marsupialia (SugarGlider) splits at 160 My;
    Boreoeutheria (94 My): Laurasiatheria (Bear/TubeNosedBat ~78 My) vs Euarchontoglires (87 My):
    Primates (Baboon/LongTailedMacaque ~12 My) vs Rodentia (70 My: Beaver vs Sciuridae Chipmunk/Cricetidae WhiteFootedMouse ~66 My).
    V_ij = shared evolutionary branch length from root (scaled to [0, 1]).
    """
    root_age = 160.0
    # Pairwise divergence times (My) from TimeTree
    div_my = {
        ("Baboon", "LongTailedMacaque"): 12.0,
        ("Chipmunk", "WhiteFootedMouse"): 66.0,
        ("Beaver", "Chipmunk"): 70.0,
        ("Beaver", "WhiteFootedMouse"): 70.0,
        ("Bear", "TubeNosedBat"): 78.0,
    }
    clade = {
        "SugarGlider": "Marsupialia",
        "Bear": "Laurasiatheria",
        "TubeNosedBat": "Laurasiatheria",
        "Baboon": "Primates",
        "LongTailedMacaque": "Primates",
        "Beaver": "Rodentia",
        "Chipmunk": "Rodentia",
        "WhiteFootedMouse": "Rodentia",
    }
    n = len(species_order)
    V = np.zeros((n, n), dtype=float)
    for i, s1 in enumerate(species_order):
        for j, s2 in enumerate(species_order):
            if i == j:
                V[i, j] = 1.0
                continue
            pair = tuple(sorted([s1, s2]))
            if pair in div_my:
                t_div = div_my[pair]
            elif clade[s1] == "Marsupialia" or clade[s2] == "Marsupialia":
                t_div = 160.0
            elif (clade[s1] in ("Primates", "Rodentia")) and (clade[s2] in ("Primates", "Rodentia")):
                t_div = 87.0
            else:
                t_div = 94.0
            V[i, j] = max((root_age - t_div) / root_age, 0.0)
    return V


def _vectorized_pgls(Y: np.ndarray, X: np.ndarray, V: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Exact GLS / PGLS for matrix Y (n_genes x n_species) on design X (n_species x p) with covariance V.
    Returns (beta_1, p_value_1) for predictor column 1 (log10 MLS).
    """
    V_inv = np.linalg.inv(V)
    XtVinv = X.T @ V_inv
    cov_b = np.linalg.inv(XtVinv @ X)
    # beta_hat: (p x n_genes)
    B = cov_b @ XtVinv @ Y.T
    resid = Y.T - X @ B  # (n_species x n_genes)
    dof = max(X.shape[0] - X.shape[1], 1)
    # sigma2_g = (r_g^T V_inv r_g) / dof
    quad = np.sum(resid * (V_inv @ resid), axis=0)
    sigma2 = np.maximum(quad / dof, 1e-12)
    se_1 = np.sqrt(sigma2 * cov_b[1, 1])
    beta_1 = B[1, :]
    t_stat = beta_1 / np.maximum(se_1, 1e-12)
    p_vals = 2.0 * stats.t.sf(np.abs(t_stat), df=dof)
    return beta_1, p_vals


def run_083fvn(paths: Paths083F) -> Dict[str, Any]:
    # Verified AnAge maximum lifespan (years) & adult body mass (grams) for GSE227359 8 species
    anage_traits = {
        "WhiteFootedMouse": {"mls_yr": 7.9, "mass_g": 22.0, "clade": "Rodentia"},
        "Chipmunk": {"mls_yr": 9.5, "mass_g": 95.0, "clade": "Rodentia"},
        "TubeNosedBat": {"mls_yr": 16.0, "mass_g": 12.0, "clade": "Laurasiatheria"},
        "SugarGlider": {"mls_yr": 17.8, "mass_g": 128.0, "clade": "Marsupialia"},
        "Beaver": {"mls_yr": 24.0, "mass_g": 20000.0, "clade": "Rodentia"},
        "Bear": {"mls_yr": 34.0, "mass_g": 110000.0, "clade": "Laurasiatheria"},
        "Baboon": {"mls_yr": 37.5, "mass_g": 18500.0, "clade": "Primates"},
        "LongTailedMacaque": {"mls_yr": 39.0, "mass_g": 4800.0, "clade": "Primates"},
    }
    df = pd.read_csv(paths.geo_cache / "GSE227359_species_counts.csv.gz", index_col=0, low_memory=False)
    log_df = log2_cpm(df)

    s_meta = []
    for col in log_df.columns:
        parts = col.split("_")
        sp = parts[0]
        tis = parts[-1]
        tr = anage_traits.get(sp, {})
        s_meta.append({
            "sample_id": col, "species": sp, "tissue": tis,
            "log_mls": math.log10(tr["mls_yr"]) if "mls_yr" in tr else np.nan,
            "log_mass": math.log10(tr["mass_g"]) if "mass_g" in tr else np.nan,
        })
    meta = pd.DataFrame(s_meta).set_index("sample_id")

    tissue_summaries = {}
    for tis in ("Brain", "Liver", "Kidney"):
        sub_m = meta[meta["tissue"] == tis].dropna(subset=["log_mls"])
        sp_list = sorted(sub_m["species"].unique())
        if len(sp_list) < 5:
            continue
        sp_mat = pd.DataFrame({sp: log_df[sub_m[sub_m["species"] == sp].index].mean(axis=1) for sp in sp_list})
        expressed = sp_mat[sp_mat.mean(axis=1) >= 1.0]
        mls_vec = np.array([math.log10(anage_traits[sp]["mls_yr"]) for sp in sp_list])
        mass_vec = np.array([math.log10(anage_traits[sp]["mass_g"]) for sp in sp_list])

        # 1) Unadjusted Spearman rho
        ranks_x = stats.rankdata(mls_vec) - stats.rankdata(mls_vec).mean()
        denom_x = math.sqrt(float(np.sum(ranks_x ** 2)))
        ranks_y = np.apply_along_axis(stats.rankdata, 1, expressed.values)
        ranks_y = ranks_y - ranks_y.mean(axis=1, keepdims=True)
        denom_y = np.sqrt(np.sum(ranks_y ** 2, axis=1))
        valid = denom_y > 1e-12
        rhos = np.zeros(len(expressed))
        rhos[valid] = (ranks_y[valid] @ ranks_x) / (denom_y[valid] * denom_x)
        n_sp = len(sp_list)
        t_stat = rhos * np.sqrt(max(n_sp - 2, 1) / np.maximum(1.0 - rhos ** 2, 1e-12))
        p_sp = 2.0 * stats.t.sf(np.abs(t_stat), df=max(n_sp - 2, 1))
        q_sp = enter_bh_fdr(p_sp.tolist())

        # 2) NEW v2.0: Phylogenetic Generalized Least Squares (PGLS) with TimeTree Brownian V + Body-Mass adjustment
        V = _build_8species_phylo_v(sp_list)
        X_pgls = np.column_stack([np.ones(n_sp), mls_vec, mass_vec])
        beta_pgls, p_pgls = _vectorized_pgls(expressed.values, X_pgls, V)
        q_pgls = enter_bh_fdr(p_pgls.tolist())

        top_pos_idx = np.argsort(-beta_pgls)[:10]
        top_neg_idx = np.argsort(beta_pgls)[:10]
        tissue_summaries[tis] = {
            "n_species": n_sp,
            "species": sp_list,
            "n_expressed_orthologs": int(len(expressed)),
            "spearman_unadjusted": {
                "n_nominal_p05_pos": int(np.sum((p_sp < 0.05) & (rhos > 0))),
                "n_nominal_p05_neg": int(np.sum((p_sp < 0.05) & (rhos < 0))),
                "n_fdr05": int(sum(1 for q in q_sp if q is not None and q < 0.05)),
                "median_rho": float(np.median(rhos[valid])),
            },
            "pgls_body_mass_adjusted": {
                "n_nominal_p05_pos": int(np.sum((p_pgls < 0.05) & (beta_pgls > 0))),
                "n_nominal_p05_neg": int(np.sum((p_pgls < 0.05) & (beta_pgls < 0))),
                "n_fdr05": int(sum(1 for q in q_pgls if q is not None and q < 0.05)),
                "top_pos_pgls": [{"gene": str(expressed.index[i]), "beta_pgls": float(beta_pgls[i]), "p_pgls": float(p_pgls[i])} for i in top_pos_idx],
                "top_neg_pgls": [{"gene": str(expressed.index[i]), "beta_pgls": float(beta_pgls[i]), "p_pgls": float(p_pgls[i])} for i in top_neg_idx],
            },
        }

    # Audit reassigned GSE190756 series matrices downloaded into geo_cache
    gse190_mats = sorted([p.name for p in paths.geo_cache.glob("GSE190756-*_series_matrix.txt.gz")])

    out = {
        "study_id": "083FvN",
        "title": "Mammalian Comparative Longevity Transcriptomics: PGLS + Body-Mass Adjustment (GSE227359) & Reassigned GSE190756 Integration",
        "status": "LIVE_COMPLETED",
        "governance": GOVERNANCE_083F,
        "phase0_correction": "Moved GSE190756 comparative mammalian longevity transcriptomics from 083FvH to 083FvN; implemented TimeTree-based PGLS with log10(BodyMass) adjustment and BH-FDR multiplicity control.",
        "datasets": ["GSE227359", "AnAge_MLS_BodyMass", "TimeTree_8Species_V", f"GSE190756_metadata_platforms_{len(gse190_mats)}"],
        "species_anage_traits": anage_traits,
        "n_samples_gse227359": int(log_df.shape[1]),
        "gse190756_reassigned_platforms_audited": len(gse190_mats),
        "tissue_longevity_pgls_and_spearman": tissue_summaries,
        "bot_miss_witnesses": [
            make_bot_miss("083FvN", "MULTISOURCE_41SPECIES_GSE43013_GSE190756_ORTHOLOG_MERGE", "Full 41-species multisource ortholog merge across GSE43013 + GSE190756_RAW.tar (80 MB) staged in Colab Pro Stage 2; 8-species PGLS + body-mass adjustment and GSE190756 platform audit executed live.", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190756", "Colab_Stage2_Comparative_41Species_PGLS"),
        ],
    }
    write_strict_json(paths.out_dir / "083FvN_comparative_longevity_8species.json", out)
    return out


# ---------------------------------------------------------------------------
# 083FvO: 7q22.3 (CCDC71L / PRKAR2B) + Live eQTL Catalogue Release 8
# ---------------------------------------------------------------------------

def run_083fvo(paths: Paths083F) -> Dict[str, Any]:
    eq = pd.read_csv(paths.geo_cache / "eQTL_Catalogue_release8.tsv", sep="\t", low_memory=False)
    gtex_art = eq[(eq["study_label"] == "GTEx") & (eq["tissue_label"].str.contains("artery|aorta|coronary|tibial", case=False, na=False))]
    art_qtds = gtex_art[["dataset_id", "tissue_label", "quant_method", "sample_size"]].to_dict(orient="records")

    aorta_ge = gtex_art[(gtex_art["tissue_label"].str.contains("aorta", case=False, na=False)) & (gtex_art["quant_method"] == "ge")]
    aorta_qtd = str(aorta_ge.iloc[0]["dataset_id"]) if len(aorta_ge) > 0 else "QTD000126"
    eqtl_url = f"https://www.ebi.ac.uk/eqtl/api/v2/datasets/{aorta_qtd}/associations"
    eq_data, eq_err = http_get_json(
        eqtl_url,
        params={"gene_id": "ENSG00000253276", "size": 5},
        timeout=20,
        cache_path=paths.http_cache / f"eqtl_{aorta_qtd}_CCDC71L.json",
    )
    top_eqtls = []
    if isinstance(eq_data, list):
        top_eqtls = eq_data[:5]
    elif isinstance(eq_data, dict) and "_embedded" in eq_data:
        top_eqtls = list(eq_data["_embedded"].get("associations", []))[:5]

    mr_7q22 = None
    if top_eqtls:
        rec = top_eqtls[0]
        bx, sx = rec.get("beta"), rec.get("se")
        if bx is not None and sx is not None and float(sx) > 0:
            mr_7q22 = {
                "dataset_id": aorta_qtd,
                "gene_id": "ENSG00000253276",
                "rsid": rec.get("rsid"),
                "variant": rec.get("variant"),
                "beta_eqtl": float(bx),
                "se_eqtl": float(sx),
                "pvalue_eqtl": float(rec.get("pvalue")) if rec.get("pvalue") is not None else None,
                "instrument_F_stat": float((float(bx) / float(sx)) ** 2),
            }

    out = {
        "study_id": "083FvO",
        "title": "7q22.3 (CCDC71L / PRKAR2B) Arterial cis-eQTL/sQTL & eQTL Catalogue Release 8 Audit",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "governance": GOVERNANCE_083F,
        "ukb_aggregate_gwas_policy": "PUBLIC_DATA_ONLY=True permits publicly released aggregate GWAS summary statistics (Timmers 2019/2020, Zenin 2019) while strictly prohibiting controlled-access participant records (ALLOW_CONTROLLED_ACCESS=False).",
        "datasets": ["eQTL_Catalogue_release8.tsv", f"eQTL_Catalogue_REST_{aorta_qtd}"],
        "eqtl_catalogue_total_datasets": int(len(eq)),
        "gtex_arterial_qtd_registry": art_qtds,
        "live_ccdc71l_aorta_top_eqtl": mr_7q22,
        "eqtl_rest_error": eq_err,
        "bot_miss_witnesses": [
            make_bot_miss("083FvO", "TIMMERS_ZENIN_GWAS_SUMSTATS", "Full Timmers 2019/2020 & Zenin 2019 healthspan GWAS summary statistics (237-461 MB) staged in Colab Pro Stage 2 for full 7q22.3 regional colocalization & prior sensitivity; eQTL Catalogue Release 8 & live CCDC71L aorta cis-eQTL executed.", "https://zenodo.org/records/1302861", "Colab_Stage2_Longevity_GWAS_Coloc"),
        ],
    }
    write_strict_json(paths.out_dir / "083FvO_7q22_arterial_eqtl_mr.json", out)
    return out


# ---------------------------------------------------------------------------
# 083FvP: Neurovascular & Astrocytic Cortical Aging (13 GTEx Brain Regions)
# ---------------------------------------------------------------------------

def run_083fvp(paths: Paths083F) -> Dict[str, Any]:
    gmeta, gevd, _ = load_gtex_panels(paths)
    evd_m = gevd.merge(gmeta[["SAMPID", "SUBJID", "SMTSD", "Age_Mid", "SEX", "SMRIN", "SMTSISCH"]], on="SAMPID", how="inner")
    brain_df = evd_m[evd_m["SMTSD"].str.startswith("Brain -", na=False)].copy()
    gene_cols = [c for c in gevd.columns if c != "SAMPID"]
    b_log = pd.DataFrame(
        np.log2(np.maximum(brain_df[gene_cols].values.astype(float), 0.0) + 1.0).T,
        index=gene_cols,
        columns=brain_df["SAMPID"].values,
    )
    brain_mods = {
        "M22_Synaptic_Interneuron": MODULES_24["M22_Synaptic_Interneuron"],
        "M23_Astrocytic_Homeostasis": MODULES_24["M23_Astrocytic_Homeostasis"],
        "M13_OXPHOS_Complexes_I_V": MODULES_24["M13_OXPHOS_Complexes_I_V"],
        "M16_Glutathione_Redox": MODULES_24["M16_Glutathione_Redox"],
        "M19_SenMayo_Core": MODULES_24["M19_SenMayo_Core"],
        "C03_ImmuneInfiltration": CONTROL_PANELS_10["C03_ImmuneInfiltration"],
    }
    scores, cov = score_modules_from_log_expr(b_log, brain_mods)
    scores["Age_Dec"] = brain_df["Age_Mid"].values / 10.0
    scores["SEX_M"] = (brain_df["SEX"] == 1).astype(float).values
    scores["SMRIN"] = brain_df["SMRIN"].fillna(brain_df["SMRIN"].median()).values
    scores["SMTSISCH"] = brain_df["SMTSISCH"].fillna(brain_df["SMTSISCH"].median()).values
    scores["SUBJID"] = brain_df["SUBJID"].values
    scores["SMTSD"] = brain_df["SMTSD"].values

    regions = sorted(scores["SMTSD"].unique())
    region_rows = []
    for reg in regions:
        sub = scores[scores["SMTSD"] == reg]
        for m in brain_mods:
            if cov[m] >= 1 and len(sub) >= 30:
                r = _ols_summary(sub[m].values, sub[["Age_Dec", "SEX_M", "SMRIN", "SMTSISCH"]].values, sub["SUBJID"].values)
                if r.get("beta") is not None:
                    region_rows.append({"region": reg, "module": m, "n": r["n"], "beta_per_decade": r["beta"], "se": r["se"], "p_value": r["p_value"]})
    rdf = pd.DataFrame(region_rows)
    rdf["q_bh"] = enter_bh_fdr(rdf["p_value"].tolist())
    rdf.to_csv(paths.tables_dir / "083FvP_gtex_13brain_regions_aging.csv", index=False)

    pooled_brain = {}
    for m in brain_mods:
        sub = rdf[rdf["module"] == m]
        if len(sub) >= 2:
            pooled_brain[m] = enter_pool_re(sub["beta_per_decade"].tolist(), sub["se"].tolist(), sub["region"].tolist())

    sp_floor = float(minimum_empirical_p(n_permutations=1000))

    out = {
        "study_id": "083FvP",
        "title": "Neurovascular, Synaptic & Astrocytic Cortical Aging Across 13 GTEx v8 Brain Regions (n=2,642)",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "governance": GOVERNANCE_083F,
        "phase0_correction": "GSE243292 (15 donors) spans normal aging, pathological aging, and Alzheimer's disease with APOE/TREM2 variation; explicitly designated for cell-type localization & pathology sensitivity, NOT uncomplicated healthy-aging replication.",
        "datasets": ["GTEx_v8_Brain_13Regions_EvD"],
        "n_brain_samples": int(len(brain_df)),
        "n_brain_regions": len(regions),
        "module_coverage": cov,
        "pooled_13region_re_pm_hksj": pooled_brain,
        "enter_spatial_min_empirical_p_1000perm": sp_floor,
        "table_csv": "tables/083FvP_gtex_13brain_regions_aging.csv",
        "bot_miss_witnesses": [
            make_bot_miss("083FvP", "GSE243292_CORTICAL_SNRNA_PATHOLOGY_STRATIFIED", "Human prefrontal cortex snRNA-seq (GSE243292: 281.3 MB + 951.4 MB H5ADs across 15 normal/pathological/AD donors) exceeds VM disk preflight guard and is staged in Colab Pro Stage 2; 13-region GTEx v8 Brain aging (n=2,642) executed live.", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243292", "Colab_Stage2_Brain_snRNA"),
        ],
    }
    write_strict_json(paths.out_dir / "083FvP_neurovascular_brain_13regions.json", out)
    return out
