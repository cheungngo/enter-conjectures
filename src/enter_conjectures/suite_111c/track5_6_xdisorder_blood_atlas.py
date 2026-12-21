"""Track 5 (111CvN, 111CvO) and Track 6 (111CvP + 30-claim result-dependent closure) for Suite 111C."""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

from .core_111c import (
    AXES_MR12,
    GOVERNANCE_111C,
    MODULES_48,
    RESULTS_DIR,
    bh_fdr,
    load_gse243841,
    load_gse87194,
    load_microarray_gene_expr,
    module_scores,
    ols_contrast,
    parse_geo_series_matrix,
    write_json,
)
from .track0_1_ageing_glutamate_ei import (
    _clean_gse21138_pheno,
    _clean_gse53987_pheno,
    _clean_gse87610_pheno,
    _clean_gse93577_pheno,
    _clean_gse93987_pheno,
    aggregate_by_donor_group,
)


# ==============================================================================
# Study 111CvN — Cross-Disorder Molecular Specificity and Resilience
# ==============================================================================

def run_111CvN() -> Dict[str, Any]:
    # 1. GSE87610 (Layer 3 & 5 pyramidal neurons in 19 matched tetrads: SCZ, BD, MDD, CON)
    p87610_raw, e87610 = load_microarray_gene_expr("GSE87610", "GPL13667")
    p87610 = _clean_gse87610_pheno(p87610_raw)
    p876_u, e876_u = aggregate_by_donor_group(
        e87610, p87610[p87610["diagnosis"].isin(["Control", "Schizophrenia", "Bipolar", "MDD"])],
        ["donor_id", "layer"]
    )
    ms_876, _ = module_scores(e876_u, MODULES_48)

    # 2. GSE53987 (PFC, HPC, STR across SCZ, BD, MDD, CON; repeated donors clustered!)
    p53987_raw, e53987 = load_microarray_gene_expr("GSE53987", "GPL570")
    p53987 = _clean_gse53987_pheno(p53987_raw)
    p53_all = p53987[p53987["diagnosis"].isin(["Control", "Schizophrenia", "Bipolar", "MDD"])]
    e53_all = e53987[p53_all.index]
    ms_53, _ = module_scores(e53_all, MODULES_48)

    def _run_xdisorder(ms_df: pd.DataFrame, ph_df: pd.DataFrame, cov_col: str) -> Dict[str, Any]:
        # Reference = Control; dummy codes for SCZ, BD, MDD + cov_col (layer or region)
        is_scz = (ph_df["diagnosis"] == "Schizophrenia").astype(float).to_numpy()
        is_bd = (ph_df["diagnosis"] == "Bipolar").astype(float).to_numpy()
        is_mdd = (ph_df["diagnosis"] == "MDD").astype(float).to_numpy()
        cov_dummies = pd.get_dummies(ph_df[cov_col], drop_first=True, dtype=float).to_numpy()
        X = np.column_stack([np.ones(len(ph_df)), is_scz, is_bd, is_mdd, cov_dummies])
        cl = ph_df["donor_id"].to_numpy()

        # Direct contrast subsets: SCZ vs BD and SCZ vs MDD (NEVER infer specificity from p<0.05 vs p>0.05!)
        m_sb = ph_df["diagnosis"].isin(["Schizophrenia", "Bipolar"]).to_numpy()
        X_sb = np.column_stack([np.ones(m_sb.sum()), (ph_df["diagnosis"].to_numpy()[m_sb] == "Schizophrenia").astype(float), cov_dummies[m_sb]])
        cl_sb = cl[m_sb]

        m_sm = ph_df["diagnosis"].isin(["Schizophrenia", "MDD"]).to_numpy()
        X_sm = np.column_stack([np.ones(m_sm.sum()), (ph_df["diagnosis"].to_numpy()[m_sm] == "Schizophrenia").astype(float), cov_dummies[m_sm]])
        cl_sm = cl[m_sm]

        mod_out = {}
        p_scz, p_bd, p_mdd, p_sb, p_sm = [], [], [], [], []
        for mid in MODULES_48:
            y = ms_df[mid].to_numpy(dtype=float)
            s_scz = ols_contrast(y, X, col_idx=1, cluster_ids=cl)
            s_bd = ols_contrast(y, X, col_idx=2, cluster_ids=cl)
            s_mdd = ols_contrast(y, X, col_idx=3, cluster_ids=cl)
            s_sb = ols_contrast(y[m_sb], X_sb, col_idx=1, cluster_ids=cl_sb)
            s_sm = ols_contrast(y[m_sm], X_sm, col_idx=1, cluster_ids=cl_sm)
            mod_out[mid] = {
                "SCZ_vs_CON": s_scz, "BD_vs_CON": s_bd, "MDD_vs_CON": s_mdd,
                "direct_SCZ_vs_BD": s_sb, "direct_SCZ_vs_MDD": s_sm,
            }
            p_scz.append(s_scz["p"]); p_bd.append(s_bd["p"]); p_mdd.append(s_mdd["p"])
            p_sb.append(s_sb["p"]); p_sm.append(s_sm["p"])

        q_scz, q_bd, q_mdd = bh_fdr(p_scz), bh_fdr(p_bd), bh_fdr(p_mdd)
        q_sb, q_sm = bh_fdr(p_sb), bh_fdr(p_sm)
        cats = {"SCZ_specific": 0, "Shared_SCZ_BD": 0, "Pan_psychiatric": 0, "Indeterminate_or_Null": 0}
        for i, mid in enumerate(MODULES_48):
            mod_out[mid]["SCZ_vs_CON"]["q"] = q_scz[i]
            mod_out[mid]["BD_vs_CON"]["q"] = q_bd[i]
            mod_out[mid]["MDD_vs_CON"]["q"] = q_mdd[i]
            mod_out[mid]["direct_SCZ_vs_BD"]["q"] = q_sb[i]
            mod_out[mid]["direct_SCZ_vs_MDD"]["q"] = q_sm[i]
            ps1, pb1, pm1 = p_scz[i], p_bd[i], p_mdd[i]
            psb, psm = p_sb[i], p_sm[i]
            bs1 = mod_out[mid]["SCZ_vs_CON"]["beta"]
            bb1 = mod_out[mid]["BD_vs_CON"]["beta"]
            bm1 = mod_out[mid]["MDD_vs_CON"]["beta"]
            if (ps1 is not None and ps1 < 0.05) and (psb is not None and psb < 0.05) and (psm is not None and psm < 0.05):
                cat = "SCZ_specific"
            elif (ps1 is not None and ps1 < 0.05) and (pb1 is not None and pb1 < 0.05) and (pm1 is not None and pm1 < 0.05) and (bs1 * bb1 > 0) and (bs1 * bm1 > 0):
                cat = "Pan_psychiatric"
            elif (ps1 is not None and ps1 < 0.05) and (pb1 is not None and pb1 < 0.05) and (bs1 * bb1 > 0):
                cat = "Shared_SCZ_BD"
            else:
                cat = "Indeterminate_or_Null"
            mod_out[mid]["specificity_category"] = cat
            cats[cat] += 1

        # Cross-disorder effect profile correlations across 48 modules
        b_s = np.array([mod_out[m]["SCZ_vs_CON"]["beta"] for m in MODULES_48], dtype=float)
        b_b = np.array([mod_out[m]["BD_vs_CON"]["beta"] for m in MODULES_48], dtype=float)
        b_m = np.array([mod_out[m]["MDD_vs_CON"]["beta"] for m in MODULES_48], dtype=float)
        ok = ~np.isnan(b_s) & ~np.isnan(b_b) & ~np.isnan(b_m)
        r_sb, pr_sb = stats.spearmanr(b_s[ok], b_b[ok])
        r_sm, pr_sm = stats.spearmanr(b_s[ok], b_m[ok])
        r_bm, pr_bm = stats.spearmanr(b_b[ok], b_m[ok])
        return {
            "n_units": int(len(ph_df)),
            "n_unique_donors": int(ph_df["donor_id"].nunique()),
            "counts_by_diag": ph_df["diagnosis"].value_counts().to_dict(),
            "category_counts": cats,
            "profile_correlations": {
                "SCZ_vs_BD": {"rho": float(r_sb), "p": float(pr_sb)},
                "SCZ_vs_MDD": {"rho": float(r_sm), "p": float(pr_sm)},
                "BD_vs_MDD": {"rho": float(r_bm), "p": float(pr_bm)},
            },
            "modules": mod_out,
        }

    res_876 = _run_xdisorder(ms_876, p876_u, "layer")
    res_53 = _run_xdisorder(ms_53, p53_all, "region")

    res = {
        "study_id": "111CvN",
        "title": "Cross-Disorder Molecular Specificity and Resilience",
        "GSE87610_Pyramidal_L3L5_Tetrads": res_876,
        "GSE53987_Bulk_PFC_HPC_STR": res_53,
    }
    write_json(RESULTS_DIR / "111CvN_cross_disorder_specificity.json", res)
    return res


# ==============================================================================
# Study 111CvO — Drug-Naive Blood Transport, Immune Composition & M21 Paradox
# ==============================================================================

def run_111CvO() -> Dict[str, Any]:
    p_bl, e_bl = load_gse243841()
    y_scz = (p_bl["diagnosis"] == "Schizophrenia").astype(int).to_numpy()

    # Extended 14 peripheral transport modules (O01-O14) with prespecified polarity (+1 higher in SCZ, -1 lower in SCZ)
    o_panel = [
        ("O01", "M07", "OXPHOS complexes I-V", -1),
        ("O02", "M08", "ATP synthesis", -1),
        ("O03", "M09", "NAD maintenance", -1),
        ("O04", "M10", "Mitochondrial RNA maintenance", -1),
        ("O05", "M11", "ER calcium uptake", -1),
        ("O06", "M15", "Mitochondrial calcium handling", -1),
        ("O07", "M21", "Proteostasis and chaperonin coordination (M21 paradox)", -1),
        ("O08", "M22", "Polyamine and hypusination", -1),
        ("O09", "M23", "DNA repair and genome maintenance", -1),
        ("O10", "M40", "Glutathione and redox protection", -1),
        ("O11", "M43", "CCT/TRiC core complex", -1),
        ("O12", "M44", "Proteasome coordination", -1),
        ("O13", "M45", "ER unfolded-protein response", +1),
        ("O14", "M46", "Complement-associated signaling", +1),
    ]
    leuk_mods = {
        "Neutrophil": {"name": "Neutrophil markers", "genes": ["CSF3R", "FCGR3B", "S100A8", "S100A9", "CXCR2"]},
        "Lymphocyte": {"name": "Lymphocyte markers", "genes": ["CD3D", "CD3E", "CD3G", "CD19", "MS4A1", "CD79A"]},
        "Monocyte": {"name": "Monocyte markers", "genes": ["CD14", "LYZ", "VCAN", "FCGR3A", "S100A12"]},
        "NK_Cell": {"name": "NK cell markers", "genes": ["NKG7", "GNLY", "KLRD1", "KLRB1", "PRF1"]},
    }
    all_needed = {mid: MODULES_48[mid] for _, mid, _, _ in o_panel}
    all_needed.update(leuk_mods)
    ms, cov = module_scores(e_bl, all_needed, min_cov=0.40)

    L = np.column_stack([ms[k].to_numpy(dtype=float) for k in ["Neutrophil", "Lymphocyte", "Monocyte", "NK_Cell"]])
    X_raw = np.column_stack([np.ones(len(y_scz)), y_scz.astype(float)])
    X_adj = np.column_stack([np.ones(len(y_scz)), y_scz.astype(float), L])

    rng = np.random.default_rng(GOVERNANCE_111C["seed"])
    panel_results = {}
    ps_raw, ps_adj = [], []
    for oid, mid, desc, exp_pol in o_panel:
        s = ms[mid].to_numpy(dtype=float)
        st_raw = ols_contrast(s, X_raw, col_idx=1)
        st_adj = ols_contrast(s, X_adj, col_idx=1)
        # Raw AUROC using prespecified polarity (NO post-hoc polarity flipping!)
        ok = ~np.isnan(s)
        auc_raw_direct = float(roc_auc_score(y_scz[ok], s[ok]))
        auc_prespec = float(roc_auc_score(y_scz[ok], exp_pol * s[ok]))
        # Stratified bootstrap 95% CI (1,000 draws)
        idx1 = np.where((y_scz == 1) & ok)[0]
        idx0 = np.where((y_scz == 0) & ok)[0]
        boots = []
        for _ in range(GOVERNANCE_111C["n_boot_ci"]):
            b1 = rng.choice(idx1, size=len(idx1), replace=True)
            b0 = rng.choice(idx0, size=len(idx0), replace=True)
            bi = np.concatenate([b1, b0])
            boots.append(roc_auc_score(y_scz[bi], exp_pol * s[bi]))
        ci_lo, ci_hi = float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))
        # Leukocyte-adjusted residual AUROC
        X_l = np.column_stack([np.ones(len(y_scz)), L])
        ok_l = ok & ~np.isnan(X_l).any(axis=1)
        bl = np.linalg.pinv(X_l[ok_l].T @ X_l[ok_l]) @ (X_l[ok_l].T @ s[ok_l])
        s_res = s[ok_l] - X_l[ok_l] @ bl
        auc_adj_prespec = float(roc_auc_score(y_scz[ok_l], exp_pol * s_res))

        panel_results[oid] = {
            "module_id": mid,
            "focus": desc,
            "prespecified_polarity": exp_pol,
            "coverage": cov[mid]["coverage"],
            "raw_ols": st_raw,
            "leukocyte_adjusted_ols": st_adj,
            "auroc_unflipped_higher_in_scz": auc_raw_direct,
            "auroc_prespecified_polarity": auc_prespec,
            "auroc_prespec_ci95": [ci_lo, ci_hi],
            "auroc_leukocyte_adjusted_prespec": auc_adj_prespec,
            "attenuation_ratio": float(abs(st_adj["beta"]) / max(abs(st_raw["beta"]), 1e-9)) if (st_raw["beta"] is not None and st_adj["beta"] is not None) else None,
        }
        ps_raw.append(st_raw["p"])
        ps_adj.append(st_adj["p"])

    for (oid, _, _, _), qr, qa in zip(o_panel, bh_fdr(ps_raw), bh_fdr(ps_adj)):
        panel_results[oid]["raw_ols"]["q"] = qr
        panel_results[oid]["leukocyte_adjusted_ols"]["q"] = qa

    # Forensic dissection of M21 paradox: correlations with leukocyte lineages
    m21_s = ms["M21"].to_numpy(dtype=float)
    m21_leuk_corrs = {}
    for lk in ["Neutrophil", "Lymphocyte", "Monocyte", "NK_Cell"]:
        lv = ms[lk].to_numpy(dtype=float)
        ok = ~np.isnan(m21_s) & ~np.isnan(lv)
        r, p = stats.pearsonr(m21_s[ok], lv[ok])
        m21_leuk_corrs[lk] = {"r": float(r), "p": float(p)}
    # Leukocyte lineage differences in SCZ vs CON
    leuk_diag = {lk: ols_contrast(ms[lk].to_numpy(dtype=float), X_raw, col_idx=1) for lk in ["Neutrophil", "Lymphocyte", "Monocyte", "NK_Cell"]}

    # GSE152027 donor-level audit (111C-AUDIT-04)
    p152027, _ = parse_geo_series_matrix("GSE152027")

    res = {
        "study_id": "111CvO",
        "title": "Drug-Naive Blood Transport, Immune Composition and M21 Paradox",
        "gse243841_cohort": {
            "n_total": int(len(p_bl)),
            "n_scz": int(np.sum(y_scz == 1)),
            "n_ctrl": int(np.sum(y_scz == 0)),
        },
        "leukocyte_composition_scz_vs_ctrl": leuk_diag,
        "m21_paradox_dissection": {
            "m21_raw_auroc_higher_in_scz": panel_results["O07"]["auroc_unflipped_higher_in_scz"],
            "m21_raw_beta": panel_results["O07"]["raw_ols"]["beta"],
            "m21_leukocyte_adjusted_beta": panel_results["O07"]["leukocyte_adjusted_ols"]["beta"],
            "m21_leukocyte_adjusted_p": panel_results["O07"]["leukocyte_adjusted_ols"]["p"],
            "m21_vs_leukocyte_correlations": m21_leuk_corrs,
        },
        "extended_panel_O01_O14": panel_results,
        "gse152027_audit": {
            "unique_donor_records": int(len(p152027)),
            "status": "bot_MISS[GSE152027_2.6GB_BLOOD_DNAM_STAGE2_COLAB_PRO]",
        },
    }
    write_json(RESULTS_DIR / "111CvO_blood_transport_m21.json", res)
    return res


# ==============================================================================
# Study 111CvP — Integrated Molecular Resilience Atlas, Prediction & 30-Claim Closure
# ==============================================================================

def _axis_scores(expr: pd.DataFrame) -> pd.DataFrame:
    ms, _ = module_scores(expr, MODULES_48)
    ax = {}
    for ax_id, (_, mids) in AXES_MR12.items():
        cols = [m for m in mids if m in ms.columns and ms[m].notna().sum() > 0]
        ax[ax_id] = ms[cols].mean(axis=1) if cols else np.nan
    return pd.DataFrame(ax, index=expr.columns)


def _effective_rank_with_perm(mat: np.ndarray, n_perm: int = 1000, seed: int = 2026111) -> Dict[str, Any]:
    """Effective rank exp(-sum p_i log p_i) on complete-case correlation matrix + permutation null."""
    ok = ~np.isnan(mat).any(axis=1)
    M = mat[ok]
    if M.shape[0] < 10:
        return {"r_eff": None, "status": "INSUFFICIENT_COMPLETE_CASES"}

    def _reff(A):
        R = np.corrcoef(A, rowvar=False)
        R = np.nan_to_num(R, nan=0.0)
        eig = np.linalg.eigvalsh(R)
        eig = np.clip(eig, 1e-12, None)
        p = eig / np.sum(eig)
        return float(math.exp(-float(np.sum(p * np.log(p)))))

    obs = _reff(M)
    rng = np.random.default_rng(seed)
    nulls = np.empty(n_perm, dtype=float)
    for b in range(n_perm):
        P = np.column_stack([rng.permutation(M[:, j]) for j in range(M.shape[1])])
        nulls[b] = _reff(P)
    # Lower r_eff than null => stronger low-dimensional shared coordination!
    p_low = float((np.sum(nulls <= obs) + 1) / (n_perm + 1))
    return {
        "n_complete": int(M.shape[0]),
        "n_axes": int(M.shape[1]),
        "r_eff_observed": obs,
        "r_eff_null_mean": float(np.mean(nulls)),
        "r_eff_null_sd": float(np.std(nulls, ddof=1)),
        "p_lower_than_null": p_low,
        "n_perm": int(n_perm),
    }


def _nested_cv_and_external(
    X_tr: np.ndarray, y_tr: np.ndarray,
    X_te: np.ndarray, y_te: np.ndarray,
    seed: int = 2026111,
) -> Dict[str, Any]:
    """5-fold stratified CV + strict external transport comparing Ridge, ElasticNet, Restricted-4."""
    ok_tr = ~np.isnan(X_tr).any(axis=1)
    ok_te = ~np.isnan(X_te).any(axis=1)
    Xtr, ytr = X_tr[ok_tr], y_tr[ok_tr]
    Xte, yte = X_te[ok_te], y_te[ok_te]
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
    models = {
        "Ridge_MR12": (list(range(12)), LogisticRegression(penalty="l2", C=0.5, max_iter=1000)),
        "ElasticNet_MR12": (list(range(12)), LogisticRegression(penalty="elasticnet", solver="saga", l1_ratio=0.5, C=0.5, max_iter=2000, random_state=seed)),
        "Restricted_4Axes": ([0, 2, 5, 8], LogisticRegression(penalty="l2", C=0.5, max_iter=1000)),
    }
    out = {"intercept_baseline_auroc": 0.50, "n_train": int(len(ytr)), "n_test": int(len(yte))}
    rng = np.random.default_rng(seed)
    for name, (cols, clf) in models.items():
        # Internal 5-fold CV
        oof = np.zeros(len(ytr), dtype=float)
        for tr_i, va_i in skf.split(Xtr, ytr):
            sc = StandardScaler().fit(Xtr[tr_i][:, cols])
            m = LogisticRegression(**clf.get_params())
            m.fit(sc.transform(Xtr[tr_i][:, cols]), ytr[tr_i])
            oof[va_i] = m.predict_proba(sc.transform(Xtr[va_i][:, cols]))[:, 1]
        cv_auc = float(roc_auc_score(ytr, oof))
        # Fit full train -> external test
        sc_full = StandardScaler().fit(Xtr[:, cols])
        m_full = LogisticRegression(**clf.get_params())
        m_full.fit(sc_full.transform(Xtr[:, cols]), ytr)
        p_ext = m_full.predict_proba(sc_full.transform(Xte[:, cols]))[:, 1]
        ext_auc = float(roc_auc_score(yte, p_ext))
        # Bootstrap 95% CI on external AUROC
        i1 = np.where(yte == 1)[0]
        i0 = np.where(yte == 0)[0]
        boots = []
        for _ in range(500):
            bi = np.concatenate([rng.choice(i1, len(i1), True), rng.choice(i0, len(i0), True)])
            boots.append(roc_auc_score(yte[bi], p_ext[bi]))
        out[name] = {
            "internal_cv_auroc": cv_auc,
            "external_auroc": ext_auc,
            "external_ci95": [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))],
        }
    return out


def _adjudicate_30_claims(all_res: Dict[str, Any]) -> List[Dict[str, Any]]:
    """100% RESULT-DEPENDENT, MACHINE-AUDITABLE 30-CLAIM ADJUDICATION (111C-AUDIT-18)."""
    A = all_res["111CvA"]
    B = all_res["111CvB"]
    C = all_res["111CvC"]
    D = all_res["111CvD"]
    E = all_res["111CvE"]
    F = all_res["111CvF"]
    G = all_res["111CvG"]
    H = all_res["111CvH"]
    I = all_res["111CvI"]
    J = all_res["111CvJ"]
    K = all_res["111CvK"]
    L = all_res["111CvL"]
    M = all_res["111CvM"]
    N = all_res["111CvN"]
    O = all_res["111CvO"]
    P = all_res["111CvP"]

    claims = []

    def add(cid, hyp, study, outcome, metric_str, rule):
        assert outcome in GOVERNANCE_111C["allowed_claim_outcomes"], f"Invalid outcome {outcome}"
        claims.append({
            "claim_id": cid, "hypothesis": hyp, "primary_study": study,
            "outcome": outcome, "empirical_evidence": metric_str, "decision_rule": rule,
        })

    # H01: SCZ transcriptional effects resemble healthy cortical ageing
    c_bulk = [A["convergence_spearman"][k] for k in ("GSE53890_vs_GSE21138_BA46_bulk", "GSE53890_vs_GSE53987_PFC_bulk", "GSE53890_vs_GSE87194_DLPFC_bulk")]
    n_pos_sig = sum(1 for x in c_bulk if x["rho"] > 0 and x["p"] < 0.05)
    n_neg_sig = sum(1 for x in c_bulk if x["rho"] < 0 and x["p"] < 0.05)
    h01_out = "SUPPORTED_REPLICATED" if n_pos_sig >= 2 else ("SUPPORTED_SINGLE_COHORT" if n_pos_sig == 1 else ("DIRECTIONALLY_DISCORDANT" if n_neg_sig >= 1 else "NOT_SUPPORTED"))
    add("111C-H01", "SCZ transcriptional effects resemble healthy cortical ageing", "111CvA", h01_out,
        f"bulk rhos={[round(x['rho'],3) for x in c_bulk]}, ps={[round(x['p'],4) for x in c_bulk]}",
        ">=2 bulk cohorts rho>0 & p<0.05 -> SUPPORTED_REPLICATED")

    # H02: Ageing convergence differs between neurons and glia/bulk
    rho_pv = A["convergence_spearman"]["GSE53890_vs_GSE93577_L3_PV_neurons"]["rho"]
    rho_pyr = A["convergence_spearman"]["GSE53890_vs_GSE93987_L3L5_Pyramidal_neurons"]["rho"]
    rho_bulk_m = float(np.mean([x["rho"] for x in c_bulk]))
    h02_out = "SUPPORTED_CONTEXT_DEPENDENT" if abs(rho_bulk_m - float(np.mean([rho_pv, rho_pyr]))) >= 0.25 else "NOT_SUPPORTED"
    add("111C-H02", "Ageing convergence differs between neurons and glia/bulk", "111CvA", h02_out,
        f"mean bulk rho={rho_bulk_m:.3f}, PV rho={rho_pv:.3f}, Pyr rho={rho_pyr:.3f}",
        "|mean_bulk_rho - mean_neuron_rho| >= 0.25 -> SUPPORTED_CONTEXT_DEPENDENT (single-cell Stage-2 pending)")

    # H03: SCZ-associated molecular changes interact with chronological age
    ix_53 = A["age_x_diagnosis_interaction"].get("GSE53987_PFC", {})
    ix_21 = A["age_x_diagnosis_interaction"].get("GSE21138_BA46", {})
    nfdr = (ix_53.get("n_fdr05") or 0) + (ix_21.get("n_fdr05") or 0)
    nnom = (ix_53.get("n_nom05") or 0) + (ix_21.get("n_nom05") or 0)
    h03_out = "SUPPORTED_REPLICATED" if (ix_53.get("n_fdr05", 0) >= 1 and ix_21.get("n_fdr05", 0) >= 1) else ("SUPPORTED_SINGLE_COHORT" if nfdr >= 1 else ("NOMINAL_ONLY" if nnom >= 3 else "NOT_SUPPORTED"))
    add("111C-H03", "SCZ-associated molecular changes interact with chronological age", "111CvA", h03_out,
        f"GSE53987 FDR<0.05={ix_53.get('n_fdr05')}, nom={ix_53.get('n_nom05')}; GSE21138 FDR<0.05={ix_21.get('n_fdr05')}, nom={ix_21.get('n_nom05')}",
        "FDR<0.05 in >=2 cohorts -> SUPPORTED_REPLICATED; >=1 -> SINGLE_COHORT; nom>=3 -> NOMINAL_ONLY")

    # H04: Astrocytic glutamate-clearance transcription (M25) is altered
    m25_bulk = [B["module_effects"][k]["M25"]["raw"] for k in ("GSE53987_PFC", "GSE21138_BA46", "GSE87194_DLPFC")]
    n_m25_sig = sum(1 for x in m25_bulk if x["p"] is not None and x["p"] < 0.05)
    same_dir = len({1 if x["beta"] > 0 else -1 for x in m25_bulk if x["p"] is not None and x["p"] < 0.05}) == 1 if n_m25_sig >= 2 else False
    h04_out = "SUPPORTED_REPLICATED" if (n_m25_sig >= 2 and same_dir) else ("DIRECTIONALLY_DISCORDANT" if n_m25_sig >= 2 else ("SUPPORTED_SINGLE_COHORT" if n_m25_sig == 1 else "NOT_SUPPORTED"))
    add("111C-H04", "Astrocytic glutamate-clearance transcription (M25) is altered", "111CvB", h04_out,
        f"M25 betas={[round(x['beta'],3) for x in m25_bulk]}, ps={[round(x['p'],4) for x in m25_bulk]}",
        ">=2 bulk cohorts same direction p<0.05 -> SUPPORTED_REPLICATED")

    # H05: Astrocyte-neuron glutamine-associated coordination is disrupted
    c_m25_26 = [B["astrocyte_neuron_coupling_perm"][k]["M25_vs_M26_clearance_to_gln_transport"] for k in ("GSE53987_PFC", "GSE21138_BA46", "GSE87194_DLPFC")]
    n_c_sig = sum(1 for x in c_m25_26 if x["p_perm"] is not None and x["p_perm"] < 0.05)
    h05_out = "SUPPORTED_REPLICATED" if n_c_sig >= 2 else ("SUPPORTED_SINGLE_COHORT" if n_c_sig == 1 else "NOT_SUPPORTED")
    add("111C-H05", "Astrocyte-neuron glutamine-associated coordination is disrupted", "111CvB", h05_out,
        f"delta_r={[round(x['delta_r'],3) for x in c_m25_26]}, p_perm={[round(x['p_perm'],4) for x in c_m25_26]}",
        "Direct donor-label permutation p<0.05 in >=2 cohorts -> SUPPORTED_REPLICATED")

    # H06: PV neurons show distinct energy-maintenance vulnerability
    pv_m07 = C["pv_neuron_effects"]["M07"]
    pv_m08 = C["pv_neuron_effects"]["M08"]
    h06_out = "SUPPORTED_SINGLE_COHORT" if ((pv_m07["q"] is not None and pv_m07["q"] < 0.05) or (pv_m08["q"] is not None and pv_m08["q"] < 0.05)) else ("NOMINAL_ONLY" if ((pv_m07["p"] or 1) < 0.05 or (pv_m08["p"] or 1) < 0.05) else "NOT_SUPPORTED")
    add("111C-H06", "PV neurons show distinct energy-maintenance vulnerability", "111CvC", h06_out,
        f"PV M07 beta={pv_m07['beta']:.3f} (p={pv_m07['p']:.4g}, q={pv_m07['q']:.4g}); M08 beta={pv_m08['beta']:.3f} (p={pv_m08['p']:.4g})",
        "PV M07/M08 q<0.05 in GSE93577 -> SUPPORTED_SINGLE_COHORT")

    # H07: Chloride-transporter expression balance differs in SCZ
    cb_tests = [C["chloride_balance"][k].get("KCC2_minus_NKCC1_z", {}) for k in C["chloride_balance"] if "KCC2_minus_NKCC1_z" in C["chloride_balance"][k]]
    n_cb = sum(1 for x in cb_tests if x.get("p") is not None and x["p"] < 0.05)
    h07_out = "SUPPORTED_REPLICATED" if n_cb >= 2 else ("SUPPORTED_SINGLE_COHORT" if n_cb == 1 else "NOT_SUPPORTED")
    add("111C-H07", "Chloride-transporter expression balance differs in SCZ", "111CvC", h07_out,
        f"KCC2-NKCC1 betas={[round(x['beta'],3) for x in cb_tests]}, ps={[round(x['p'],4) for x in cb_tests]}",
        "KCC2-NKCC1 z-balance p<0.05 in >=2 neuronal cohorts -> SUPPORTED_REPLICATED")

    # H08: LTP-associated transcription differs by cortical layer
    l_93 = C["pyramidal_GSE93987_layer_effects"]["M30"]["diag_x_layer"]
    l_87 = C["pyramidal_GSE87610_layer_effects"]["M30"]["diag_x_layer"]
    n_l = sum(1 for x in (l_93, l_87) if x.get("p") is not None and x["p"] < 0.05)
    h08_out = "SUPPORTED_REPLICATED" if n_l >= 2 else ("SUPPORTED_SINGLE_COHORT" if n_l == 1 else "NOT_SUPPORTED")
    add("111C-H08", "LTP-associated transcription differs by cortical layer", "111CvC", h08_out,
        f"M30 Diag x Layer: GSE93987 p={l_93['p']:.4g}, GSE87610 p={l_87['p']:.4g}",
        "Diag x Layer interaction p<0.05 in both GSE93987 & GSE87610 -> SUPPORTED_REPLICATED")

    # H09: GPER1 predominance is developmentally and cell-type restricted (111C-AUDIT-01 resolved!)
    gp = D["brainspan_er_developmental"].get("GPER1", {})
    e1 = D["brainspan_er_developmental"].get("ESR1", {})
    e2 = D["brainspan_er_developmental"].get("ESR2", {})
    gtex_gp = D["gtex_v10_brain_er"].get("GPER1", {}).get("mean_brain_tpm", 0)
    gtex_e1 = D["gtex_v10_brain_er"].get("ESR1", {}).get("mean_brain_tpm", 0)
    h09_out = "SUPPORTED_REPLICATED" if (gp.get("resolved") and gp.get("p", 1) < 0.05 and gtex_gp > gtex_e1) else ("SUPPORTED_CONTEXT_DEPENDENT" if gp.get("resolved") else "MEASUREMENT_UNAVAILABLE")
    add("111C-H09", "GPER1 predominance is developmentally and cell-type restricted", "111CvD", h09_out,
        f"BrainSpan ENSG00000164850 resolved: pre={gp.get('mean_log2rpkm_prenatal',0):.3f} vs post={gp.get('mean_log2rpkm_postnatal',0):.3f} (p={gp.get('p',1):.3g}); GTEx mean TPM GPER1={gtex_gp:.2f} vs ESR1={gtex_e1:.2f}",
        "BrainSpan GPER1 resolved via Ensembl ID + developmental shift p<0.05 + GTEx adult brain predominance -> SUPPORTED_REPLICATED")

    # H10: Estradiol response differs across eligible organoid cell types (strict TOST per 111C-AUDIT-02)
    tost_d = D.get("gse355836_e2_tost_mde", {})
    n_eq = sum(1 for v in tost_d.values() if v.get("tost_mde", {}).get("equivalent"))
    n_e2_sig = sum(1 for v in tost_d.values() if v.get("ols", {}).get("q") is not None and v["ols"]["q"] < 0.05)
    h10_out = "SUPPORTED_SINGLE_COHORT" if n_e2_sig >= 1 else ("SUPPORTED_EQUIVALENCE" if (tost_d and n_eq == len(tost_d)) else ("UNDERPOWERED" if tost_d else "NOT_ESTIMABLE"))
    add("111C-H10", "Estradiol response differs across eligible organoid cell types", "111CvD", h10_out,
        f"GSE355836 valid n={D['gse355836_e2_n_valid']}, FDR<0.05 modules={n_e2_sig}, TOST-equivalent modules={n_eq}/{len(tost_d)}",
        "Strict 111C-AUDIT-02: never claim equivalence unless all 90% CIs inside [-0.5, +0.5]")

    # H11: ER calcium and synaptic transcriptional coordination is altered
    ca_tests = [v["M11_ER_uptake_vs_M15_Mito_Ca"] for v in D["er_ca_mito_synaptic_coupling"].values()] + [v["M12_ER_release_vs_M30_LTP"] for v in D["er_ca_mito_synaptic_coupling"].values()]
    n_ca = sum(1 for x in ca_tests if x.get("p_perm") is not None and x["p_perm"] < 0.05)
    h11_out = "SUPPORTED_REPLICATED" if n_ca >= 2 else ("SUPPORTED_SINGLE_COHORT" if n_ca == 1 else "NOT_SUPPORTED")
    add("111C-H11", "ER calcium and synaptic transcriptional coordination is altered", "111CvD", h11_out,
        f"n_sig_perm={n_ca}/{len(ca_tests)}, min_p_perm={min(x['p_perm'] for x in ca_tests):.4f}",
        "Direct donor-label permutation p<0.05 across >=2 cohort-pairs -> SUPPORTED_REPLICATED")

    # H12: MitoRNA maintenance differs independently of OXPHOS
    m10_cls = [v["classification"] for v in E["mitorna_models"].values()]
    n_res = sum(1 for c in m10_cls if c in ("Residual_independent", "Sign_reversal"))
    h12_out = "SUPPORTED_REPLICATED" if n_res >= 2 else ("SUPPORTED_SINGLE_COHORT" if n_res == 1 else "NOT_SUPPORTED")
    add("111C-H12", "MitoRNA maintenance differs independently of OXPHOS", "111CvE", h12_out,
        f"cohort classifications={ {k: v['classification'] for k, v in E['mitorna_models'].items()} }",
        "OXPHOS-adjusted M10 p<0.05 in >=2 cohorts -> SUPPORTED_REPLICATED")

    # H13: Respiratory-chain coordination differs between diagnostic groups
    rc_ps = [v["p_perm"] for v in E["respiratory_chain_coordination"].values() if v.get("p_perm") is not None]
    n_rc = sum(1 for p in rc_ps if p < 0.05)
    h13_out = "SUPPORTED_REPLICATED" if n_rc >= 2 else ("SUPPORTED_SINGLE_COHORT" if n_rc == 1 else "NOT_SUPPORTED")
    add("111C-H13", "Respiratory-chain coordination differs between diagnostic groups", "111CvE", h13_out,
        f"M07 LW p_perm={ {k: round(v['p_perm'],4) for k, v in E['respiratory_chain_coordination'].items()} }",
        "2,000-perm LW coordination p<0.05 in >=2 cohorts -> SUPPORTED_REPLICATED")

    # H14: NAD-associated transcription exhibits a compensatory imbalance
    nad_br = [F["cohort_nad_redox"][k]["B_NAD_raw"] for k in ("GSE53987_PFC", "GSE21138_BA46", "GSE87194_DLPFC", "GSE93577_L3_PV")]
    n_nad = sum(1 for x in nad_br if x["p"] is not None and x["p"] < 0.05)
    h14_out = "SUPPORTED_REPLICATED" if n_nad >= 2 else ("SUPPORTED_SINGLE_COHORT" if n_nad == 1 else "NOT_SUPPORTED")
    add("111C-H14", "NAD-associated transcription exhibits a compensatory imbalance", "111CvF", h14_out,
        f"B_NAD betas={[round(x['beta'],3) for x in nad_br]}, ps={[round(x['p'],4) for x in nad_br]}",
        "B_NAD = Z_Synth - Z_Cons p<0.05 in >=2 brain cohorts -> SUPPORTED_REPLICATED")

    # H15: NAD-associated changes correlate with redox maintenance
    r_red = [F["cohort_nad_redox"][k]["corr_BNAD_vs_M40_redox"] for k in ("GSE53987_PFC", "GSE21138_BA46", "GSE87194_DLPFC", "GSE93577_L3_PV")]
    n_rr = sum(1 for x in r_red if x["p"] < 0.05)
    h15_out = "SUPPORTED_REPLICATED" if n_rr >= 2 else ("SUPPORTED_SINGLE_COHORT" if n_rr == 1 else "NOT_SUPPORTED")
    add("111C-H15", "NAD-associated changes correlate with redox maintenance", "111CvF", h15_out,
        f"r(B_NAD, M40)={[round(x['r'],3) for x in r_red]}, ps={[round(x['p'],4) for x in r_red]}",
        "r(B_NAD, M40) p<0.05 in >=2 brain cohorts -> SUPPORTED_REPLICATED")

    # H16: Polyamine-associated transcription differs in SCZ neurons
    pv_poly = G["cohort_results"]["GSE93577_L3_PV"]["module_effects"]
    pyr_poly = G["cohort_results"]["GSE93987_Pyramidal"]["module_effects"]
    n_ps = sum(1 for d in (pv_poly, pyr_poly) if any((v["q"] or 1) < 0.05 for k, v in d.items() if k in ("Poly_Synth", "Poly_Catab", "Hypusination")))
    n_pn = sum(1 for d in (pv_poly, pyr_poly) if any((v["p"] or 1) < 0.05 for k, v in d.items() if k in ("Poly_Synth", "Poly_Catab", "Hypusination")))
    h16_out = "SUPPORTED_REPLICATED" if n_ps >= 2 else ("SUPPORTED_SINGLE_COHORT" if n_ps == 1 else ("NOMINAL_ONLY" if n_pn >= 1 else "NOT_SUPPORTED"))
    add("111C-H16", "Polyamine-associated transcription differs in SCZ neurons", "111CvG", h16_out,
        f"PV synth/catab/hypus ps={[round(pv_poly[k]['p'],4) for k in ('Poly_Synth','Poly_Catab','Hypusination')]}; Pyr ps={[round(pyr_poly[k]['p'],4) for k in ('Poly_Synth','Poly_Catab','Hypusination')]}",
        "FDR<0.05 in PV & Pyramidal -> SUPPORTED_REPLICATED")

    # H17: Hypusination-associated transcription tracks synaptic translation
    r_ht = [G["cohort_results"][k]["hypusination_vs_translation_corr"] for k in G["cohort_results"]]
    n_ht = sum(1 for x in r_ht if x["r"] > 0 and x["p"] < 0.05)
    h17_out = "SUPPORTED_REPLICATED" if n_ht >= 2 else ("SUPPORTED_SINGLE_COHORT" if n_ht == 1 else "NOT_SUPPORTED")
    add("111C-H17", "Hypusination-associated transcription tracks synaptic translation", "111CvG", h17_out,
        f"r(Hypus, SynTransl)={[round(x['r'],3) for x in r_ht]}, ps={[round(x['p'],4) for x in r_ht]}",
        "Positive correlation p<0.05 in >=2 cohorts -> SUPPORTED_REPLICATED")

    # H18: CCT/TRiC coordination is reduced in SCZ
    cct_c = H["cohort_cct_proteostasis"]
    n_red = sum(1 for v in cct_c.values() if (v["cct_coordination"]["delta_c"] or 0) < 0 and (v["cct_coordination"]["p_perm"] or 1) < 0.05)
    n_inc = sum(1 for v in cct_c.values() if (v["cct_coordination"]["delta_c"] or 0) > 0 and (v["cct_coordination"]["p_perm"] or 1) < 0.05)
    h18_out = "SUPPORTED_REPLICATED" if n_red >= 2 else ("SUPPORTED_SINGLE_COHORT" if n_red == 1 else ("DIRECTIONALLY_DISCORDANT" if n_inc >= 1 else "NOT_SUPPORTED"))
    add("111C-H18", "CCT/TRiC coordination is reduced in SCZ", "111CvH", h18_out,
        f"delta_C={ {k: round(v['cct_coordination']['delta_c'],3) for k, v in cct_c.items()} }, p_perm={ {k: round(v['cct_coordination']['p_perm'],4) for k, v in cct_c.items()} }",
        "2,000-perm LW delta_C<0 & p<0.05 in >=2 cohorts -> SUPPORTED_REPLICATED")

    # H19: Proteostasis coordination changes without a comparable mean shift
    n_c_no_m = sum(1 for v in cct_c.values() if (v["cct_coordination"]["p_perm"] or 1) < 0.05 and (v["mean_effects"]["M43"]["p"] or 1) >= 0.05)
    h19_out = "SUPPORTED_REPLICATED" if n_c_no_m >= 2 else ("SUPPORTED_SINGLE_COHORT" if n_c_no_m == 1 else "NOT_SUPPORTED")
    add("111C-H19", "Proteostasis coordination changes without a comparable mean shift", "111CvH", h19_out,
        f"cohorts with coord p<0.05 & M43 mean p>=0.05: {n_c_no_m}/{len(cct_c)}",
        "Coordination p<0.05 while mean shift p>=0.05 in >=2 cohorts -> SUPPORTED_REPLICATED")

    # H20: Spatial neuron-glia metabolic associations differ in SCZ (111C-AUDIT-07 strict ceiling!)
    add("111C-H20", "Spatial neuron-glia metabolic associations differ in SCZ", "111CvI", "MEASUREMENT_UNAVAILABLE",
        "2.6 GB Visium spot matrices (GSE307403) staged for Colab Pro Stage-2 (bot_MISS[SPATIAL_SPOT_MATRICES_STAGE2_COLAB_PRO]); laminar & bulk pair coupling computed separately.",
        "Per 111C-AUDIT-07, spot-level spatial claim cannot be upgraded without actual Visium spot matrices")

    # H21: ABCA8 localization persists without marker self-inclusion (111C-AUDIT-06!)
    ac_j = J["anti_circularity_validation"]
    n_ac_sig = sum(1 for k, v in ac_j.items() if k != "GTEx_v10_13BrainRegions" and v.get("ABCA8_vs_WM_Ref_NoABCA8", {}).get("r", 0) > 0.4 and v.get("ABCA8_vs_WM_Ref_NoABCA8", {}).get("p", 1) < 0.05)
    gt_r = ac_j.get("GTEx_v10_13BrainRegions", {}).get("ABCA8_vs_WM_Ref_NoABCA8_spearman", {}).get("rho", 0)
    h21_out = "SUPPORTED_REPLICATED" if (n_ac_sig >= 2 and gt_r > 0.5) else ("SUPPORTED_SINGLE_COHORT" if n_ac_sig >= 1 else "NOT_SUPPORTED")
    add("111C-H21", "ABCA8 localization persists without marker self-inclusion", "111CvJ", h21_out,
        f"Leave-ABCA8-out WM ref r in {n_ac_sig}/3 SCZ cohorts (>0.4, p<0.05); GTEx 13-region rho={gt_r:.3f}",
        "Strictly leave-target-out ABCA8 vs WM_Ref_NoABCA8 r>0.4 & p<0.05 in >=2 cohorts + GTEx -> SUPPORTED_REPLICATED")

    # H22: Oligodendrocyte maturation-associated signatures differ in SCZ
    ol_m = [J["oligodendrocyte_effects"][k]["Maturation_Index_M38_minus_M37"] for k in J["oligodendrocyte_effects"]]
    n_ol = sum(1 for x in ol_m if x["p"] is not None and x["p"] < 0.05)
    h22_out = "SUPPORTED_REPLICATED" if n_ol >= 2 else ("SUPPORTED_SINGLE_COHORT" if n_ol == 1 else "NOT_SUPPORTED")
    add("111C-H22", "Oligodendrocyte maturation-associated signatures differ in SCZ", "111CvJ", h22_out,
        f"M38-M37 maturation index betas={[round(x['beta'],3) for x in ol_m]}, ps={[round(x['p'],4) for x in ol_m]}",
        "Maturation index (M38 - M37) p<0.05 in >=2 cohorts -> SUPPORTED_REPLICATED")

    # H23: SCZ-associated CpGs are enriched for developmental/ageing remodeling
    or_k = K["age_scz_cpg_enrichment"]["odds_ratio"]
    p_k = K["age_scz_cpg_enrichment"]["p_fisher"]
    h23_out = "SUPPORTED_SINGLE_COHORT" if (or_k > 1.2 and p_k < 0.05) else "NOT_SUPPORTED"
    add("111C-H23", "SCZ-associated CpGs are enriched for developmental/ageing remodeling", "111CvK", h23_out,
        f"GSE61380 age-SCZ CpG enrichment OR={or_k:.3f}, Fisher p={p_k:.3g} (GSE74193 Stage-2 pending)",
        "OR>1.2 & Fisher p<0.05 in GSE61380 -> SUPPORTED_SINGLE_COHORT")

    # H24: SCZ-associated methylation variability is distinguishable from mean effects
    bf_k = K["differential_variability_brown_forsythe"]
    h24_out = "SUPPORTED_SINGLE_COHORT" if (bf_k["n_var_only"] > 100 and abs(bf_k["spearman_abs_t_mean_vs_bf"]["rho"]) < 0.30) else "NOT_SUPPORTED"
    add("111C-H24", "SCZ-associated methylation variability is distinguishable from mean effects", "111CvK", h24_out,
        f"GSE61380 BF var-only CpGs={bf_k['n_var_only']}, mean-only={bf_k['n_mean_only']}, both={bf_k['n_both_mean_and_var']}, rho(|t_mean|,|t_BF|)={bf_k['spearman_abs_t_mean_vs_bf']['rho']:.3f}",
        "Var-only CpGs > 100 & |rho(mean, var)| < 0.30 -> SUPPORTED_SINGLE_COHORT")

    # H25: DNA-repair transcription overlaps with normal cortical ageing
    age_m23 = L["healthy_ageing_GSE53890"]["M23"]
    scz_m23 = [L["scz_dna_repair_telomere"][k]["M23"] for k in L["scz_dna_repair_telomere"]]
    same_m23 = sum(1 for x in scz_m23 if x["beta"] is not None and age_m23["beta"] is not None and x["beta"] * age_m23["beta"] > 0 and (x["p"] or 1) < 0.05)
    h25_out = "SUPPORTED_REPLICATED" if ((age_m23["p"] or 1) < 0.05 and same_m23 >= 2) else ("SUPPORTED_SINGLE_COHORT" if ((age_m23["p"] or 1) < 0.05 and same_m23 == 1) else ("NOMINAL_ONLY" if (age_m23["p"] or 1) < 0.05 else "NOT_SUPPORTED"))
    add("111C-H25", "DNA-repair transcription overlaps with normal cortical ageing", "111CvL", h25_out,
        f"Age M23 beta={age_m23['beta']:.3f} (p={age_m23['p']:.4g}); SCZ M23 betas={[round(x['beta'],3) for x in scz_m23]}, ps={[round(x['p'],4) for x in scz_m23]}",
        "Age M23 p<0.05 + same-sign SCZ M23 p<0.05 -> SUPPORTED")

    # H26: SCZ-associated expression changes are subtelomerically enriched
    sr = L["subtelomeric_rna_enrichment"]
    n_sub_sig = sum(1 for v in sr.values() if v["subtelomeric_5Mb_vs_interior"]["odds_ratio"] > 1.0 and v["subtelomeric_5Mb_vs_interior"]["p_fisher"] < 0.05)
    h26_out = "SUPPORTED_REPLICATED" if n_sub_sig >= 2 else ("SUPPORTED_SINGLE_COHORT" if n_sub_sig == 1 else "NOT_SUPPORTED")
    add("111C-H26", "SCZ-associated expression changes are subtelomerically enriched", "111CvL", h26_out,
        f"RNA <=5Mb OR={ {k: round(v['subtelomeric_5Mb_vs_interior']['odds_ratio'],3) for k,v in sr.items()} }, p_fisher={ {k: round(v['subtelomeric_5Mb_vs_interior']['p_fisher'],4) for k,v in sr.items()} }; DNAm OR={L['subtelomeric_dnam_GSE61380']['subtelomeric_5Mb_vs_interior']['odds_ratio']:.3f}",
        "Subtelomeric <=5Mb OR>1 & Fisher p<0.05 in >=2 RNA cohorts -> SUPPORTED_REPLICATED")

    # H27: Selected molecular maintenance loci share genetic and regulatory signals (111C-AUDIT-15!)
    add("111C-H27", "Selected molecular maintenance loci share genetic and regulatory signals", "111CvM", "NOT_ESTIMABLE",
        f"Open Targets genetic_association observed in {M['opentargets_audit_111C_AUDIT_14']['n_with_nonnull_genetic_association']}/105 genes; PGC3 chrX Wakefield ABF computed on {M['pgc3_chrX_live_scan']['total_chrX_variants_scanned']} variants; two-trait GWAS-eQTL PP.H4 awaits Stage-2 Bryois/eQTL Catalogue summary stats.",
        "Per 111C-AUDIT-15, colocalization claim stays NOT_ESTIMABLE until two-trait eQTL summary stats are ingested")

    # H28: Specific molecular maintenance signatures distinguish SCZ from BD and MDD
    n_sp_876 = N["GSE87610_Pyramidal_L3L5_Tetrads"]["category_counts"]["SCZ_specific"]
    n_sp_53 = N["GSE53987_Bulk_PFC_HPC_STR"]["category_counts"]["SCZ_specific"]
    h28_out = "SUPPORTED_REPLICATED" if (n_sp_876 >= 1 and n_sp_53 >= 1) else ("SUPPORTED_SINGLE_COHORT" if (n_sp_876 >= 1 or n_sp_53 >= 1) else "NOT_SUPPORTED")
    add("111C-H28", "Specific molecular maintenance signatures distinguish SCZ from BD and MDD", "111CvN", h28_out,
        f"Direct SCZ vs BD & SCZ vs MDD p<0.05: GSE87610={n_sp_876}/48 modules, GSE53987={n_sp_53}/48 modules",
        "Direct contrast SCZ-vs-BD & SCZ-vs-MDD p<0.05 in both GSE87610 & GSE53987 -> SUPPORTED_REPLICATED")

    # H29: Frozen CNS modules retain peripheral associations after composition adjustment
    o_pan = O["extended_panel_O01_O14"]
    n_o_raw = sum(1 for v in o_pan.values() if (v["raw_ols"]["q"] or 1) < 0.05)
    n_o_adj = sum(1 for v in o_pan.values() if (v["leukocyte_adjusted_ols"]["q"] or 1) < 0.05)
    h29_out = "SUPPORTED_SINGLE_COHORT" if n_o_adj >= 1 else ("COMPOSITION_SENSITIVE" if n_o_raw >= 1 else "NOT_SUPPORTED")
    add("111C-H29", "Frozen CNS modules retain peripheral associations after composition adjustment", "111CvO", h29_out,
        f"GSE243841 FDR<0.05 modules: raw={n_o_raw}/14, leukocyte-adjusted={n_o_adj}/14; M21 raw beta={O['m21_paradox_dissection']['m21_raw_beta']:.3f} -> adj beta={O['m21_paradox_dissection']['m21_leukocyte_adjusted_beta']:.3f}",
        "Adjusted FDR<0.05 >=1 -> SUPPORTED_SINGLE_COHORT; raw>=1 & adj==0 -> COMPOSITION_SENSITIVE")

    # H30: Integrated maintenance modules improve external prediction over baseline
    ext_aucs = [v["Ridge_MR12"]["external_auroc"] for v in P["external_prediction_benchmarks"].values()]
    ext_cis = [v["Ridge_MR12"]["external_ci95"][0] for v in P["external_prediction_benchmarks"].values()]
    n_beat = sum(1 for lo in ext_cis if lo > 0.50)
    h30_out = "SUPPORTED_REPLICATED" if n_beat >= 2 else ("SUPPORTED_SINGLE_COHORT" if n_beat == 1 else "NOT_SUPPORTED")
    add("111C-H30", "Integrated maintenance modules improve external prediction over baseline", "111CvP", h30_out,
        f"External Ridge MR12 AUROCs={[round(a,3) for a in ext_aucs]}, CI95_lo={[round(c,3) for c in ext_cis]}",
        "External AUROC 95% CI lower bound > 0.50 in >=2 transport pairs -> SUPPORTED_REPLICATED")

    return claims


def run_111CvP(prior_results: Dict[str, Any]) -> Dict[str, Any]:
    # Load all brain cohorts for integrated 12-axis resilience atlas & external prediction
    p53987_raw, e53987 = load_microarray_gene_expr("GSE53987", "GPL570")
    p53987 = _clean_gse53987_pheno(p53987_raw)
    m_pfc = (p53987["region"] == "PFC") & (p53987["diagnosis"].isin(["Control", "Schizophrenia"]))
    p_53, e_53 = p53987[m_pfc], e53987[p53987.index[m_pfc]]

    p21138_raw, e21138 = load_microarray_gene_expr("GSE21138", "GPL570")
    p21138 = _clean_gse21138_pheno(p21138_raw)
    m_21 = p21138["diagnosis"].isin(["Control", "Schizophrenia"])
    p_21, e_21 = p21138[m_21], e21138[p21138.index[m_21]]

    p_87, e_87 = load_gse87194()

    p93987_raw, e93987 = load_microarray_gene_expr("GSE93987", "GPL13158")
    p93987 = _clean_gse93987_pheno(p93987_raw)
    p_93, e_93 = aggregate_by_donor_group(e93987, p93987[p93987["diagnosis"].isin(["Control", "Schizophrenia"])], ["donor_id"])

    p87610_raw, e87610 = load_microarray_gene_expr("GSE87610", "GPL13667")
    p87610 = _clean_gse87610_pheno(p87610_raw)
    p_876, e_876 = aggregate_by_donor_group(e87610, p87610[p87610["diagnosis"].isin(["Control", "Schizophrenia"])], ["donor_id"])

    ax_53 = _axis_scores(e_53)
    ax_21 = _axis_scores(e_21)
    ax_87 = _axis_scores(e_87)
    ax_93 = _axis_scores(e_93)
    ax_876 = _axis_scores(e_876)

    # P1. Integrated 12-axis resilience atlas (betas across 5 cohorts)
    atlas_mr12 = {}
    for cname, ph, ax_df in [
        ("GSE53987_PFC", p_53, ax_53),
        ("GSE21138_BA46", p_21, ax_21),
        ("GSE87194_DLPFC", p_87, ax_87),
        ("GSE93987_Pyramidal", p_93, ax_93),
        ("GSE87610_Pyramidal", p_876, ax_876),
    ]:
        d = (ph["diagnosis"] == "Schizophrenia").astype(float).to_numpy()
        X = np.column_stack([np.ones(len(d)), d])
        atlas_mr12[cname] = {ax_id: ols_contrast(ax_df[ax_id].to_numpy(), X, col_idx=1) for ax_id in AXES_MR12}

    # P2. Effective rank r_eff with 1,000-permutation null reference
    reff = {
        "GSE53987_PFC": _effective_rank_with_perm(ax_53.to_numpy(dtype=float)),
        "GSE21138_BA46": _effective_rank_with_perm(ax_21.to_numpy(dtype=float)),
        "GSE87194_DLPFC": _effective_rank_with_perm(ax_87.to_numpy(dtype=float)),
    }

    # P3/P4. Nested CV + External Cohort Transport
    y53 = (p_53["diagnosis"] == "Schizophrenia").astype(int).to_numpy()
    y21 = (p_21["diagnosis"] == "Schizophrenia").astype(int).to_numpy()
    y87 = (p_87["diagnosis"] == "Schizophrenia").astype(int).to_numpy()
    y93 = (p_93["diagnosis"] == "Schizophrenia").astype(int).to_numpy()
    y876 = (p_876["diagnosis"] == "Schizophrenia").astype(int).to_numpy()

    benchmarks = {
        "GSE53987_PFC_to_GSE21138_BA46": _nested_cv_and_external(ax_53.to_numpy(), y53, ax_21.to_numpy(), y21),
        "GSE21138_BA46_to_GSE53987_PFC": _nested_cv_and_external(ax_21.to_numpy(), y21, ax_53.to_numpy(), y53),
        "GSE53987_PFC_to_GSE87194_DLPFC": _nested_cv_and_external(ax_53.to_numpy(), y53, ax_87.to_numpy(), y87),
        "GSE93987_Pyr_to_GSE87610_Pyr": _nested_cv_and_external(ax_93.to_numpy(), y93, ax_876.to_numpy(), y876),
    }

    p_stub = {
        "study_id": "111CvP",
        "title": "Integrated Molecular Resilience Atlas and External Prediction",
        "integrated_axes_MR12": {k: v[0] for k, v in AXES_MR12.items()},
        "atlas_effects_by_cohort": atlas_mr12,
        "effective_rank_analysis": reff,
        "external_prediction_benchmarks": benchmarks,
    }
    all_res = dict(prior_results)
    all_res["111CvP"] = p_stub
    claims_30 = _adjudicate_30_claims(all_res)
    outcome_counts = pd.Series([c["outcome"] for c in claims_30]).value_counts().to_dict()

    bot_miss_ledger = [
        {"code": "bot_MISS[SPATIAL_SPOT_MATRICES_STAGE2_COLAB_PRO]", "study": "111CvI", "claim": "111C-H20",
         "reason": "2.6 GB Visium spot matrices (GSE307403) deferred to Colab Pro Stage-2 toggle."},
        {"code": "bot_MISS[SNRNASEQ_OFC_10.7GB_STAGE2_COLAB_PRO]", "study": "111CvA/B", "claim": "111C-H02/H04",
         "reason": "10.7 GB GSE254569 OFC snRNA-seq H5AD deferred to Colab Pro Stage-2 toggle; laser-captured PV (GSE93577) and pyramidal (GSE93987/GSE87610) neurons analyzed live in Profile-1."},
        {"code": "bot_MISS[GSE74193_2.5GB_PROCDATA_STAGE2_COLAB_PRO]", "study": "111CvK", "claim": "111C-H23",
         "reason": "2.5 GB GSE74193 developing DLPFC beta matrix deferred to Stage-2; GSE61380 BA9 DNAm analyzed live in Profile-1."},
        {"code": "bot_MISS[GSE152027_2.6GB_BLOOD_DNAM_STAGE2_COLAB_PRO]", "study": "111CvO", "claim": "111C-H29",
         "reason": "2.6 GB GSE152027 blood DNAm deferred to Stage-2; GSE243841 drug-naive blood RNA-seq analyzed live in Profile-1."},
        {"code": "bot_MISS[AUTOSOMAL_EQTL_COLOC_STAGE2_COLAB_PRO]", "study": "111CvM", "claim": "111C-H27",
         "reason": "5.1 GB Bryois & 443 MB PGC3 autosomal summary stats deferred to Stage-2; PGC3 chrX Wakefield ABF & Open Targets 105-gene audit executed live."},
    ]

    p_stub["thirty_claim_adjudication"] = claims_30
    p_stub["claim_outcome_summary"] = outcome_counts
    p_stub["bot_miss_ledger"] = bot_miss_ledger
    write_json(RESULTS_DIR / "111CvP_integrated_atlas_and_closure.json", p_stub)
    return p_stub
