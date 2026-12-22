"""
Programme EC-2026 — Suite 104D Track I Runner: Direct Human Fatigue, Psychomotor Slowing, Anhedonia & PEM
Studies: 104DvA (GSE14786 + GSE30174), 104DvB (GSE135524), 104DvC (GSE336230), 104DvD (GSE128078), 104DvE (GSE214283).
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import RidgeCV
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import KFold

import enter_cell
from enter_cell import ClusterVarianceKind, donor_clustered_ols
from enter_core import named_rng

from suite_104d_common import (
    DATA_DIR,
    GENE_MODULES,
    RESULTS_DIR,
    bh_fdr,
    hedges_g,
    make_witness,
    score_module,
    write_strict_json,
)


def _load_mitotransl() -> List[str]:
    mp = json.loads((DATA_DIR / "mitopathways3.json").read_text(encoding="utf-8"))
    for k, v in mp.items():
        if k.strip().lower() == "translation":
            return v
    return GENE_MODULES["Core4_MitoTransl"]


MITO_TRANSL_FULL = _load_mitotransl()


def run_104dva() -> Dict[str, Any]:
    """104DvA: Persistent fatigue independent of depression (GSE14786 + GSE30174)."""
    out = RESULTS_DIR / "104DvA"
    out.mkdir(parents=True, exist_ok=True)
    expr = pd.read_parquet(DATA_DIR / "GSE14786_expr.parquet")
    meta = pd.read_csv(DATA_DIR / "GSE14786_meta.csv", index_col=0)
    common = [c for c in expr.columns if c in meta.index]
    expr = expr[common]
    meta = meta.loc[common].copy()

    # Parse fatigue & distress indicators (0/1 or yes/no)
    def to_bin(s: pd.Series) -> pd.Series:
        out_v = []
        for x in s:
            xs = str(x).strip().lower()
            if xs in ("1", "1.0", "yes", "true", "fatigued", "distressed"):
                out_v.append(1.0)
            elif xs in ("0", "0.0", "no", "false", "non-fatigued", "not fatigued", "not distressed"):
                out_v.append(0.0)
            else:
                out_v.append(np.nan)
        return pd.Series(out_v, index=s.index)

    f04 = to_bin(meta["fatigued_04"])
    f07 = to_bin(meta["fatigued_07"])
    d04 = to_bin(meta["hadsdistressed_04"])
    d07 = to_bin(meta["hadsdistressed_07"])
    meta["f04"] = f04
    meta["f07"] = f07
    meta["d04"] = d04
    meta["d07"] = d07
    meta["persistent_fatigue"] = np.where((f04 == 1) & (f07 == 1), 1.0, np.where((f04 == 0) & (f07 == 0), 0.0, np.nan))
    meta["any_distress"] = np.where((d04 == 1) | (d07 == 1), 1.0, np.where((d04 == 0) & (d07 == 0), 0.0, np.nan))
    meta["rin_num"] = pd.to_numeric(meta.get("rin", np.nan), errors="coerce")

    # Collapse repeated arrays per patientid (donor-level inference!)
    pid_col = meta["patientid"].astype(str)
    meta["donor"] = pid_col
    # Compute module scores per sample, then average by donor
    mod_map = {
        "MitoTransl_Full": MITO_TRANSL_FULL,
        "Core4_MitoTransl": GENE_MODULES["Core4_MitoTransl"],
        "CytosolicRibosome": GENE_MODULES["CytosolicRibosome"],
        "OXPHOS": GENE_MODULES["OXPHOS"],
        "Inflammatory": GENE_MODULES["Inflammatory"],
        "GlucocorticoidStress": GENE_MODULES["GlucocorticoidStress"],
        "NAD_Salvage": GENE_MODULES["NAD_Salvage"],
        "ISR": GENE_MODULES["ISR"],
        "Redox_Maintenance": GENE_MODULES["Redox_Maintenance"],
        "Neutrophil_Proxy": GENE_MODULES["Neutrophil_Markers"],
        "Lymphocyte_Proxy": GENE_MODULES["Lymphocyte_Markers"],
        "Monocyte_Proxy": GENE_MODULES["Monocyte_Markers"],
    }
    cov_counts = {}
    for mname, mgenes in mod_map.items():
        sc, n_cov = score_module(expr, mgenes, min_genes=2)
        meta[mname] = sc
        cov_counts[mname] = n_cov

    # Frozen FRS 1.0 (zero refit)
    meta["FRS_1_0"] = meta["MitoTransl_Full"] - meta["Inflammatory"] - meta["GlucocorticoidStress"]

    # Donor-level aggregation
    num_cols = list(mod_map.keys()) + ["FRS_1_0", "persistent_fatigue", "f04", "f07", "any_distress", "d04", "d07", "rin_num"]
    donor_df = meta.groupby("donor")[num_cols].mean()
    # Keep strictly classified persistent fatigue (1.0) vs consistently non-fatigued (0.0)
    pf_df = donor_df[donor_df["persistent_fatigue"].isin([0.0, 1.0])].copy()
    n_pf = int((pf_df["persistent_fatigue"] == 1.0).sum())
    n_nf = int((pf_df["persistent_fatigue"] == 0.0).sum())

    rows = []
    for mname in ["MitoTransl_Full", "Core4_MitoTransl", "CytosolicRibosome", "OXPHOS",
                  "Inflammatory", "GlucocorticoidStress", "NAD_Salvage", "ISR", "Redox_Maintenance", "FRS_1_0"]:
        x1 = pf_df.loc[pf_df["persistent_fatigue"] == 1.0, mname].dropna().values
        x0 = pf_df.loc[pf_df["persistent_fatigue"] == 0.0, mname].dropna().values
        g, se, t_val, p_val = hedges_g(x1, x0)

        # Adjusted OLS: Module ~ persistent_fatigue + any_distress + Neutrophil + Lymphocyte + Monocyte
        sub = pf_df[[mname, "persistent_fatigue", "any_distress", "Neutrophil_Proxy", "Lymphocyte_Proxy", "Monocyte_Proxy"]].dropna()
        if len(sub) >= 20:
            X = np.column_stack([
                np.ones(len(sub)),
                sub["persistent_fatigue"].values,
                sub["any_distress"].values,
                sub["Neutrophil_Proxy"].values,
                sub["Lymphocyte_Proxy"].values,
                sub["Monocyte_Proxy"].values,
            ])
            y = sub[mname].values
            ols_res = donor_clustered_ols(X, y, np.arange(len(sub)), variance_kind=ClusterVarianceKind.CR2)
            beta_adj = float(ols_res.beta[1])
            se_adj = float(ols_res.se[1])
            p_adj = float(ols_res.p_value[1])
            # Interaction model: persistent_fatigue * any_distress
            Xi = np.column_stack([X, (sub["persistent_fatigue"] * sub["any_distress"]).values])
            olsi = donor_clustered_ols(Xi, y, np.arange(len(sub)), variance_kind=ClusterVarianceKind.CR2)
            beta_int = float(olsi.beta[-1])
            p_int = float(olsi.p_value[-1])
        else:
            beta_adj = se_adj = p_adj = beta_int = p_int = float("nan")

        rows.append({
            "module": mname,
            "genes_covered": int(cov_counts.get(mname, 0)),
            "n_persistent_fatigue": n_pf,
            "n_non_fatigued": n_nf,
            "hedges_g_unadj": g,
            "se_unadj": se,
            "p_unadj": p_val,
            "beta_adj_distress_cell": beta_adj,
            "se_adj": se_adj,
            "p_adj": p_adj,
            "beta_fatigue_x_distress": beta_int,
            "p_interaction": p_int,
        })

    res_df = pd.DataFrame(rows)
    res_df["fdr_unadj"] = bh_fdr(res_df["p_unadj"].tolist())
    res_df["fdr_adj"] = bh_fdr(res_df["p_adj"].tolist())
    res_df.to_csv(out / "104DvA_GSE14786_fatigue_modules.csv", index=False)

    # Frozen FRS 1.0 AUROC (lower FRS = higher fatigue -> score -FRS_1_0)
    frs_sub = pf_df[["persistent_fatigue", "FRS_1_0"]].dropna()
    y_true = frs_sub["persistent_fatigue"].values.astype(int)
    y_score = -frs_sub["FRS_1_0"].values
    auroc_frs1 = float(roc_auc_score(y_true, y_score))
    rng = named_rng(1042026, analysis_id="FRS1_perm", method_id="perm")
    perm_aucs = np.array([roc_auc_score(rng.permutation(y_true), y_score) for _ in range(2000)])
    p_perm_frs1 = float((np.sum(perm_aucs >= auroc_frs1) + 1) / (len(perm_aucs) + 1))

    # GSE30174 secondary check (longitudinal radiotherapy fatigue)
    e30 = pd.read_parquet(DATA_DIR / "GSE30174_expr.parquet")
    m30 = pd.read_csv(DATA_DIR / "GSE30174_meta.csv", index_col=0)
    c30 = [c for c in e30.columns if c in m30.index]
    e30, m30 = e30[c30], m30.loc[c30].copy()
    mt30, _ = score_module(e30, MITO_TRANSL_FULL)
    inf30, _ = score_module(e30, GENE_MODULES["Inflammatory"])
    gc30, _ = score_module(e30, GENE_MODULES["GlucocorticoidStress"])
    m30["MitoTransl_Full"] = mt30
    m30["Inflammatory"] = inf30
    m30["FRS_1_0"] = mt30 - inf30 - gc30
    is_ebrt = m30["treatment"].astype(str).str.lower().str.contains("radiation|ebrt")
    is_base = m30["source_name"].astype(str).str.lower().str.contains("baseline")
    g30, _, _, p30 = hedges_g(m30.loc[is_ebrt, "MitoTransl_Full"].values, m30.loc[is_base, "MitoTransl_Full"].values)

    primary = res_df[res_df["module"] == "MitoTransl_Full"].iloc[0].to_dict()
    summary = make_witness(
        study_id="104DvA",
        title="Persistent Fatigue Independent of Depression (GSE14786 + GSE30174)",
        status="COMPLETE",
        datasets_used=["GSE14786", "GSE30174", "MitoCarta3.0_Pathways"],
        primary_metric={
            "n_donors_total": int(len(donor_df)),
            "n_persistent_fatigue": n_pf,
            "n_consistently_non_fatigued": n_nf,
            "primary_MitoTransl_hedges_g": primary["hedges_g_unadj"],
            "primary_MitoTransl_p_unadj": primary["p_unadj"],
            "primary_MitoTransl_beta_adj_distress_cell": primary["beta_adj_distress_cell"],
            "primary_MitoTransl_p_adj": primary["p_adj"],
            "frozen_FRS1_AUROC_persistent_fatigue": auroc_frs1,
            "frozen_FRS1_perm_p": p_perm_frs1,
            "GSE30174_EBRT_vs_baseline_MitoTransl_g": g30,
            "GSE30174_EBRT_vs_baseline_p": p30,
        },
        bot_miss=["bot_MISS[DIRECT_FATIGUE_SCORE_UNAVAILABLE]"] if "fatigue" not in str(m30.columns).lower() else [],
        notes="GSE14786 donor-collapsed (patientid) persistent fatigue (2004 & 2007) adjusted for HADS distress & leukocyte proxies.",
    )
    write_strict_json(out / "104DvA_summary.json", summary)
    print(f"[104DvA] n={n_pf} PF vs {n_nf} NF | MitoTransl g={primary['hedges_g_unadj']:.3f} (p={primary['p_unadj']:.4f}), adj beta={primary['beta_adj_distress_cell']:.3f} (p={primary['p_adj']:.4f}) | FRS1 AUROC={auroc_frs1:.3f} (p={p_perm_frs1:.3f})")
    return summary


def run_104dvb() -> Dict[str, Any]:
    """104DvB: Psychomotor slowing and motivational bioenergetics (GSE135524, n=88)."""
    out = RESULTS_DIR / "104DvB"
    out.mkdir(parents=True, exist_ok=True)
    expr = pd.read_parquet(DATA_DIR / "GSE135524_expr.parquet")
    meta = pd.read_csv(DATA_DIR / "GSE135524_meta.csv", index_col=0)
    common = [c for c in expr.columns if c in meta.index]
    expr, meta = expr[common], meta.loc[common].copy()

    meta["psy"] = pd.to_numeric(meta["psychomotor_composite_score"], errors="coerce")
    meta["age_n"] = pd.to_numeric(meta["age"], errors="coerce")
    meta["bmi_n"] = pd.to_numeric(meta["bmi"], errors="coerce")
    meta["sex_m"] = (meta["sex"].astype(str).str.lower().str.strip() == "male").astype(float)
    meta["hamd_ex8"] = pd.to_numeric(meta["hamd_score_excluding_item_8"], errors="coerce")

    mods = {
        "Inflammatory": GENE_MODULES["Inflammatory"],
        "MitoTransl_Full": MITO_TRANSL_FULL,
        "Core4_MitoTransl": GENE_MODULES["Core4_MitoTransl"],
        "OXPHOS": GENE_MODULES["OXPHOS"],
        "NAD_Salvage": GENE_MODULES["NAD_Salvage"],
        "GlucocorticoidStress": GENE_MODULES["GlucocorticoidStress"],
        "CytosolicRibosome": GENE_MODULES["CytosolicRibosome"],
        "Neutrophil_Proxy": GENE_MODULES["Neutrophil_Markers"],
        "Lymphocyte_Proxy": GENE_MODULES["Lymphocyte_Markers"],
        "Monocyte_Proxy": GENE_MODULES["Monocyte_Markers"],
    }
    for mn, mg in mods.items():
        meta[mn], _ = score_module(expr, mg, min_genes=2)
    meta["OXPHOS_NAD"] = 0.5 * (meta["OXPHOS"] + meta["NAD_Salvage"])
    meta["FRS_1_0"] = meta["MitoTransl_Full"] - meta["Inflammatory"] - meta["GlucocorticoidStress"]

    df = meta.dropna(subset=["psy", "age_n", "bmi_n", "sex_m", "hamd_ex8", "Inflammatory", "MitoTransl_Full"]).copy()
    rng = named_rng(1042026, analysis_id="psychomotor_boot", method_id="bootstrap")

    # Spearman correlations + 2000-bootstrap 95% CIs
    corr_rows = []
    for mn in ["Inflammatory", "MitoTransl_Full", "Core4_MitoTransl", "OXPHOS", "NAD_Salvage", "OXPHOS_NAD", "GlucocorticoidStress", "CytosolicRibosome", "FRS_1_0"]:
        x = df[mn].values
        y = df["psy"].values
        rho, p = stats.spearmanr(x, y)
        boots = []
        n = len(df)
        for _ in range(2000):
            idx = rng.integers(0, n, size=n)
            boots.append(stats.spearmanr(x[idx], y[idx])[0])
        ci_lo, ci_hi = float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))
        # Leukocyte-adjusted partial association
        X = np.column_stack([np.ones(n), x, df["age_n"], df["sex_m"], df["bmi_n"], df["Neutrophil_Proxy"], df["Lymphocyte_Proxy"], df["Monocyte_Proxy"]])
        ols = donor_clustered_ols(X, y, np.arange(n), variance_kind=ClusterVarianceKind.CR2)
        corr_rows.append({
            "module": mn, "n": n, "spearman_rho": float(rho), "p_spearman": float(p),
            "boot_ci_lo": ci_lo, "boot_ci_hi": ci_hi,
            "beta_adj_demo_leuko": float(ols.beta[1]), "se_adj": float(ols.se[1]), "p_adj": float(ols.p_value[1]),
        })
    corr_df = pd.DataFrame(corr_rows)
    corr_df["fdr_spearman"] = bh_fdr(corr_df["p_spearman"].tolist())
    corr_df["fdr_adj"] = bh_fdr(corr_df["p_adj"].tolist())
    corr_df.to_csv(out / "104DvB_GSE135524_correlations.csv", index=False)

    # Prespecified M0-M5 models with 5-fold CV out-of-sample R^2
    base_covs = ["age_n", "sex_m", "bmi_n", "hamd_ex8"]
    model_specs = {
        "M0_DemoCovs": base_covs,
        "M1_Inflammatory": base_covs + ["Inflammatory"],
        "M2_MitoTransl": base_covs + ["MitoTransl_Full"],
        "M3_OXPHOS_NAD": base_covs + ["OXPHOS", "NAD_Salvage"],
        "M4_Glucocorticoid": base_covs + ["GlucocorticoidStress"],
        "M5_Combined": base_covs + ["Inflammatory", "MitoTransl_Full", "OXPHOS", "NAD_Salvage", "GlucocorticoidStress"],
    }
    kf = KFold(n_splits=5, shuffle=True, random_state=104)
    y_all = df["psy"].values
    model_rows = []
    m0_r2 = 0.0
    for mname, cols in model_specs.items():
        X_all = df[cols].values
        preds = np.zeros_like(y_all, dtype=float)
        for tr, te in kf.split(X_all):
            mu, sd = X_all[tr].mean(axis=0), X_all[tr].std(axis=0) + 1e-8
            reg = RidgeCV(alphas=np.logspace(-2, 3, 25))
            reg.fit((X_all[tr] - mu) / sd, y_all[tr])
            preds[te] = reg.predict((X_all[te] - mu) / sd)
        ss_res = float(np.sum((y_all - preds) ** 2))
        ss_tot = float(np.sum((y_all - np.mean(y_all)) ** 2))
        r2_cv = 1.0 - ss_res / ss_tot
        mae_cv = float(np.mean(np.abs(y_all - preds)))
        rho_cv = float(stats.spearmanr(y_all, preds)[0])
        if mname == "M0_DemoCovs":
            m0_r2 = r2_cv
        model_rows.append({
            "model": mname, "n_features": len(cols), "cv_r2": r2_cv,
            "delta_r2_vs_M0": r2_cv - m0_r2, "cv_mae": mae_cv, "cv_spearman": rho_cv,
        })
    mod_df = pd.DataFrame(model_rows)
    mod_df.to_csv(out / "104DvB_GSE135524_models_M0_M5.csv", index=False)

    inf_row = corr_df[corr_df["module"] == "Inflammatory"].iloc[0]
    mt_row = corr_df[corr_df["module"] == "MitoTransl_Full"].iloc[0]
    summary = make_witness(
        study_id="104DvB",
        title="Psychomotor Slowing and Motivational Bioenergetics (GSE135524)",
        status="COMPLETE",
        datasets_used=["GSE135524", "MitoCarta3.0_Pathways"],
        primary_metric={
            "n_donors": int(len(df)),
            "Inflammatory_spearman_rho": float(inf_row["spearman_rho"]),
            "Inflammatory_p": float(inf_row["p_spearman"]),
            "MitoTransl_spearman_rho": float(mt_row["spearman_rho"]),
            "MitoTransl_p": float(mt_row["p_spearman"]),
            "M0_cv_r2": float(mod_df.loc[mod_df["model"] == "M0_DemoCovs", "cv_r2"].iloc[0]),
            "M1_Inflammatory_cv_r2": float(mod_df.loc[mod_df["model"] == "M1_Inflammatory", "cv_r2"].iloc[0]),
            "M5_Combined_cv_r2": float(mod_df.loc[mod_df["model"] == "M5_Combined", "cv_r2"].iloc[0]),
        },
        bot_miss=["bot_MISS[AVOLITION_NOT_MEASURED]"],
        notes="Psychomotor composite score evaluated with donor-level bootstrap CIs and 5-fold CV (training-only scaling).",
    )
    write_strict_json(out / "104DvB_summary.json", summary)
    print(f"[104DvB] n={len(df)} | Inflamm rho={inf_row['spearman_rho']:.3f} (p={inf_row['p_spearman']:.4f}) | MitoTransl rho={mt_row['spearman_rho']:.3f} (p={mt_row['p_spearman']:.4f})")
    return summary


def run_104dvc() -> Dict[str, Any]:
    """104DvC: Anhedonia, CRP and monocyte immunometabolism (GSE336230, EXPLORATORY_SMALL_N)."""
    out = RESULTS_DIR / "104DvC"
    out.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(DATA_DIR / "GSE336230_meta.csv", index_col=0)
    xlsx_path = DATA_DIR / "GSE336230_descriptive.xlsx"
    desc_df = pd.read_excel(xlsx_path)
    desc_df.to_csv(out / "104DvC_GSE336230_descriptive_audit.csv", index=False)

    # Audit columns for CRP, SHAPS/anhedonia, paired donors
    cols_low = {c: str(c).lower() for c in desc_df.columns}
    has_anhedonia = any(any(k in cl for k in ("shaps", "anhed", "snps")) for cl in cols_low.values())
    has_crp = any("crp" in cl for cl in cols_low.values())
    n_samples = int(len(meta))
    n_inflix = int(meta["treatment"].astype(str).str.lower().str.contains("inflix").sum())

    bot_miss = ["bot_MISS[ARCHIVE_NOT_DOWNLOADED]", "bot_MISS[INSUFFICIENT_PAIRED_DONORS]"]
    if not has_anhedonia:
        bot_miss.append("bot_MISS[ANHEDONIA_SCORE_NOT_RELEASED]")

    summary = make_witness(
        study_id="104DvC",
        title="Anhedonia, CRP and Monocyte Immunometabolism (GSE336230 — EXPLORATORY_SMALL_N)",
        status="PARTIAL_EXPLORATORY_SMALL_N",
        datasets_used=["GSE336230"],
        primary_metric={
            "designation": "EXPLORATORY_SMALL_N",
            "n_samples_geo": n_samples,
            "n_paired_high_crp_infliximab": n_inflix,
            "descriptive_table_rows": int(len(desc_df)),
            "descriptive_table_cols": list(desc_df.columns),
            "crp_column_present": has_crp,
            "anhedonia_column_present": has_anhedonia,
        },
        bot_miss=bot_miss,
        notes="Mandatory EXPLORATORY_SMALL_N (3 paired high-CRP donors). Descriptive metadata XLSX audited live; 1.1 GB Seurat RDS typed bot_MISS[ARCHIVE_NOT_DOWNLOADED] due to container disk cap.",
    )
    write_strict_json(out / "104DvC_summary.json", summary)
    print(f"[104DvC] EXPLORATORY_SMALL_N | samples={n_samples}, paired_inflix={n_inflix}, desc_rows={len(desc_df)}, anhedonia_col={has_anhedonia}")
    return summary


def run_104dvd() -> Dict[str, Any]:
    """104DvD: Post-exertional malaise & molecular recovery dynamics (GSE128078)."""
    out = RESULTS_DIR / "104DvD"
    out.mkdir(parents=True, exist_ok=True)
    expr = pd.read_parquet(DATA_DIR / "GSE128078_expr.parquet")
    meta = pd.read_csv(DATA_DIR / "GSE128078_meta.csv", index_col=0)
    # Match meta['title'] to expr columns
    meta = meta[meta["title"].isin(expr.columns)].copy()
    expr = expr[meta["title"].tolist()]
    expr.columns = meta.index

    meta["is_mecfs"] = meta["disease_state"].astype(str).str.upper().str.contains("ME|CFS|PATIENT|CASE").astype(float)
    meta["day"] = pd.to_numeric(meta["timepoint_(day)"], errors="coerce")
    meta["donor"] = meta["individual_identifier"].astype(str)

    test_mods = {
        "MitoTransl_Full": MITO_TRANSL_FULL,
        "Core4_MitoTransl": GENE_MODULES["Core4_MitoTransl"],
        "CytosolicRibosome": GENE_MODULES["CytosolicRibosome"],
        "OXPHOS": GENE_MODULES["OXPHOS"],
        "Inflammatory": GENE_MODULES["Inflammatory"],
        "GlucocorticoidStress": GENE_MODULES["GlucocorticoidStress"],
        "ISR": GENE_MODULES["ISR"],
        "NAD_Salvage": GENE_MODULES["NAD_Salvage"],
        "Proteostasis_Chaperonin": GENE_MODULES["Proteostasis_Chaperonin"],
    }
    for mn, mg in test_mods.items():
        meta[mn], _ = score_module(expr, mg, min_genes=2)

    # Donor-clustered longitudinal model: Y_it ~ is_mecfs + I(day==2) + I(day==3) + I(day==7) + DxT interactions
    rows = []
    donors_unique = meta["donor"].unique()
    donor_codes = pd.Categorical(meta["donor"]).codes
    n_mecfs_donors = int(meta.groupby("donor")["is_mecfs"].first().sum())
    n_ctrl_donors = int(len(donors_unique) - n_mecfs_donors)

    for mn in test_mods:
        sub = meta[[mn, "is_mecfs", "day", "donor"]].dropna().copy()
        d1 = sub[sub["day"] == 1]
        g_base, _, _, p_base = hedges_g(d1.loc[d1["is_mecfs"] == 1, mn].values, d1.loc[d1["is_mecfs"] == 0, mn].values)

        # Within-donor deltas vs Day 1
        piv = sub.pivot_table(index="donor", columns="day", values=mn)
        grp = sub.groupby("donor")["is_mecfs"].first().reindex(piv.index)
        d21 = (piv[2] - piv[1]) if (2 in piv.columns and 1 in piv.columns) else pd.Series(dtype=float)
        d31 = (piv[3] - piv[1]) if (3 in piv.columns and 1 in piv.columns) else pd.Series(dtype=float)
        d71 = (piv[7] - piv[1]) if (7 in piv.columns and 1 in piv.columns) else pd.Series(dtype=float)

        g_d2, _, _, p_d2 = hedges_g(d21[grp == 1].dropna().values, d21[grp == 0].dropna().values)
        g_d3, _, _, p_d3 = hedges_g(d31[grp == 1].dropna().values, d31[grp == 0].dropna().values)
        g_d7, _, _, p_d7 = hedges_g(d71[grp == 1].dropna().values, d71[grp == 0].dropna().values)

        # CR2 donor-clustered OLS with continuous recovery slope (day_post = day - 1) and D x day_post interaction
        day_post = (sub["day"] - 1.0).values
        D = sub["is_mecfs"].values
        X = np.column_stack([np.ones(len(sub)), D, day_post, D * day_post])
        cl = pd.Categorical(sub["donor"]).codes
        ols = donor_clustered_ols(X, sub[mn].values, cl, variance_kind=ClusterVarianceKind.CR2)
        rows.append({
            "module": mn,
            "n_mecfs_donors": n_mecfs_donors,
            "n_ctrl_donors": n_ctrl_donors,
            "baseline_g": g_base, "baseline_p": p_base,
            "delta_day2_vs1_g": g_d2, "delta_day2_vs1_p": p_d2,
            "delta_day3_vs1_g": g_d3, "delta_day3_vs1_p": p_d3,
            "delta_day7_vs1_g": g_d7, "delta_day7_vs1_p": p_d7,
            "cr2_beta_DxTime": float(ols.beta[3]),
            "cr2_se_DxTime": float(ols.se[3]),
            "cr2_p_DxTime": float(ols.p_value[3]),
        })
    res_df = pd.DataFrame(rows)
    res_df["fdr_baseline"] = bh_fdr(res_df["baseline_p"].tolist())
    res_df["fdr_DxTime"] = bh_fdr(res_df["cr2_p_DxTime"].tolist())
    res_df.to_csv(out / "104DvD_GSE128078_longitudinal_PEM.csv", index=False)

    # Expression-matched random module null (500 draws) for MitoTransl DxTime
    rng = named_rng(1042026, analysis_id="pem_null", method_id="matched_random")
    all_genes = expr.index.tolist()
    obs_abs_b = abs(float(res_df.loc[res_df["module"] == "MitoTransl_Full", "cr2_beta_DxTime"].iloc[0]))
    null_bs = []
    # Precompute z-matrix for fast sampling
    z_mat = expr.sub(expr.mean(axis=1), axis=0).div(expr.std(axis=1, ddof=1).replace(0, np.nan), axis=0).dropna()
    z_vals = z_mat.values
    D_vec = meta["is_mecfs"].values
    t_vec = (meta["day"] - 1.0).values
    X_null = np.column_stack([np.ones(len(meta)), D_vec, t_vec, D_vec * t_vec])
    XtX_inv_Xt = np.linalg.pinv(X_null)
    for _ in range(500):
        idx = rng.choice(z_vals.shape[0], size=min(100, z_vals.shape[0]), replace=False)
        y_rand = np.nanmean(z_vals[idx, :], axis=0)
        b_rand = XtX_inv_Xt @ y_rand
        null_bs.append(abs(float(b_rand[3])))
    p_null_mito = float((np.sum(np.array(null_bs) >= obs_abs_b) + 1) / (len(null_bs) + 1))

    mt_r = res_df[res_df["module"] == "MitoTransl_Full"].iloc[0]
    summary = make_witness(
        study_id="104DvD",
        title="Post-Exertional Malaise and Molecular Recovery Dynamics (GSE128078)",
        status="COMPLETE",
        datasets_used=["GSE128078", "MitoCarta3.0_Pathways"],
        primary_metric={
            "n_samples": int(len(meta)),
            "n_mecfs_donors": n_mecfs_donors,
            "n_ctrl_donors": n_ctrl_donors,
            "MitoTransl_baseline_g": float(mt_r["baseline_g"]),
            "MitoTransl_DxTime_beta": float(mt_r["cr2_beta_DxTime"]),
            "MitoTransl_DxTime_p": float(mt_r["cr2_p_DxTime"]),
            "MitoTransl_random_null_p": p_null_mito,
            "n_modules_fdr_lt_05_DxTime": int((res_df["fdr_DxTime"] < 0.05).sum()),
        },
        bot_miss=[],
        notes="Donor-clustered CR2 longitudinal model across Days 1, 2, 3, 7 post-CPET; rigorous negative-result verification.",
    )
    write_strict_json(out / "104DvD_summary.json", summary)
    print(f"[104DvD] n={n_mecfs_donors} ME/CFS vs {n_ctrl_donors} ctrl ({len(meta)} samples) | MitoTransl DxT beta={mt_r['cr2_beta_DxTime']:.4f} (p={mt_r['cr2_p_DxTime']:.4f}, null_p={p_null_mito:.3f})")
    return summary


def run_104dve() -> Dict[str, Any]:
    """104DvE: Cell-type-specific exercise intolerance (GSE214283 design & batch audit + PBMC deconvolution)."""
    out = RESULTS_DIR / "104DvE"
    out.mkdir(parents=True, exist_ok=True)
    m214 = pd.read_csv(DATA_DIR / "GSE214283_meta.csv", index_col=0)
    # Extract donor ID from title (e.g., COR-6913-D1 -> COR-6913)
    m214["donor"] = m214["title"].astype(str).str.replace(r"-D[12]$", "", regex=True)
    n_donors = int(m214["donor"].nunique())
    don_grp = m214.groupby("donor")["disease_state"].first()
    n_cases = int((don_grp.astype(str).str.lower() == "case").sum())
    n_ctrls = int((don_grp.astype(str).str.lower() == "control").sum())

    # Batch-diagnosis confounding audit (G11)
    ct_batch = pd.crosstab(m214["disease_state"], m214["chromium_batch"])
    chi2_b, p_batch, _, _ = stats.chi2_contingency(ct_batch)
    ct_sex = pd.crosstab(don_grp, m214.groupby("donor")["sex"].first())
    chi2_s, p_sex, _, _ = stats.chi2_contingency(ct_sex)

    # Cell-composition vs intracellular decomposition in NIH PBMC (GSE251872) & GSE128078 blood
    e_pbmc = pd.read_parquet(DATA_DIR / "GSE251872_expr.parquet")
    m_pbmc = pd.read_csv(DATA_DIR / "GSE251872_meta.csv", index_col=0)
    cp = [c for c in e_pbmc.columns if c in m_pbmc.index]
    e_pbmc, m_pbmc = e_pbmc[cp], m_pbmc.loc[cp].copy()
    m_pbmc["is_mecfs"] = (~m_pbmc["title"].astype(str).str.contains(", HV,")).astype(float)

    decomp_rows = []
    for cname, cgenes in [
        ("Monocyte_Markers", GENE_MODULES["Monocyte_Markers"]),
        ("Lymphocyte_Markers", GENE_MODULES["Lymphocyte_Markers"]),
        ("Neutrophil_Markers", GENE_MODULES["Neutrophil_Markers"]),
        ("Platelet_Markers", GENE_MODULES["Platelet_Markers"]),
        ("MitoTransl_Full", MITO_TRANSL_FULL),
        ("OXPHOS", GENE_MODULES["OXPHOS"]),
        ("Inflammatory", GENE_MODULES["Inflammatory"]),
    ]:
        sc, ncov = score_module(e_pbmc, cgenes, min_genes=2)
        m_pbmc[cname] = sc
        g, se, t_v, p_v = hedges_g(sc[m_pbmc["is_mecfs"] == 1].values, sc[m_pbmc["is_mecfs"] == 0].values)
        decomp_rows.append({"compartment": "PBMC_GSE251872", "module": cname, "genes_cov": ncov, "hedges_g": g, "se": se, "p": p_v})

    # Adjust MitoTransl for immune composition & platelet markers in PBMC
    sub = m_pbmc[["MitoTransl_Full", "is_mecfs", "Monocyte_Markers", "Lymphocyte_Markers", "Platelet_Markers"]].dropna()
    X = np.column_stack([np.ones(len(sub)), sub["is_mecfs"], sub["Monocyte_Markers"], sub["Lymphocyte_Markers"], sub["Platelet_Markers"]])
    ols_p = donor_clustered_ols(X, sub["MitoTransl_Full"].values, np.arange(len(sub)), variance_kind=ClusterVarianceKind.CR2)

    dec_df = pd.DataFrame(decomp_rows)
    dec_df["fdr"] = bh_fdr(dec_df["p"].tolist())
    dec_df.to_csv(out / "104DvE_PBMC_cell_decomposition.csv", index=False)

    summary = make_witness(
        study_id="104DvE",
        title="Cell-Type-Specific Exercise Intolerance (GSE214283 Audit + PBMC Deconvolution)",
        status="PARTIAL_METADATA_AND_PBMC_DECOMP",
        datasets_used=["GSE214283", "GSE251872"],
        primary_metric={
            "GSE214283_n_samples": int(len(m214)),
            "GSE214283_n_donors": n_donors,
            "GSE214283_n_cases": n_cases,
            "GSE214283_n_controls": n_ctrls,
            "GSE214283_batch_confounding_p": float(p_batch),
            "GSE214283_sex_balance_p": float(p_sex),
            "GSE251872_PBMC_MitoTransl_adj_cell_platelet_beta": float(ols_p.beta[1]),
            "GSE251872_PBMC_MitoTransl_adj_p": float(ols_p.p_value[1]),
        },
        bot_miss=["bot_MISS[ARCHIVE_NOT_DOWNLOADED]"],
        notes="Full 116-sample GSE214283 design & chromium_batch confounding audited; multi-GB single-cell RAW.tar typed bot_MISS[ARCHIVE_NOT_DOWNLOADED]. PBMC cell-composition & platelet sensitivity evaluated on NIH ME/CFS GSE251872.",
    )
    write_strict_json(out / "104DvE_summary.json", summary)
    print(f"[104DvE] GSE214283: {n_cases} cases vs {n_ctrls} ctrls ({len(m214)} samples), batch p={p_batch:.4f} | PBMC adj MitoTransl beta={ols_p.beta[1]:.3f} (p={ols_p.p_value[1]:.4f})")
    return summary


def main() -> None:
    print("=== Running Suite 104D Track I (104DvA - 104DvE) ===")
    run_104dva()
    run_104dvb()
    run_104dvc()
    run_104dvd()
    run_104dve()
    print("=== Track I COMPLETE ===")


if __name__ == "__main__":
    main()
