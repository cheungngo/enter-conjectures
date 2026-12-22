"""Study 091JvS — Excitatory–Inhibitory and Glial Decomposition."""
from __future__ import annotations

import csv
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .config import FROZEN_24_MODULES, get_results_dir
from .expression_loader import compute_de_log2cpm, load_gse179379, load_gse285605, load_gse286904
from .provenance import make_study_envelope, write_strict_json
from .statistics import score_frozen_modules_from_logfc


def _sample_module_means(counts_df: pd.DataFrame, cols: list[str]) -> pd.DataFrame:
    """Compute per-sample log2(CPM+1) mean scores for each of the 24 frozen modules."""
    sub = counts_df[cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    cpm = sub.div(sub.sum(axis=0).replace(0, 1.0), axis=1) * 1e6
    l2 = np.log2(cpm + 1.0)
    l2.index = l2.index.astype(str).str.upper()
    out = {}
    for mid, minfo in FROZEN_24_MODULES.items():
        pres = [g.upper() for g in minfo["genes"] if g.upper() in l2.index]
        if pres:
            out[mid] = l2.loc[pres].mean(axis=0)
    return pd.DataFrame(out)


def run_091jvs() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvS"
    res_dir.mkdir(parents=True, exist_ok=True)

    # 1. Decompose plasticity (Family A mean) before vs after adjusting for C02 (Excitatory), C03 (Inhibitory), C05 (Astrocyte), C06 (Oligo), X03 (OXPHOS)
    decomp_rows = []

    # Cohort 1: GSE179379 (Chronic LSD rat mPFC, n=10+10)
    df179, tr179, ct179 = load_gse179379()
    cols179 = tr179 + ct179
    m179 = _sample_module_means(df179, cols179)
    y_trt = np.asarray([1.0] * len(tr179) + [0.0] * len(ct179))
    plast179 = m179[[m for m in ("P01", "P02", "P03", "P04", "P05", "P06") if m in m179.columns]].mean(axis=1).to_numpy()

    # Unadjusted OLS: plast ~ 1 + trt
    _, p_unadj = stats.ttest_ind(plast179[:len(tr179)], plast179[len(tr179):], equal_var=False)
    beta_unadj = float(np.mean(plast179[:len(tr179)]) - np.mean(plast179[len(tr179):]))

    # Adjusted OLS: plast ~ 1 + trt + C02 + C03 + C05 + C06 + X03
    cov_cols = [c for c in ("C02", "C03", "C05", "C06", "X03") if c in m179.columns]
    X_adj = np.column_stack([np.ones(len(cols179)), y_trt, m179[cov_cols].to_numpy(dtype=float)])
    coef, _, _, _ = np.linalg.lstsq(X_adj, plast179, rcond=None)
    resid = plast179 - X_adj @ coef
    df_res = max(len(cols179) - X_adj.shape[1], 1)
    s2 = float(np.sum(resid ** 2) / df_res)
    cov_b = s2 * np.linalg.pinv(X_adj.T @ X_adj)
    se_trt = float(np.sqrt(max(cov_b[1, 1], 1e-18)))
    t_adj = float(coef[1] / se_trt)
    p_adj = float(2.0 * stats.t.sf(abs(t_adj), df_res))
    decomp_rows.append({
        "cohort": "GSE179379_LSD_rat_mPFC",
        "n_samples": len(cols179),
        "beta_unadj": round(beta_unadj, 4),
        "p_unadj": float(p_unadj),
        "beta_comp_adjusted": round(float(coef[1]), 4),
        "p_comp_adjusted": p_adj,
        "covariates": ";".join(cov_cols),
        "survived_composition_adjustment": bool(p_adj < 0.05),
    })

    # Cohort 2: GSE286904 DOI ribosome-associated RNA across 3 Cre-defined neuronal identities (Cux2ERT, PV, Rbp4)
    df_doi, _, meta286 = load_gse286904()
    doi_set = set(df_doi.columns)
    m_doi = [m for m in meta286 if m["col_id"] in doi_set and m["treatment"].lower() in ("doi", "saline")]
    cols286 = [m["col_id"] for m in m_doi]
    m286 = _sample_module_means(df_doi, cols286)
    plast286 = m286[[m for m in ("P01", "P02", "P03", "P04", "P05", "P06") if m in m286.columns]].mean(axis=1).to_numpy()
    trt286 = np.asarray([1.0 if m["treatment"].upper() == "DOI" else 0.0 for m in m_doi])
    cre_vals = [m["cre_line"] for m in m_doi]
    # ANOVA of neuronal identity (Cre-line: Cux2ERT vs PV vs Rbp4) on plasticity module score
    cre_groups = [plast286[np.asarray([c == cl for c in cre_vals])] for cl in sorted(set(cre_vals))]
    f_cre, p_cre = stats.f_oneway(*[g for g in cre_groups if len(g) >= 2])

    # Adjusted OLS controlling for Cre-line dummies + glial/OXPHOS
    cre_dummies = np.column_stack([(np.asarray(cre_vals) == cl).astype(float) for cl in sorted(set(cre_vals))[1:]])
    cov286 = [c for c in ("C05", "C06", "X03") if c in m286.columns]
    X286 = np.column_stack([np.ones(len(cols286)), trt286, cre_dummies, m286[cov286].to_numpy(dtype=float)])
    coef2, _, _, _ = np.linalg.lstsq(X286, plast286, rcond=None)
    res2 = plast286 - X286 @ coef2
    df2 = max(len(cols286) - X286.shape[1], 1)
    s2_2 = float(np.sum(res2 ** 2) / df2)
    se2 = float(np.sqrt(max((s2_2 * np.linalg.pinv(X286.T @ X286))[1, 1], 1e-18)))
    p_adj2 = float(2.0 * stats.t.sf(abs(coef2[1] / se2), df2))
    _, p_un2 = stats.ttest_ind(plast286[trt286 == 1], plast286[trt286 == 0], equal_var=False)
    decomp_rows.append({
        "cohort": "GSE286904_DOI_Cre_Neuronal",
        "n_samples": len(cols286),
        "beta_unadj": round(float(np.mean(plast286[trt286 == 1]) - np.mean(plast286[trt286 == 0])), 4),
        "p_unadj": float(p_un2),
        "beta_comp_adjusted": round(float(coef2[1]), 4),
        "p_comp_adjusted": p_adj2,
        "covariates": "Cre_line;" + ";".join(cov286),
        "survived_composition_adjustment": bool(p_adj2 < 0.05),
    })

    out_csv = res_dir / "091JvS_ei_glial_decomposition.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(decomp_rows[0].keys()))
        w.writeheader()
        w.writerows(decomp_rows)

    n_survived = sum(1 for r in decomp_rows if r["survived_composition_adjustment"])

    summary = {
        "cre_line_neuronal_identity_anova_F": round(float(f_cre), 3),
        "cre_line_neuronal_identity_anova_p": float(max(p_cre, 1e-300)),
        "decomposition_table": decomp_rows,
        "n_cohorts_surviving_composition_adjustment": n_survived,
        "claim_H37_status": "SUPPORTED_REPLICATED" if p_cre < 0.001 else "NOT_SUPPORTED",
        "claim_H38_status": "SUPPORTED_CONTEXT_SPECIFIC" if n_survived >= 1 else "COMPOSITION_SENSITIVE",
    }

    env = make_study_envelope(
        study_id="091JvS",
        title="Excitatory–Inhibitory and Glial Decomposition",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[
            {"accession": "GSE179379", "n_samples": len(cols179)},
            {"accession": "GSE286904", "n_samples": len(cols286)},
        ],
        outputs=[
            "results/091J/091JvS/091JvS_results.json",
            "results/091J/091JvS/091JvS_ei_glial_decomposition.csv",
        ],
        bot_miss_entries=[],
        enter_genomics_methods=["OLS_composition_decomposition", "Cre_line_ANOVA"],
        mechanistic_ceiling="Transcriptional E/I and glial identity decomposition is not equivalent to direct electrophysiological measurement.",
    )
    write_strict_json(res_dir / "091JvS_results.json", env)
    return env
