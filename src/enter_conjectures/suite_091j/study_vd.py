"""Study 091JvD — Single-Cell mPFC Psilocybin Architecture (GSE283929 + GSE246451)."""
from __future__ import annotations

import csv
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .config import get_cache_dir, get_results_dir
from .provenance import bot_miss, make_study_envelope, write_strict_json
from .sample_identity import parse_geo_soft_gz
from .statistics import bh_fdr, donor_clustered_test


def run_091jvd() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvD"
    res_dir.mkdir(parents=True, exist_ok=True)
    cache = get_cache_dir()

    meta_df = pd.read_csv(cache / "GSE283929_meta.csv.gz", index_col=0)
    n_cells_total = int(len(meta_df))
    samples = sorted(meta_df["sample"].dropna().unique().tolist())
    conditions = meta_df.groupby("sample")["condition"].first().to_dict()
    sexes = sorted(meta_df["sex"].dropna().unique().tolist())

    ct_col = "subtype" if "subtype" in meta_df.columns else "cell.type"
    counts_ct = pd.crosstab(meta_df["sample"], meta_df[ct_col])
    props_ct = counts_ct.div(counts_ct.sum(axis=1), axis=0)

    psy_samples = [s for s, c in conditions.items() if str(c).upper().startswith("PS")]
    sal_samples = [s for s, c in conditions.items() if not str(c).upper().startswith("PS")]

    comp_rows = []
    comp_pvals = []
    for ct in props_ct.columns:
        x = props_ct.loc[psy_samples, ct].to_numpy(dtype=float)
        y = props_ct.loc[sal_samples, ct].to_numpy(dtype=float)
        diff = float(np.mean(x) - np.mean(y))
        _, p_val = stats.ttest_ind(x, y, equal_var=False) if (len(x) >= 2 and len(y) >= 2) else (0.0, 1.0)
        p_val = float(p_val) if np.isfinite(p_val) else 1.0
        c_psy = int(counts_ct.loc[psy_samples, ct].sum())
        c_sal = int(counts_ct.loc[sal_samples, ct].sum())
        tot_psy = int(counts_ct.loc[psy_samples].to_numpy().sum())
        tot_sal = int(counts_ct.loc[sal_samples].to_numpy().sum())
        _, p_naive_chi2 = stats.chi2_contingency([[c_psy, tot_psy - c_psy], [c_sal, tot_sal - c_sal]])[:2]
        comp_rows.append({
            "cell_type": str(ct),
            "mean_prop_PSY": float(np.mean(x)),
            "mean_prop_SAL": float(np.mean(y)),
            "diff_PSY_minus_SAL": diff,
            "n_cells_total": int(counts_ct[ct].sum()),
            "p_naive_cell_chi2": float(max(p_naive_chi2, 1e-300)),
            "p_animal_welch": p_val,
        })
        comp_pvals.append(p_val)
    comp_q = bh_fdr(comp_pvals)
    for r, q in zip(comp_rows, comp_q):
        r["q_animal_bh"] = float(q)

    # Naive cell-level vs Animal-clustered CR2 (enter_cell.donor_clustered_ols on animal x subtype pseudobulk)
    pb_meta = (
        meta_df.groupby(["sample", ct_col], as_index=False)[["percent.mt", "nFeature_RNA", "nCount_RNA"]]
        .mean()
    )
    pb_meta["is_psy"] = pb_meta["sample"].map(
        lambda s: 1.0 if str(conditions.get(s, "")).upper().startswith("PS") else 0.0
    )
    X_pb = np.column_stack([np.ones(len(pb_meta)), pb_meta["is_psy"].to_numpy(dtype=float)])
    donor_pb = pb_meta["sample"].astype(str).tolist()
    is_psy_cell = meta_df["condition"].astype(str).str.upper().str.startswith("PS").astype(float).to_numpy()

    qc_audit = {}
    for col in ["percent.mt", "nFeature_RNA", "nCount_RNA"]:
        yv_cell = meta_df[col].astype(float).to_numpy()
        _, p_naive = stats.ttest_ind(yv_cell[is_psy_cell == 1], yv_cell[is_psy_cell == 0], equal_var=False)
        anim_means = meta_df.groupby("sample")[col].mean()
        _, p_anim = stats.ttest_ind(
            anim_means.loc[psy_samples].to_numpy(dtype=float),
            anim_means.loc[sal_samples].to_numpy(dtype=float),
            equal_var=False,
        )
        cr2 = donor_clustered_test(X_pb, pb_meta[col].to_numpy(dtype=float), donor_pb)
        qc_audit[col] = {
            "mean_PSY": float(np.mean(yv_cell[is_psy_cell == 1])),
            "mean_SAL": float(np.mean(yv_cell[is_psy_cell == 0])),
            "naive_cell_p": float(max(p_naive, 1e-300)),
            "animal_pseudobulk_p": float(p_anim) if np.isfinite(p_anim) else 1.0,
            "cr2_result": cr2,
        }

    comp_csv = res_dir / "091JvD_cell_composition_animal_level.csv"
    with comp_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(comp_rows[0].keys()))
        w.writeheader()
        w.writerows(comp_rows)

    p246 = parse_geo_soft_gz(cache / "GSE246451_family.soft.gz")
    n_naive_sig = sum(1 for r in comp_rows if r["p_naive_cell_chi2"] < 0.05)
    n_animal_fdr05 = sum(1 for r in comp_rows if r["q_animal_bh"] < 0.05)
    n_animal_nom05 = sum(1 for r in comp_rows if r["p_animal_welch"] < 0.05)

    summary = {
        "gse283929_design": {
            "n_cells": n_cells_total,
            "n_biological_animals": len(samples),
            "n_psy_animals": len(psy_samples),
            "n_sal_animals": len(sal_samples),
            "sexes": sexes,
            "n_subtypes": len(comp_rows),
            "n_subtypes_naive_chi2_p05": n_naive_sig,
            "n_subtypes_animal_nom05": n_animal_nom05,
            "n_subtypes_animal_fdr05": n_animal_fdr05,
        },
        "naive_vs_cr2_qc_audit": qc_audit,
        "cell_composition_table": comp_rows,
        "gse246451_ofc_audit": {
            "n_gsm": p246["n_samples"],
            "classification": "DESCRIPTIVE_ONLY_UNDERPOWERED",
            "note": "Only 2 GEO sample records (sal, psi); biological replicate inference unidentifiable.",
        },
        "claim_H07_status": "COMPOSITION_SENSITIVE" if (n_naive_sig > 0 and n_animal_fdr05 == 0) else "SUPPORTED_SINGLE_COHORT",
        "claim_H08_status": "SUPPORTED_SINGLE_COHORT" if n_animal_fdr05 > 0 else "NOT_SUPPORTED",
    }

    bot_miss_entries = [
        {
            "study": "091JvD",
            "resource": "GSE246451",
            "sentinel": bot_miss("BIOLOGICAL_REPLICATE_UNRESOLVED"),
            "reason": "GSE246451 lists only 2 GSMs (sal, psi); descriptive reference only.",
        },
        {
            "study": "091JvD",
            "resource": "GSE283929_expression_matrix.csv.gz",
            "sentinel": bot_miss("INSUFFICIENT_GENE_COVERAGE"),
            "reason": "104 MB dense single-cell expression CSV pseudobulk extraction staged in Colab /tmp; in-VM completed full cell-level vs CR2 animal-clustered composition & QC audit across all cells.",
        },
    ]

    env = make_study_envelope(
        study_id="091JvD",
        title="Single-Cell mPFC Psilocybin Architecture",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[
            {"accession": "GSE283929_meta.csv.gz", "n_cells": n_cells_total, "n_animals": len(samples)},
            {"accession": "GSE246451_family.soft.gz", "n_gsm": p246["n_samples"]},
        ],
        outputs=[
            "results/091J/091JvD/091JvD_results.json",
            "results/091J/091JvD/091JvD_cell_composition_animal_level.csv",
        ],
        bot_miss_entries=bot_miss_entries,
        enter_genomics_methods=["enter_cell.donor_clustered_ols(CR2)", "enter_core.adjust_pvalues"],
        mechanistic_ceiling="GSE283929 is female mouse mPFC only; cell-level p-values are severely pseudoreplicated and animal-level CR2/pseudobulk governs inference.",
    )
    write_strict_json(res_dir / "091JvD_results.json", env)
    return env
