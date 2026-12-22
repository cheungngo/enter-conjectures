"""Study 091JvR — Frozen Cross-Species and Cross-Assay Generalization (Zero-Refit Anti-Leakage Firewall)."""
from __future__ import annotations

import csv
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .config import FROZEN_24_MODULES, get_results_dir
from .provenance import make_study_envelope, write_strict_json


def run_091jvr() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvR"
    res_dir.mkdir(parents=True, exist_ok=True)

    # Load frozen 24-module Z-score vectors from 091JvC (rodent) and 091JvP (human iPSC) — ZERO refitting!
    v0c_df = pd.read_csv(get_results_dir() / "091JvC" / "091JvC_frozen_24module_matrix.csv")
    v0p_df = pd.read_csv(get_results_dir() / "091JvP" / "091JvP_human_ipsc_24module_scores.csv")

    vectors: dict[str, dict[str, float]] = {}
    covs: dict[str, float] = {}
    for cohort, grp in v0c_df.groupby("cohort"):
        d = {}
        cs = []
        for _, r in grp.iterrows():
            try:
                d[str(r["module_id"])] = float(r["z_score"])
                cs.append(float(r["coverage"]))
            except ValueError:
                pass
        vectors[str(cohort)] = d
        covs[str(cohort)] = float(np.mean(cs)) if cs else 0.0

    ipsc_d = {}
    ipsc_cs = []
    for _, r in v0p_df.iterrows():
        try:
            ipsc_d[str(r["module_id"])] = float(r["z_score"])
            ipsc_cs.append(float(r["coverage"]))
        except ValueError:
            pass
    vectors["Schmidt_2025_PSI_human_iPSC"] = ipsc_d
    covs["Schmidt_2025_PSI_human_iPSC"] = float(np.mean(ipsc_cs)) if ipsc_cs else 0.0

    # Prespecified discovery -> external evaluation pairs (Section 9, 091JvR)
    eval_pairs = [
        ("GSE286904_DOI_mouse_ribo", "GSE286904_PSI_mouse_ribo", "Cross-compound (same assay/species)"),
        ("GSE285605_PSI_Dark_mouse_VC", "GSE284065_PSI_rat_mPFC", "Cross-species exact-compound (Mouse->Rat PSI)"),
        ("GSE285605_PSI_Dark_mouse_VC", "GSE235175_PSI_rat_PFC", "Cross-species exact-compound (Mouse->Rat PSI)"),
        ("GSE179379_LSD_rat_mPFC", "GSE326966_LSD_mouse_cortical", "Cross-species & in-vivo->culture (Rat->Mouse LSD)"),
        ("GSE284065_PSI_rat_mPFC", "Schmidt_2025_PSI_human_iPSC", "Cross-species Rodent->Human iPSC (PSI/Psilocin)"),
        ("GSE285605_PSI_Dark_mouse_VC", "Schmidt_2025_PSI_human_iPSC", "Cross-species Mouse->Human iPSC (PSI/Psilocin)"),
        ("GSE286904_PSI_mouse_ribo", "Schmidt_2025_PSI_human_iPSC", "Cross-species & RiboRNA->TotalRNA (Mouse->Human iPSC)"),
    ]

    rows = []
    for disc, ext, axis in eval_pairs:
        if disc not in vectors or ext not in vectors:
            continue
        va, vb = vectors[disc], vectors[ext]
        cm = sorted(set(va.keys()) & set(vb.keys()))
        if len(cm) < 12:
            continue
        xa = np.asarray([va[m] for m in cm], dtype=float)
        xb = np.asarray([vb[m] for m in cm], dtype=float)
        rho, pv = stats.spearmanr(xa, xb)
        sign_agree = float(np.mean(np.sign(xa) == np.sign(xb)))
        rows.append({
            "discovery": disc,
            "external_validation": ext,
            "generalization_axis": axis,
            "n_modules": len(cm),
            "discovery_mean_coverage": round(covs.get(disc, 0.0), 4),
            "external_mean_coverage": round(covs.get(ext, 0.0), 4),
            "spearman_rho": round(float(rho), 4),
            "p_value": float(pv),
            "sign_concordance": round(sign_agree, 4),
            "replicated_pos_p05": bool(rho > 0 and pv < 0.05),
        })

    out_csv = res_dir / "091JvR_zero_refit_generalization.csv"
    if rows:
        with out_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    n_rep = sum(1 for r in rows if r["replicated_pos_p05"])
    mean_cov = float(np.mean([r["external_mean_coverage"] for r in rows])) if rows else 0.0

    summary = {
        "anti_leakage_firewall_active": True,
        "n_transfer_axes_evaluated": len(rows),
        "n_positive_replicated_p05": n_rep,
        "mean_ortholog_module_coverage": round(mean_cov, 4),
        "transfer_matrix": rows,
        "claim_H35_status": "SUPPORTED_CONTEXT_SPECIFIC" if n_rep >= 1 else "NOT_SUPPORTED",
        "claim_H36_status": "SUPPORTED_CONTEXT_SPECIFIC" if (n_rep >= 1 and mean_cov >= 0.75) else "NOT_SUPPORTED",
    }

    env = make_study_envelope(
        study_id="091JvR",
        title="Frozen Cross-Species and Cross-Assay Generalization",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[{"source": "091JvC_and_091JvP_frozen_24module_vectors", "n_axes": len(rows)}],
        outputs=[
            "results/091J/091JvR/091JvR_results.json",
            "results/091J/091JvR/091JvR_zero_refit_generalization.csv",
        ],
        bot_miss_entries=[],
        enter_genomics_methods=["zero_refit_frozen_signature_transfer", "anti_leakage_firewall"],
        mechanistic_ceiling="Principal endpoint is cross-study reproducibility of frozen molecular associations, not prediction of human clinical treatment response.",
    )
    write_strict_json(res_dir / "091JvR_results.json", env)
    return env
