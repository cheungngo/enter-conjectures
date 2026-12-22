"""Study 091JvT — Immediate-Early Gene Independence and Sensory-Context Specificity (GSE285605 + GSE235175)."""
from __future__ import annotations

import csv
from typing import Any

import numpy as np
from scipy import stats

from .config import FROZEN_24_MODULES, get_results_dir
from .expression_loader import compute_de_log2cpm, load_gse235175, load_gse285605
from .provenance import make_study_envelope, write_strict_json
from .statistics import score_frozen_modules_from_logfc


def run_091jvt() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvT"
    res_dir.mkdir(parents=True, exist_ok=True)

    # 1. GSE285605: 2x2 Psilocybin x Light sensory stimulation factorial in mouse visual cortex
    df285, g285, _ = load_gse285605()
    pbs_d = g285.get("PBS-Dark", [])
    psi_d = g285.get("Psi-Dark", [])
    pbs_l = g285.get("PBS-Light", [])
    psi_l = g285.get("Psi-Light", [])

    contrasts_285 = {}
    ieg_genes = {g.upper() for g in FROZEN_24_MODULES["X01"]["genes"]}
    non_ieg_modules = {k: v for k, v in FROZEN_24_MODULES.items() if k != "X01"}

    for label, tr, ct in [
        ("Light_only__PBS_Light_vs_PBS_Dark", pbs_l, pbs_d),
        ("Psilocybin_Dark__Psi_Dark_vs_PBS_Dark", psi_d, pbs_d),
        ("Psilocybin_Light__Psi_Light_vs_PBS_Light", psi_l, pbs_l),
        ("Combined__Psi_Light_vs_PBS_Dark", psi_l, pbs_d),
    ]:
        if len(tr) >= 2 and len(ct) >= 2:
            de = compute_de_log2cpm(df285, tr, ct)
            lfc = dict(zip(de["gene"], de["log2FC"]))
            ms_full = score_frozen_modules_from_logfc(lfc, FROZEN_24_MODULES)
            # IEG-excluded transcriptome
            lfc_no_ieg = {k: v for k, v in lfc.items() if k.upper() not in ieg_genes}
            ms_no_ieg = score_frozen_modules_from_logfc(lfc_no_ieg, non_ieg_modules)
            n_non_ieg_fdr = sum(1 for r in ms_no_ieg.values() if isinstance(r["q_value"], (int, float)) and r["q_value"] < 0.05)
            contrasts_285[label] = {
                "n_treat": len(tr), "n_ctrl": len(ct),
                "n_genes_fdr05": int((de["padj"] < 0.05).sum()),
                "X01_IEG_z": ms_full["X01"]["z_score"],
                "X01_IEG_q": ms_full["X01"]["q_value"],
                "P01_LTP_z_noIEG": ms_no_ieg["P01"]["z_score"],
                "n_non_IEG_modules_fdr05": n_non_ieg_fdr,
            }

    # 2. GSE235175: Rat PFC Psilocybin vs Ketanserin + Psilocybin (5-HT2A pharmacological specificity)
    df235, g235 = load_gse235175()
    ket_audit = {}
    veh = g235.get("vehicle, vehicle", [])
    for k, cols in sorted(g235.items()):
        if k == "vehicle, vehicle" or len(cols) < 2 or len(veh) < 2:
            continue
        de = compute_de_log2cpm(df235, cols, veh)
        lfc = dict(zip(de["gene"], de["log2FC"]))
        ms = score_frozen_modules_from_logfc(lfc, FROZEN_24_MODULES)
        ket_audit[k] = {
            "n_treat": len(cols), "n_ctrl": len(veh),
            "n_genes_fdr05": int((de["padj"] < 0.05).sum()),
            "X01_IEG_z": ms["X01"]["z_score"],
            "X01_IEG_q": ms["X01"]["q_value"],
            "X02_GC_z": ms["X02"]["z_score"],
            "P01_LTP_z": ms["P01"]["z_score"],
        }

    # Write CSV summary
    rows = [{"dataset": "GSE285605", "contrast": k, **v} for k, v in contrasts_285.items()]
    out_csv = res_dir / "091JvT_sensory_and_ieg_specificity.csv"
    if rows:
        with out_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    light_ieg = contrasts_285.get("Light_only__PBS_Light_vs_PBS_Dark", {}).get("X01_IEG_z", 0.0)
    psi_dark_non_ieg = contrasts_285.get("Psilocybin_Dark__Psi_Dark_vs_PBS_Dark", {}).get("n_non_IEG_modules_fdr05", 0)
    light_fdr_genes = contrasts_285.get("Light_only__PBS_Light_vs_PBS_Dark", {}).get("n_genes_fdr05", 0)
    psi_dark_fdr_genes = contrasts_285.get("Psilocybin_Dark__Psi_Dark_vs_PBS_Dark", {}).get("n_genes_fdr05", 0)

    summary = {
        "gse285605_factorial_groups": {k: len(v) for k, v in g285.items()},
        "gse285605_factorial_contrasts": contrasts_285,
        "gse235175_ketanserin_blockade_contrasts": ket_audit,
        "sensory_light_vs_psilocybin_dark_fdr_genes": {"Light_only": light_fdr_genes, "Psi_Dark": psi_dark_fdr_genes},
        "classification": (
            "SENSORY_CONTEXT_SENSITIVE" if (isinstance(light_ieg, (int, float)) and abs(light_ieg) > 2.0)
            else "IEG_INDEPENDENT_ASSOCIATION" if psi_dark_non_ieg > 0
            else "INCONCLUSIVE"
        ),
        "claim_H39_status": "SUPPORTED_CONTEXT_SPECIFIC" if psi_dark_non_ieg > 0 else "IEG_DEPENDENT",
        "claim_H40_status": "SUPPORTED_REPLICATED" if (light_fdr_genes > psi_dark_fdr_genes or (isinstance(light_ieg, (int, float)) and abs(light_ieg) > 2.0)) else "NOT_SUPPORTED",
    }

    env = make_study_envelope(
        study_id="091JvT",
        title="Immediate-Early Gene Independence and Sensory-Context Specificity",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[
            {"accession": "GSE285605", "design": "2x2_Psilocybin_x_Light"},
            {"accession": "GSE235175", "design": "Psilocybin_x_Ketanserin"},
        ],
        outputs=[
            "results/091J/091JvT/091JvT_results.json",
            "results/091J/091JvT/091JvT_sensory_and_ieg_specificity.csv",
        ],
        bot_miss_entries=[],
        enter_genomics_methods=["2x2_factorial_sensory_deconfounding", "IEG_exclusion_audit"],
        mechanistic_ceiling="Retrospective specificity audit separating immediate-early activity and visual sensory stimulation from persistent compound effects.",
    )
    write_strict_json(res_dir / "091JvT_results.json", env)
    return env
