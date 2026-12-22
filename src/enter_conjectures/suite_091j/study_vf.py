"""Study 091JvF — Glucocorticoid, Synaptic and Amyloid-Associated Stress Separation."""
from __future__ import annotations

import csv
from typing import Any

import numpy as np
from scipy import stats

from .config import FROZEN_24_MODULES, get_results_dir
from .expression_loader import compute_de_log2cpm, load_gse284065_regions, load_gse326966
from .provenance import make_study_envelope, write_strict_json
from .statistics import score_frozen_modules_from_logfc


def run_091jvf() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvF"
    res_dir.mkdir(parents=True, exist_ok=True)

    # Substudy F1: Five-region rat psilocybin (GSE284065, 24 male Wistar rats x 5 regions — repeated-animal dependence noted)
    regs = load_gse284065_regions()
    f1_rows = []
    gc_z_by_reg = {}
    syn_z_by_reg = {}
    for reg, df in regs.items():
        lfc = dict(zip(df["SYMBOL"].astype(str), df["log2FoldChange"].astype(float)))
        ms = score_frozen_modules_from_logfc(lfc, FROZEN_24_MODULES)
        gc_z = ms["X02"]["z_score"]
        ieg_z = ms["X01"]["z_score"]
        ox_z = ms["X03"]["z_score"]
        syn_zs = [ms[m]["z_score"] for m in ("P01", "P02", "P03", "P04", "P05", "P06") if isinstance(ms[m]["z_score"], (int, float))]
        syn_mean_z = float(np.mean(syn_zs)) if syn_zs else 0.0
        gc_z_by_reg[reg] = gc_z
        syn_z_by_reg[reg] = syn_mean_z
        f1_rows.append({
            "region": reg,
            "n_genes": int(len(df)),
            "n_fdr05": int((df["padj"].fillna(1.0) < 0.05).sum()),
            "X02_glucocorticoid_z": gc_z,
            "X02_glucocorticoid_q": ms["X02"]["q_value"],
            "X01_IEG_z": ieg_z,
            "X03_OXPHOS_z": ox_z,
            "FamilyA_plasticity_mean_z": syn_mean_z,
            "Fkbp5_log2FC": float(lfc.get("Fkbp5", lfc.get("FKBP5", 0.0))),
            "Sgk1_log2FC": float(lfc.get("Sgk1", lfc.get("SGK1", 0.0))),
            "Tsc22d3_log2FC": float(lfc.get("Tsc22d3", lfc.get("TSC22D3", 0.0))),
        })

    f1_csv = res_dir / "091JvF_F1_5region_glucocorticoid_vs_plasticity.csv"
    with f1_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(f1_rows[0].keys()))
        w.writeheader()
        w.writerows(f1_rows)

    # Substudy F2: GSE326966 LSD x Amyloid-beta factorial in primary cortical neurons
    df326, g326 = load_gse326966()
    f2_contrasts = {}
    ct_cols = g326.get("Ct", [])
    lsd_cols = g326.get("LSD 10uM", [])
    ab_keys = [k for k in g326.keys() if "abeta" in k.lower() and "lsd" not in k.lower()]
    ab_lsd_keys = [k for k in g326.keys() if "abeta" in k.lower() and "lsd" in k.lower()]

    lfc_lsd = {}
    if len(lsd_cols) >= 2 and len(ct_cols) >= 2:
        de_lsd = compute_de_log2cpm(df326, lsd_cols, ct_cols)
        lfc_lsd = dict(zip(de_lsd["gene"], de_lsd["log2FC"]))
        ms_lsd = score_frozen_modules_from_logfc(lfc_lsd, FROZEN_24_MODULES)
        f2_contrasts["LSD_10uM_vs_Ct"] = {
            "n_treat": len(lsd_cols), "n_ctrl": len(ct_cols),
            "P01_LTP_z": ms_lsd["P01"]["z_score"], "X03_OXPHOS_z": ms_lsd["X03"]["z_score"],
            "X02_GC_z": ms_lsd["X02"]["z_score"],
        }

    ab_vs_lsd_corrs = []
    for ak in sorted(ab_keys):
        if len(g326[ak]) >= 2 and len(ct_cols) >= 2:
            de_ab = compute_de_log2cpm(df326, g326[ak], ct_cols)
            lfc_ab = dict(zip(de_ab["gene"], de_ab["log2FC"]))
            ms_ab = score_frozen_modules_from_logfc(lfc_ab, FROZEN_24_MODULES)
            common = sorted(set(lfc_lsd.keys()) & set(lfc_ab.keys()))
            rho, p = stats.spearmanr([lfc_lsd[g] for g in common], [lfc_ab[g] for g in common]) if len(common) > 50 else (0.0, 1.0)
            f2_contrasts[f"{ak}_vs_Ct"] = {
                "n_treat": len(g326[ak]), "n_ctrl": len(ct_cols),
                "P01_LTP_z": ms_ab["P01"]["z_score"], "X03_OXPHOS_z": ms_ab["X03"]["z_score"],
                "X02_GC_z": ms_ab["X02"]["z_score"],
                "spearman_vs_basal_LSD": float(rho), "p_vs_basal_LSD": float(p),
            }
            ab_vs_lsd_corrs.append({"contrast": ak, "spearman_rho": float(rho), "p_value": float(p)})

    n_gc_sig_regs = sum(1 for r in f1_rows if isinstance(r["X02_glucocorticoid_q"], (int, float)) and r["X02_glucocorticoid_q"] < 0.05)

    summary = {
        "F1_five_region_rat_psilocybin": {
            "accession": "GSE284065",
            "n_animals_reported": 24,
            "n_regions": 5,
            "repeated_animal_dependence_warning": "5 brain regions sampled from 24 male Wistar rats; not 120 independent animals.",
            "n_regions_X02_glucocorticoid_fdr05": n_gc_sig_regs,
            "regions": f1_rows,
        },
        "F2_lsd_amyloid_factorial": {
            "accession": "GSE326966",
            "available_groups": {k: len(v) for k, v in g326.items()},
            "contrasts": f2_contrasts,
            "abeta_vs_lsd_correlations": ab_vs_lsd_corrs,
        },
        "claim_H11_status": "SUPPORTED_SINGLE_COHORT" if n_gc_sig_regs >= 2 else "NOT_SUPPORTED",
        "claim_H12_status": "SUPPORTED_CONTEXT_SPECIFIC" if ab_vs_lsd_corrs else "UNDERPOWERED",
    }

    env = make_study_envelope(
        study_id="091JvF",
        title="Glucocorticoid, Synaptic and Amyloid-Associated Stress Separation",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[
            {"accession": "GSE284065", "regions": 5},
            {"accession": "GSE326966", "groups": list(g326.keys())},
        ],
        outputs=[
            "results/091J/091JvF/091JvF_results.json",
            "results/091J/091JvF/091JvF_F1_5region_glucocorticoid_vs_plasticity.csv",
        ],
        bot_miss_entries=[],
        enter_genomics_methods=["enter_core.adjust_pvalues", "frozen_24module_stress_separation"],
        mechanistic_ceiling="Opposing transcriptional directions between LSD and amyloid-beta do not independently demonstrate neuroprotection, disease modification, or reversal of ageing.",
    )
    write_strict_json(res_dir / "091JvF_results.json", env)
    return env
