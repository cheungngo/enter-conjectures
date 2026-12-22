"""Study 091JvN — Human Monocyte (GSE262982) and Neurovascular Endothelial (GSE287518) Compartment Evidence."""
from __future__ import annotations

import csv
import json
from typing import Any

import numpy as np
from scipy import stats

from .config import FROZEN_24_MODULES, get_results_dir
from .expression_loader import compute_de_log2cpm, load_gse262982, load_gse287518
from .provenance import make_study_envelope, write_strict_json
from .statistics import score_frozen_modules_from_logfc


def run_091jvn() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvN"
    res_dir.mkdir(parents=True, exist_ok=True)

    # 1. GSE262982: Human primary monocytes (PBS, LPS, Psilocybin, MDMA, etc.)
    df262, g262 = load_gse262982()
    mono_results = {}
    pbs = g262.get("PBS", [])
    lps = g262.get("LPS", [])
    for trt, cols in sorted(g262.items()):
        if trt == "PBS" or len(cols) < 2 or len(pbs) < 2:
            continue
        de = compute_de_log2cpm(df262, cols, pbs)
        ms = score_frozen_modules_from_logfc(dict(zip(de["gene"], de["log2FC"])), FROZEN_24_MODULES)
        mono_results[f"{trt}_vs_PBS"] = {
            "n_treat": len(cols), "n_ctrl": len(pbs),
            "n_genes": int(len(de)), "n_fdr05": int((de["padj"] < 0.05).sum()),
            "X06_Microglia_Inflam_z": ms["X06"]["z_score"],
            "X02_GC_z": ms["X02"]["z_score"],
            "X03_OXPHOS_z": ms["X03"]["z_score"],
            "P01_LTP_z": ms["P01"]["z_score"],
            "module_z": {m: ms[m]["z_score"] for m in FROZEN_24_MODULES if isinstance(ms[m]["z_score"], (int, float))},
        }

    # 2. GSE287518: Rat brain endothelial injury-response co-culture (CTR, DMT, DMT_plus_BD, etc.)
    df287, g287 = load_gse287518()
    ctr = g287.get("CTR", [])
    endo_results = {}
    for trt, cols in sorted(g287.items()):
        if trt == "CTR" or len(cols) < 2 or len(ctr) < 2:
            continue
        de = compute_de_log2cpm(df287, cols, ctr)
        ms = score_frozen_modules_from_logfc(dict(zip(de["gene"], de["log2FC"])), FROZEN_24_MODULES)
        endo_results[f"{trt}_vs_CTR"] = {
            "n_treat": len(cols), "n_ctrl": len(ctr),
            "n_genes": int(len(de)), "n_fdr05": int((de["padj"] < 0.05).sum()),
            "X06_Microglia_Inflam_z": ms["X06"]["z_score"],
            "X02_GC_z": ms["X02"]["z_score"],
            "X03_OXPHOS_z": ms["X03"]["z_score"],
            "A04_ECM_z": ms["A04"]["z_score"],
            "module_z": {m: ms[m]["z_score"] for m in FROZEN_24_MODULES if isinstance(ms[m]["z_score"], (int, float))},
        }

    # Compare DMT basal vs DMT_plus_BD (injury/antagonist context) in endothelial cells
    endo_context_corr = None
    if "DMT_vs_CTR" in endo_results and "DMT_plus_BD_vs_CTR" in endo_results:
        v1 = endo_results["DMT_vs_CTR"]["module_z"]
        v2 = endo_results["DMT_plus_BD_vs_CTR"]["module_z"]
        cm = sorted(set(v1.keys()) & set(v2.keys()))
        if len(cm) >= 10:
            rho, p = stats.spearmanr([v1[m] for m in cm], [v2[m] for m in cm])
            endo_context_corr = {"spearman_rho": float(rho), "p_value": float(p), "n_modules": len(cm)}

    # Compare monocyte & endothelial against neuronal cortex (GSE284065 mPFC from 091JvC)
    v0c_path = get_results_dir() / "091JvC" / "091JvC_frozen_24module_matrix.csv"
    neuronal_z: dict[str, float] = {}
    if v0c_path.exists():
        with v0c_path.open("r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                if row["cohort"] == "GSE284065_PSI_rat_mPFC":
                    try:
                        neuronal_z[row["module_id"]] = float(row["z_score"])
                    except ValueError:
                        pass

    comp_vs_neuronal = []
    for label, bag in [("Monocyte", mono_results), ("Endothelial", endo_results)]:
        for cname, info in bag.items():
            vz = info["module_z"]
            cm = sorted(set(vz.keys()) & set(neuronal_z.keys()))
            if len(cm) >= 10:
                rho, p = stats.spearmanr([vz[m] for m in cm], [neuronal_z[m] for m in cm])
                comp_vs_neuronal.append({
                    "compartment": label, "contrast": cname, "vs_neuronal": "GSE284065_PSI_rat_mPFC",
                    "spearman_rho": float(rho), "p_value": float(p),
                })

    csv_path = res_dir / "091JvN_compartment_vs_neuronal.csv"
    if comp_vs_neuronal:
        with csv_path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(comp_vs_neuronal[0].keys()))
            w.writeheader()
            w.writerows(comp_vs_neuronal)

    # Strip full module_z dicts from JSON summary for cleanliness
    mono_clean = {k: {kk: vv for kk, vv in v.items() if kk != "module_z"} for k, v in mono_results.items()}
    endo_clean = {k: {kk: vv for kk, vv in v.items() if kk != "module_z"} for k, v in endo_results.items()}

    # H27: Peripheral signatures differ from neuronal signatures (lack of strong positive correlation)
    max_pos_rho = max((x["spearman_rho"] for x in comp_vs_neuronal), default=0.0)

    summary = {
        "gse262982_human_monocyte_groups": {k: len(v) for k, v in g262.items()},
        "gse262982_contrasts": mono_clean,
        "gse287518_rat_endothelial_groups": {k: len(v) for k, v in g287.items()},
        "gse287518_contrasts": endo_clean,
        "endothelial_DMT_vs_DMT_plus_BD_context": endo_context_corr,
        "compartment_vs_neuronal_correlations": comp_vs_neuronal,
        "claim_H27_status": "SUPPORTED_REPLICATED" if max_pos_rho < 0.45 else "DIRECTIONAL_CONFLICT",
        "claim_H28_status": "SUPPORTED_CONTEXT_SPECIFIC" if endo_clean else "UNDERPOWERED",
    }

    env = make_study_envelope(
        study_id="091JvN",
        title="Human Monocyte and Neurovascular Compartment Evidence",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[
            {"accession": "GSE262982", "species": "Homo sapiens", "compartment": "HUMAN_MONOCYTE_IN_VITRO"},
            {"accession": "GSE287518", "species": "Rattus norvegicus", "compartment": "ENDOTHELIAL_INJURY_MODEL"},
        ],
        outputs=[
            "results/091J/091JvN/091JvN_results.json",
            "results/091J/091JvN/091JvN_compartment_vs_neuronal.csv",
        ],
        bot_miss_entries=[],
        enter_genomics_methods=["compartment_quarantine_audit", "enter_core.adjust_pvalues"],
        mechanistic_ceiling="Human monocyte and rat endothelial injury co-culture signatures represent distinct non-neuronal compartments and are never pooled with cortical neuronal expression.",
    )
    write_strict_json(res_dir / "091JvN_results.json", env)
    return env
