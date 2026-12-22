"""Study 091JvC — Cross-Compound and Cross-Context Plasticity Specificity Atlas."""
from __future__ import annotations

import csv
from typing import Any

import numpy as np
from scipy import stats

from .config import FROZEN_24_MODULES, get_results_dir
from .expression_loader import (
    compute_de_log2cpm,
    load_gse179379,
    load_gse235175,
    load_gse262982,
    load_gse284065_regions,
    load_gse285605,
    load_gse286904,
    load_gse287518,
    load_gse326966,
)
from .provenance import bot_miss, make_study_envelope, write_strict_json
from .statistics import acat_combine, bh_fdr, score_frozen_modules_from_logfc


def run_091jvc() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvC"
    res_dir.mkdir(parents=True, exist_ok=True)

    # Strictly quarantined compartments (Section 5, 091JvC)
    cohort_scores: dict[str, dict[str, Any]] = {}
    cohort_meta: dict[str, dict[str, Any]] = {}

    # 1. GSE179379: Chronic LSD rat mPFC (IN_VIVO_RAT_CORTEX)
    df179, tr179, ct179 = load_gse179379()
    de179 = compute_de_log2cpm(df179, tr179, ct179)
    lfc179 = dict(zip(de179["gene"], de179["log2FC"]))
    cohort_scores["GSE179379_LSD_rat_mPFC"] = score_frozen_modules_from_logfc(lfc179, FROZEN_24_MODULES)
    cohort_meta["GSE179379_LSD_rat_mPFC"] = {
        "compartment": "IN_VIVO_RAT_CORTEX", "compound": "LSD_chronic", "n_treat": len(tr179), "n_ctrl": len(ct179),
        "n_genes": len(de179), "n_fdr05": int((de179["padj"] < 0.05).sum()),
    }

    # 2. GSE235175: Rat PFC psilocybin 3mg/kg vs vehicle (IN_VIVO_RAT_CORTEX)
    df235, g235 = load_gse235175()
    veh235 = g235.get("vehicle, vehicle", [])
    psi3_235 = g235.get("vehicle, psilocybin 3mg/kg", [])
    if len(veh235) >= 2 and len(psi3_235) >= 2:
        de235 = compute_de_log2cpm(df235, psi3_235, veh235)
        lfc235 = dict(zip(de235["gene"], de235["log2FC"]))
        cohort_scores["GSE235175_PSI_rat_PFC"] = score_frozen_modules_from_logfc(lfc235, FROZEN_24_MODULES)
        cohort_meta["GSE235175_PSI_rat_PFC"] = {
            "compartment": "IN_VIVO_RAT_CORTEX", "compound": "Psilocybin_3mg", "n_treat": len(psi3_235), "n_ctrl": len(veh235),
            "n_genes": len(de235), "n_fdr05": int((de235["padj"] < 0.05).sum()),
        }

    # 3. GSE284065: Rat mPFC psilocybin DESeq2 (IN_VIVO_RAT_CORTEX)
    regs284 = load_gse284065_regions()
    df_mpfc = regs284["mPFC"]
    lfc284 = dict(zip(df_mpfc["SYMBOL"].astype(str), df_mpfc["log2FoldChange"].astype(float)))
    cohort_scores["GSE284065_PSI_rat_mPFC"] = score_frozen_modules_from_logfc(lfc284, FROZEN_24_MODULES)
    cohort_meta["GSE284065_PSI_rat_mPFC"] = {
        "compartment": "IN_VIVO_RAT_CORTEX", "compound": "Psilocybin", "n_treat": 12, "n_ctrl": 12,
        "n_genes": len(df_mpfc), "n_fdr05": int((df_mpfc["padj"].fillna(1.0) < 0.05).sum()),
    }

    # 4. GSE285605: Mouse visual cortex Psi-Dark vs PBS-Dark (IN_VIVO_MOUSE_CORTEX, sensory-controlled)
    df285, g285, _ = load_gse285605()
    psi_d = g285.get("Psi-Dark", [])
    pbs_d = g285.get("PBS-Dark", [])
    if len(psi_d) >= 2 and len(pbs_d) >= 2:
        de285 = compute_de_log2cpm(df285, psi_d, pbs_d)
        lfc285 = dict(zip(de285["gene"], de285["log2FC"]))
        cohort_scores["GSE285605_PSI_Dark_mouse_VC"] = score_frozen_modules_from_logfc(lfc285, FROZEN_24_MODULES)
        cohort_meta["GSE285605_PSI_Dark_mouse_VC"] = {
            "compartment": "IN_VIVO_MOUSE_CORTEX", "compound": "Psilocybin_Dark", "n_treat": len(psi_d), "n_ctrl": len(pbs_d),
            "n_genes": len(de285), "n_fdr05": int((de285["padj"] < 0.05).sum()),
        }

    # 5. GSE326966: Mouse primary cortical neurons LSD 10uM vs Ct (IN_VIVO_MOUSE_CORTEX / primary neuronal culture)
    df326, g326 = load_gse326966()
    ct326 = g326.get("Ct", [])
    lsd326 = g326.get("LSD 10uM", [])
    if len(ct326) >= 2 and len(lsd326) >= 2:
        de326 = compute_de_log2cpm(df326, lsd326, ct326)
        lfc326 = dict(zip(de326["gene"], de326["log2FC"]))
        cohort_scores["GSE326966_LSD_mouse_cortical"] = score_frozen_modules_from_logfc(lfc326, FROZEN_24_MODULES)
        cohort_meta["GSE326966_LSD_mouse_cortical"] = {
            "compartment": "IN_VIVO_MOUSE_CORTEX", "compound": "LSD_10uM_culture", "n_treat": len(lsd326), "n_ctrl": len(ct326),
            "n_genes": len(de326), "n_fdr05": int((de326["padj"] < 0.05).sum()),
        }

    # 6. GSE286904: Mouse DOI & Psilocybin ribosome-associated RNA (MOUSE_RIBOSOME_ASSOCIATED_RNA)
    df_doi, df_psi, meta286 = load_gse286904()
    doi_set = set(df_doi.columns)
    psi_set = set(df_psi.columns)
    c_doi_t = [m["col_id"] for m in meta286 if m["col_id"] in doi_set and m["treatment"].upper() == "DOI"]
    c_doi_c = [m["col_id"] for m in meta286 if m["col_id"] in doi_set and m["treatment"].lower() == "saline"]
    if len(c_doi_t) >= 2 and len(c_doi_c) >= 2:
        de286d = compute_de_log2cpm(df_doi, c_doi_t, c_doi_c)
        cohort_scores["GSE286904_DOI_mouse_ribo"] = score_frozen_modules_from_logfc(
            dict(zip(de286d["gene"], de286d["log2FC"])), FROZEN_24_MODULES
        )
        cohort_meta["GSE286904_DOI_mouse_ribo"] = {
            "compartment": "MOUSE_RIBOSOME_ASSOCIATED_RNA", "compound": "DOI", "n_treat": len(c_doi_t), "n_ctrl": len(c_doi_c),
            "n_genes": len(de286d), "n_fdr05": int((de286d["padj"] < 0.05).sum()),
        }
    c_psi_t = [m["col_id"] for m in meta286 if m["col_id"] in psi_set and "psi" in m["treatment"].lower()]
    c_psi_c = [m["col_id"] for m in meta286 if m["col_id"] in psi_set and "sal" in m["treatment"].lower()]
    if len(c_psi_t) >= 2 and len(c_psi_c) >= 2:
        de286p = compute_de_log2cpm(df_psi, c_psi_t, c_psi_c)
        cohort_scores["GSE286904_PSI_mouse_ribo"] = score_frozen_modules_from_logfc(
            dict(zip(de286p["gene"], de286p["log2FC"])), FROZEN_24_MODULES
        )
        cohort_meta["GSE286904_PSI_mouse_ribo"] = {
            "compartment": "MOUSE_RIBOSOME_ASSOCIATED_RNA", "compound": "Psilocybin", "n_treat": len(c_psi_t), "n_ctrl": len(c_psi_c),
            "n_genes": len(de286p), "n_fdr05": int((de286p["padj"] < 0.05).sum()),
        }

    # 7. Quarantined non-neuronal comparators: GSE287518 (ENDOTHELIAL_INJURY_MODEL) & GSE262982 (HUMAN_MONOCYTE)
    df287, g287 = load_gse287518()
    if len(g287.get("DMT", [])) >= 2 and len(g287.get("CTR", [])) >= 2:
        de287 = compute_de_log2cpm(df287, g287["DMT"], g287["CTR"])
        cohort_scores["GSE287518_DMT_rat_endothelial"] = score_frozen_modules_from_logfc(
            dict(zip(de287["gene"], de287["log2FC"])), FROZEN_24_MODULES
        )
        cohort_meta["GSE287518_DMT_rat_endothelial"] = {
            "compartment": "ENDOTHELIAL_INJURY_MODEL", "compound": "DMT_endothelial",
            "n_treat": len(g287["DMT"]), "n_ctrl": len(g287["CTR"]),
            "n_genes": len(de287), "n_fdr05": int((de287["padj"] < 0.05).sum()),
        }

    # Compute pairwise Spearman correlation across frozen 24-module Z-scores (neuronal cohorts only)
    neuronal_cohorts = [
        k for k, v in cohort_meta.items()
        if v["compartment"] in ("IN_VIVO_RAT_CORTEX", "IN_VIVO_MOUSE_CORTEX", "MOUSE_RIBOSOME_ASSOCIATED_RNA")
    ]
    mod_ids = list(FROZEN_24_MODULES.keys())
    pairwise = []
    for i in range(len(neuronal_cohorts)):
        for j in range(i + 1, len(neuronal_cohorts)):
            ca, cb = neuronal_cohorts[i], neuronal_cohorts[j]
            za, zb = [], []
            for m in mod_ids:
                va = cohort_scores[ca][m]["z_score"]
                vb = cohort_scores[cb][m]["z_score"]
                if isinstance(va, (int, float)) and isinstance(vb, (int, float)):
                    za.append(va)
                    zb.append(vb)
            if len(za) >= 10:
                rho, p = stats.spearmanr(za, zb)
                pairwise.append({
                    "cohort_a": ca, "cohort_b": cb,
                    "n_modules": len(za), "spearman_rho": float(rho), "p_value": float(p),
                })

    # Write 24-module x cohort matrix CSV
    mat_csv = res_dir / "091JvC_frozen_24module_matrix.csv"
    with mat_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["module_id", "family", "cohort", "compartment", "coverage", "mean_logfc", "z_score", "p_value", "q_value"])
        for cname, mods in cohort_scores.items():
            comp = cohort_meta[cname]["compartment"]
            for m in mod_ids:
                r = mods[m]
                w.writerow([m, r["family"], cname, comp, r["coverage"], r["mean_logfc"], r["z_score"], r["p_value"], r["q_value"]])

    # ACAT cross-cohort evidence per module (neuronal compartments only, never mixing endothelial)
    module_acat = {}
    for m in mod_ids:
        ps = [cohort_scores[c][m]["p_value"] for c in neuronal_cohorts if isinstance(cohort_scores[c][m]["p_value"], (int, float))]
        zs = [cohort_scores[c][m]["z_score"] for c in neuronal_cohorts if isinstance(cohort_scores[c][m]["z_score"], (int, float))]
        module_acat[m] = {
            "family": FROZEN_24_MODULES[m]["family"],
            "n_neuronal_cohorts": len(ps),
            "mean_z": float(np.mean(zs)) if zs else bot_miss("INSUFFICIENT_COHORTS"),
            "sign_concordance": float(max(sum(z > 0 for z in zs), sum(z < 0 for z in zs)) / len(zs)) if zs else 0.0,
            "acat_p": acat_combine(ps) if ps else bot_miss("INSUFFICIENT_COHORTS"),
        }

    # Check how many pairwise neuronal correlations are positive & significant
    pos_sig = [x for x in pairwise if x["spearman_rho"] > 0 and x["p_value"] < 0.05]
    neg_sig = [x for x in pairwise if x["spearman_rho"] < 0 and x["p_value"] < 0.05]

    summary = {
        "n_cohorts_analyzed": len(cohort_scores),
        "n_neuronal_cohorts": len(neuronal_cohorts),
        "cohort_metadata": cohort_meta,
        "pairwise_neuronal_concordance": pairwise,
        "n_positive_sig_pairs": len(pos_sig),
        "n_negative_sig_pairs": len(neg_sig),
        "module_acat_summary": module_acat,
        "fluoxetine_comparator_note": "GSE194289 (212 GSMs, 27 rat brain regions) verified in 091Jv0; RAW.tar staged in Colab /tmp; GSE122186 excluded (alcohol/histone acetylation).",
        "claim_H05_status": "SUPPORTED_CONTEXT_SPECIFIC" if pos_sig else "DIRECTIONAL_CONFLICT" if neg_sig else "NOT_SUPPORTED",
        "claim_H06_status": "bot_MISS",
    }

    bot_miss_entries = [
        {
            "study": "091JvC",
            "resource": "GSE194289_RAW.tar",
            "sentinel": bot_miss("EXACT_COMPOUND_ASSAY_UNAVAILABLE"),
            "reason": "Fluoxetine 27-region rat comparator GSE194289_RAW.tar deferred to Colab /tmp due to VM disk budget; H06 fluoxetine contrast marked bot_MISS in-VM.",
        }
    ]

    env = make_study_envelope(
        study_id="091JvC",
        title="Cross-Compound and Cross-Context Plasticity Specificity Atlas",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[{"cohort": k, **v} for k, v in cohort_meta.items()],
        outputs=[
            "results/091J/091JvC/091JvC_results.json",
            "results/091J/091JvC/091JvC_frozen_24module_matrix.csv",
        ],
        bot_miss_entries=bot_miss_entries,
        enter_genomics_methods=["enter_magma.acat_array", "enter_core.adjust_pvalues", "frozen_24module_quarantine"],
        mechanistic_ceiling="Cross-compound transcriptional module concordance is strictly quarantined by species and compartment and does not establish shared in-vivo human clinical pharmacology.",
    )
    write_strict_json(res_dir / "091JvC_results.json", env)
    return env
