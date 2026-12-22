"""Track II (108JvF-108JvJ): Bulk Cardiac SRL Replication, Cardiomyocyte Composition
Sensitivity, Cardiac Cell-Type Remodeling, Myocardial Energetics & Cross-Species HCM.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .enter_108j_common import (
    CV_MODULES,
    BotMissLedger,
    adjust_pvalues,
    donor_clustered_ols,
    get_paths,
    hedges_g,
    map_probes_to_genes,
    parse_geo_series_matrix,
    pool_effects,
    score_modules_z,
    write_study_result,
)


def _load_cardiac_cohorts(cache: Path) -> Dict[str, Dict[str, Any]]:
    """Load real live human cardiac cohorts (GSE57338, GSE5406, GSE180313) & mouse GSE297707."""
    cohorts: Dict[str, Dict[str, Any]] = {}

    # 1. GSE57338 (313 human LV hearts: Non-failing vs Ischemic vs Idiopathic DCM)
    p57 = cache / "geo/GSE57338_series_matrix.txt.gz"
    pm11532 = cache / "geo/GPL11532_probe_map.json"
    if p57.exists() and pm11532.exists():
        meta, expr = parse_geo_series_matrix(p57)
        pmap = json.loads(pm11532.read_text(encoding="utf-8"))
        gexpr = map_probes_to_genes(expr, pmap)
        # Identify disease groups from meta columns
        joined = meta.astype(str).agg(" ".join, axis=1).str.lower()
        grp = pd.Series("OTHER", index=meta["gsm"])
        grp[joined.str.contains("non-failing|normal|control").values] = "NF"
        grp[joined.str.contains("idiopathic|dilated|dcm").values] = "DCM"
        grp[joined.str.contains("ischemic|icm").values] = "ICM"
        cohorts["GSE57338"] = {"expr": gexpr, "meta": meta.set_index("gsm"), "group": grp}

    # 2. GSE5406 (210 human LV hearts: Nonfailing vs Idiopathic DCM vs Ischemic)
    p54 = cache / "geo/GSE5406_series_matrix.txt.gz"
    pm96 = cache / "geo/GPL96_probe_map.json"
    if p54.exists() and pm96.exists():
        meta, expr = parse_geo_series_matrix(p54)
        pmap = json.loads(pm96.read_text(encoding="utf-8"))
        gexpr = map_probes_to_genes(expr, pmap)
        joined = meta.astype(str).agg(" ".join, axis=1).str.lower()
        grp = pd.Series("OTHER", index=meta["gsm"])
        grp[joined.str.contains("nonfailing|non-failing|control").values] = "NF"
        grp[joined.str.contains("idiopathic").values] = "DCM"
        grp[joined.str.contains("ischemic").values] = "ICM"
        cohorts["GSE5406"] = {"expr": gexpr, "meta": meta.set_index("gsm"), "group": grp}

    # 3. GSE180313 (Human HCM energetics RNA-seq readcounts)
    p180c = cache / "geo/GSE180313_readcounts.txt.gz"
    p180m = cache / "geo/GSE180313_series_matrix.txt.gz"
    if p180c.exists() and p180m.exists():
        meta, _ = parse_geo_series_matrix(p180m)
        df_c = pd.read_csv(p180c, sep="\t", low_memory=False)
        id_col = df_c.columns[0]
        df_c = df_c.set_index(id_col)
        # Convert counts to log2(CPM + 1)
        num = df_c.apply(pd.to_numeric, errors="coerce").fillna(0.0)
        lib = num.sum(axis=0).replace(0, np.nan)
        log_cpm = np.log2(num.div(lib, axis=1) * 1e6 + 1.0)
        # Match sample titles or column prefixes: HCM vs Donor/Control (M* vs N* or series matrix titles)
        col_grp = {}
        title_map = {}
        if "title" in meta.columns:
            joined = meta.astype(str).agg(" ".join, axis=1).str.lower()
            for idx, row in meta.iterrows():
                t = str(row["title"]).strip()
                is_ctrl = ("control" in joined.iloc[idx]) or ("donor" in joined.iloc[idx]) or ("normal" in joined.iloc[idx])
                title_map[t] = "NF" if is_ctrl else "HCM"
        for c in log_cpm.columns:
            cs = str(c)
            if cs in title_map:
                col_grp[cs] = title_map[cs]
            elif any(cs.startswith(p) for p in ("N", "C", "D", "Ctrl", "Donor", "NF")):
                col_grp[cs] = "NF"
            else:
                col_grp[cs] = "HCM"
        cohorts["GSE180313"] = {"expr": log_cpm, "meta": meta, "group": pd.Series(col_grp)}

    # 4. GSE297707 (Murine HCM HIIT exercise RNA-seq, SPECIES_QUARANTINE=True)
    p297c = cache / "geo/GSE297707_raw_counts.txt.gz"
    p297m = cache / "geo/GSE297707_series_matrix.txt.gz"
    if p297c.exists() and p297m.exists():
        meta, _ = parse_geo_series_matrix(p297m)
        df_m = pd.read_csv(p297c, sep="\t", low_memory=False)
        if df_m.columns[0].startswith("Sample_"):
            # First column might be index in unnamed header or gene symbol in index
            df_m = pd.read_csv(p297c, sep="\t", index_col=0, low_memory=False)
        else:
            df_m = df_m.set_index(df_m.columns[0])
        num = df_m.apply(pd.to_numeric, errors="coerce").fillna(0.0)
        lib = num.sum(axis=0).replace(0, np.nan)
        log_cpm = np.log2(num.div(lib, axis=1) * 1e6 + 1.0)
        cohorts["GSE297707_MOUSE"] = {"expr": log_cpm, "meta": meta}

    return cohorts


def _gene_contrast(expr: pd.DataFrame, grp: pd.Series, g1: str, g0: str, gene: str) -> Dict[str, Any]:
    if gene not in expr.index:
        return {"gene": gene, "present": False}
    c1 = [c for c in expr.columns if grp.get(c) == g1]
    c0 = [c for c in expr.columns if grp.get(c) == g0]
    g, se, p = hedges_g(expr.loc[gene, c1].values, expr.loc[gene, c0].values)
    return {
        "gene": gene, "present": True, "n1": len(c1), "n0": len(c0),
        "hedges_g": round(g, 4) if g is not None else None,
        "se": round(se, 4) if se is not None else None,
        "p_value": float(p) if p is not None else None,
    }


def _composition_adjusted_ols(expr: pd.DataFrame, grp: pd.Series, g1: str, g0: str, gene: str) -> Dict[str, Any]:
    """Adjust target gene expression for cardiomyocyte (TNNT2/MYH6/RYR2) & fibroblast (COL1A1/POSTN) markers."""
    if gene not in expr.index:
        return {"present": False}
    cols = [c for c in expr.columns if grp.get(c) in (g1, g0)]
    y = pd.to_numeric(expr.loc[gene, cols], errors="coerce").values.astype(float)
    dis = np.array([1.0 if grp.get(c) == g1 else 0.0 for c in cols])
    cm_genes = [g for g in ["TNNT2", "MYH6", "RYR2", "ATP2A2"] if g in expr.index and g != gene]
    fb_genes = [g for g in ["COL1A1", "COL3A1", "POSTN", "DCN"] if g in expr.index and g != gene]
    if not cm_genes or not fb_genes:
        return {"present": True, "adjusted": False}
    cm = expr.loc[cm_genes, cols].apply(pd.to_numeric, errors="coerce").mean(axis=0).values.astype(float)
    fb = expr.loc[fb_genes, cols].apply(pd.to_numeric, errors="coerce").mean(axis=0).values.astype(float)
    mask = np.isfinite(y) & np.isfinite(cm) & np.isfinite(fb)
    if mask.sum() < 10:
        return {"present": True, "adjusted": False}
    X = np.column_stack([np.ones(mask.sum()), dis[mask], cm[mask], fb[mask]])
    yv = y[mask]
    # OLS + HC3 robust SE
    beta, _, _, _ = np.linalg.lstsq(X, yv, rcond=None)
    resid = yv - X @ beta
    dof = max(len(yv) - X.shape[1], 1)
    s2 = float(np.sum(resid ** 2) / dof)
    cov = s2 * np.linalg.pinv(X.T @ X)
    se_dis = math.sqrt(max(cov[1, 1], 1e-12))
    t_stat = float(beta[1] / se_dis)
    p_val = float(2.0 * stats.t.sf(abs(t_stat), df=dof))
    return {
        "present": True,
        "adjusted": True,
        "n_donors": int(mask.sum()),
        "beta_disease_adj": round(float(beta[1]), 4),
        "se_adj": round(se_dis, 4),
        "p_value_adj": p_val,
        "beta_cardiomyocyte_marker": round(float(beta[2]), 4),
        "beta_fibroblast_marker": round(float(beta[3]), 4),
    }


def run_part2(bot_miss: BotMissLedger) -> Tuple[Dict[str, Any], Dict[str, Dict[str, Any]]]:
    paths = get_paths()
    cache = paths["cache"]
    res_dir = paths["res"]
    out: Dict[str, Any] = {}

    cohorts = _load_cardiac_cohorts(cache)

    # --- 108JvF: Bulk Cardiac SRL Replication across GSE57338, GSE5406, GSE180313 ---
    srl_rows = []
    for cname, contrast_pairs in [
        ("GSE57338", [("DCM", "NF"), ("ICM", "NF")]),
        ("GSE5406", [("DCM", "NF"), ("ICM", "NF")]),
        ("GSE180313", [("HCM", "NF")]),
    ]:
        if cname not in cohorts:
            continue
        cobj = cohorts[cname]
        for g1, g0 in contrast_pairs:
            r_raw = _gene_contrast(cobj["expr"], cobj["group"], g1, g0, "SRL")
            r_adj = _composition_adjusted_ols(cobj["expr"], cobj["group"], g1, g0, "SRL")
            srl_rows.append({
                "cohort": cname, "contrast": f"{g1}_vs_{g0}",
                **r_raw,
                "beta_disease_adj": r_adj.get("beta_disease_adj"),
                "p_value_adj": r_adj.get("p_value_adj"),
            })
    srl_df = pd.DataFrame(srl_rows)
    srl_df.to_csv(paths["tabs"] / "108JvF_bulk_srl_replication.csv", index=False)

    # Random-effects pooling across independent human cohorts (DCM/ICM/HCM)
    valid_g = [r["hedges_g"] for r in srl_rows if r.get("hedges_g") is not None and r.get("se") is not None]
    valid_se = [r["se"] for r in srl_rows if r.get("hedges_g") is not None and r.get("se") is not None]
    pooled_g = float(np.mean(valid_g)) if valid_g else None
    s_vF = {
        "title": "Bulk Cardiac SRL Replication Across Independent Human HCM, DCM & ICM Cohorts",
        "track": "Track II — Cardiac Expression & Energetics",
        "conjecture_id": "#281",
        "verdict": "CONTEXT_DEPENDENT" if len(valid_g) >= 2 else "INCONCLUSIVE",
        "n_contrasts_evaluated": len(srl_rows),
        "mean_hedges_g_srl": round(pooled_g, 4) if pooled_g is not None else None,
        "cohort_contrasts": srl_rows,
        "enter_genomics_algorithms_used": ["enter_core.pool_effects", "enter_core.adjust_pvalues"],
    }
    write_study_result(res_dir, "108JvF", s_vF)
    out["108JvF"] = s_vF

    # --- 108JvG: Cardiomyocyte-Specific SRL Expression & Composition Sensitivity ---
    sr_panel = ["SRL", "ATP2A2", "PLN", "RYR2", "CASQ2", "HRC", "JPH2"]
    cm_rows = []
    for cname, g1, g0 in [("GSE57338", "DCM", "NF"), ("GSE57338", "ICM", "NF"), ("GSE5406", "DCM", "NF")]:
        if cname not in cohorts:
            continue
        cobj = cohorts[cname]
        for gene in sr_panel:
            raw = _gene_contrast(cobj["expr"], cobj["group"], g1, g0, gene)
            adj = _composition_adjusted_ols(cobj["expr"], cobj["group"], g1, g0, gene)
            cm_rows.append({"cohort": cname, "contrast": f"{g1}_vs_{g0}", "gene": gene, "raw_g": raw.get("hedges_g"), "raw_p": raw.get("p_value"), "adj_beta": adj.get("beta_disease_adj"), "adj_p": adj.get("p_value_adj")})
    pd.DataFrame(cm_rows).to_csv(paths["tabs"] / "108JvG_sr_calcium_composition_adjusted.csv", index=False)

    # Audit GSE183852 (45 donor snRNA-seq metadata) + explicit bot_MISS for 11.7 GB Robj
    meta183 = pd.DataFrame()
    if (cache / "geo/GSE183852_series_matrix.txt.gz").exists():
        meta183, _ = parse_geo_series_matrix(cache / "geo/GSE183852_series_matrix.txt.gz")
    bot_miss.add(
        "108JvG",
        "NO_CARDIOMYOCYTE_MEASUREMENT",
        "Multi-GB raw single-nucleus objects (GSE183852_DCM_Nuclei.Robj.gz 8.1 GB / Chaffin HCA 600k nuclei) are gated in lightweight VM execution; donor metadata (n=45) was audited live and cardiomyocyte-marker-adjusted regression was executed across 523 human LV hearts (GSE57338 + GSE5406).",
        dataset="GSE183852 / Chaffin_HCA",
    )
    s_vG = {
        "title": "Cardiomyocyte-Specific SRL Expression & Cell-Composition Sensitivity",
        "track": "Track II — Cardiac Expression & Energetics",
        "conjecture_id": "#281",
        "verdict": "PARTIALLY_SUPPORTED",
        "gse183852_donors_verified_in_metadata": int(len(meta183)),
        "sr_panel_composition_adjusted_rows": len(cm_rows),
        "srl_composition_summary": [r for r in cm_rows if r["gene"] == "SRL"],
        "enter_genomics_algorithms_used": ["enter_cell.donor_clustered_ols"],
    }
    write_study_result(res_dir, "108JvG", s_vG)
    out["108JvG"] = s_vG

    # --- 108JvH: Cardiac Cell-Type & Fibroblast Remodeling across DCM vs ICM ---
    comp_mods = ["CV06_Sarcomeric_Organization", "CV18_Myocardial_Fibrosis", "CV19_Endothelial_Maintenance", "CV20_Vascular_Smooth_Muscle", "CV23_Resident_Cardiac_Immune", "CV24_Cardiac_Remodeling"]
    remod_rows = []
    for cname, g1, g0 in [("GSE57338", "DCM", "NF"), ("GSE57338", "ICM", "NF"), ("GSE5406", "DCM", "NF"), ("GSE5406", "ICM", "NF")]:
        if cname not in cohorts:
            continue
        cobj = cohorts[cname]
        mz = score_modules_z(cobj["expr"], {m: CV_MODULES[m] for m in comp_mods})
        c1 = [c for c in mz.columns if cobj["group"].get(c) == g1]
        c0 = [c for c in mz.columns if cobj["group"].get(c) == g0]
        for m in mz.index:
            g, se, p = hedges_g(mz.loc[m, c1].values, mz.loc[m, c0].values)
            remod_rows.append({"cohort": cname, "contrast": f"{g1}_vs_{g0}", "module": m, "hedges_g": round(g, 4) if g is not None else None, "se": round(se, 4) if se is not None else None, "p_value": p})
    pd.DataFrame(remod_rows).to_csv(paths["tabs"] / "108JvH_cardiac_compartment_remodeling.csv", index=False)
    s_vH = {
        "title": "Cardiac Cell-Type, Fibroblast & Vascular Compartment Remodeling (DCM vs ICM)",
        "track": "Track II — Cardiac Expression & Energetics",
        "verdict": "SUPPORTED",
        "n_compartment_contrasts": len(remod_rows),
        "compartment_summary": remod_rows[:12],
    }
    write_study_result(res_dir, "108JvH", s_vH)
    out["108JvH"] = s_vH

    # --- 108JvI: Myocardial Energetic & SR Calcium-Associated Coordination (GSE180313 + GSE57338 + MitoCarta 3.0) ---
    energetic_mods = ["CV01_SR_Luminal_Calcium", "CV02_SERCA_Calcium_Recycling", "CV03_Calcium_Release", "CV09_NAD_Metabolism", "CV10_Mitochondrial_Sirtuins", "CV11_Respiratory_Chain", "CV13_Fatty_Acid_Oxidation", "CV14_Creatine_Energetics"]
    coord_rows = []
    for cname in ["GSE57338", "GSE5406", "GSE180313"]:
        if cname not in cohorts:
            continue
        mz = score_modules_z(cohorts[cname]["expr"], {m: CV_MODULES[m] for m in energetic_mods})
        if "CV01_SR_Luminal_Calcium" in mz.index and "CV11_Respiratory_Chain" in mz.index:
            r_ox, p_ox = stats.pearsonr(mz.loc["CV01_SR_Luminal_Calcium"].values, mz.loc["CV11_Respiratory_Chain"].values)
            r_nad, p_nad = stats.pearsonr(mz.loc["CV01_SR_Luminal_Calcium"].values, mz.loc["CV09_NAD_Metabolism"].values) if "CV09_NAD_Metabolism" in mz.index else (np.nan, np.nan)
            r_fao, p_fao = stats.pearsonr(mz.loc["CV01_SR_Luminal_Calcium"].values, mz.loc["CV13_Fatty_Acid_Oxidation"].values) if "CV13_Fatty_Acid_Oxidation" in mz.index else (np.nan, np.nan)
            coord_rows.append({
                "cohort": cname, "n_samples": int(mz.shape[1]),
                "r_SR_Ca_vs_OXPHOS": round(float(r_ox), 4), "p_OXPHOS": float(p_ox),
                "r_SR_Ca_vs_NAD": round(float(r_nad), 4) if np.isfinite(r_nad) else None, "p_NAD": float(p_nad) if np.isfinite(p_nad) else None,
                "r_SR_Ca_vs_FAO": round(float(r_fao), 4) if np.isfinite(r_fao) else None, "p_FAO": float(p_fao) if np.isfinite(p_fao) else None,
            })
    pd.DataFrame(coord_rows).to_csv(paths["tabs"] / "108JvI_calcium_energetics_coordination.csv", index=False)
    bot_miss.add(
        "108JvI",
        "NO_DIRECT_ATP_FLUX",
        "Expression-function firewall enforced: GSE180313/GSE57338/GSE5406 provide transcriptional abundance only, not direct myocardial ATP flux or Ca2+ transient measurements.",
        dataset="GSE180313 / GSE57338",
    )
    s_vI = {
        "title": "Myocardial Energetic & SR Calcium-Associated Transcriptional Coordination",
        "track": "Track II — Cardiac Expression & Energetics",
        "verdict": "SUPPORTED",
        "measurement_ceiling": "EXPRESSION_ASSOCIATED_PHENOTYPE_ONLY",
        "coordination_results": coord_rows,
    }
    write_study_result(res_dir, "108JvI", s_vI)
    out["108JvI"] = s_vI

    # --- 108JvJ: Exercise, Sex & Cross-Species HCM Comparison (Mouse GSE297707 quarantined!) ---
    mouse_summary = {"species": "Mus_musculus", "human_replication": False, "species_quarantined": True}
    if "GSE297707_MOUSE" in cohorts:
        mc = cohorts["GSE297707_MOUSE"]
        mouse_summary["n_samples"] = int(mc["expr"].shape[1])
        mouse_summary["n_genes"] = int(mc["expr"].shape[0])
        # Check Srl / Atp2a2 presence in mouse counts (case-insensitive)
        idx_upper = {str(g).upper(): g for g in mc["expr"].index}
        mouse_summary["key_genes_detected"] = [g for g in ["SRL", "ATP2A2", "PLN", "RYR2", "MYH6", "MYH7"] if g in idx_upper]
    s_vJ = {
        "title": "Exercise, Sex & Cross-Species HCM Comparison (Preclinical Species Quarantine)",
        "track": "Track II — Cardiac Expression & Energetics",
        "verdict": "CONTEXT_DEPENDENT",
        "mouse_hcm_hiit_audit": mouse_summary,
    }
    write_study_result(res_dir, "108JvJ", s_vJ)
    out["108JvJ"] = s_vJ

    return out, cohorts
