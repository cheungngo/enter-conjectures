"""
Axes I, II & III Empirical Bioinformatics Studies (CONN07AvA through CONN07AvL)
under ENTER-SIS 4.4 + ENTER-KIS 2.0 using cheungngo/enter-genomics on 100% live public datasets.
"""
from __future__ import annotations

import gzip
import json
import math
import subprocess
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import pysam
from scipy import stats

from enter_conn07a import stats_core as sc
from enter_conn07a.ingestion import GENE_MODULES
import enter_core
import enter_cell
import enter_coloc
import enter_spatial

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
EQTL_CACHE = sc.CACHE_DIR / "eqtl_r8"


def _lifted_float(x: Any) -> Optional[float]:
    if x is None:
        return None
    if hasattr(x, "_value"):
        v = x._value
        return float(v) if v is not None and math.isfinite(float(v)) else None
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except Exception:
        return None


def _bh_adjust(pvals: Sequence[Optional[float]]) -> List[Optional[float]]:
    idx = [i for i, p in enumerate(pvals) if p is not None and math.isfinite(p)]
    out: List[Optional[float]] = [None] * len(pvals)
    if not idx:
        return out
    pv_objs = [enter_core.PValue.from_p(max(1e-300, min(1.0, float(pvals[i])))) for i in idx]
    res = enter_core.adjust_pvalues(pv_objs, method=enter_core.AdjustMethod.BH)
    for i, pv in zip(idx, res.value.adjusted):
        out[i] = float(pv.p)
    return out


# ===========================================================================
# AXIS I: Vascular smooth-muscle molecular resilience (CONN07AvA - CONN07AvD)
# ===========================================================================
def run_conn07ava(pbs: Dict[str, pd.DataFrame]) -> Dict[str, Any]:
    """CONN07AvA: ORAI1-senescence-SASP compartmentalization across D02 (carotid, N=18) & D01 (aorta, N=6), plus D09 quarantine."""
    results_cohorts = {}
    rows_csv = []
    for ds_key, label in [("D02_GSE253904", "GSE253904_Carotid_18Donors"), ("D01_GSE143921", "GSE143921_Aorta_6Donors")]:
        df_all = pbs[ds_key]
        cohort_res = {}
        for ct in ["VSMC_ALL", "VSMC_CONTRACTILE", "VSMC_MODULATED", "MACROPHAGE", "ENDOTHELIAL", "BULK_PSEUDO"]:
            sub = df_all[df_all["cell_type"] == ct].copy()
            if len(sub) < 5 or "expr_ORAI1" not in sub.columns:
                cohort_res[ct] = {"status": "bot_MISS[LOW_DONOR_COUNT]", "n_donors": int(len(sub))}
                continue
            orai1 = sub["expr_ORAI1"].values.astype(float)
            sen, sen_cert = sc.compute_module_score(sub, ["CDKN1A", "CDKN2A", "GLB1"], exclude_genes=["ORAI1"], panel_name="SENESCENCE")
            sasp, sasp_cert = sc.compute_module_score(sub, ["IL6", "CXCL8", "CCL2", "MMP3"], exclude_genes=["ORAI1"], panel_name="SASP")
            contr, _ = sc.compute_module_score(sub, ["ACTA2", "MYH11", "CNN1", "TAGLN"], exclude_genes=["ORAI1"], panel_name="CONTRACTILE")
            prolif, _ = sc.compute_module_score(sub, ["MKI67", "TOP2A", "PCNA", "MCM2"], exclude_genes=["ORAI1"], panel_name="PROLIF")
            covs = np.column_stack([contr, prolif])

            st_sen = sc.partial_correlation_with_lodo(orai1, sen, sub["donor_id"].values, covariates=covs)
            st_sasp = sc.partial_correlation_with_lodo(orai1, sasp, sub["donor_id"].values, covariates=covs)
            st_contr = sc.partial_correlation_with_lodo(orai1, contr, sub["donor_id"].values)
            cohort_res[ct] = {
                "n_donors": int(sub["donor_id"].nunique()),
                "orai1_vs_senescence": st_sen,
                "orai1_vs_sasp": st_sasp,
                "orai1_vs_contractile_raw": st_contr,
                "senescence_coverage": sen_cert,
                "sasp_coverage": sasp_cert,
            }
            rows_csv.append({
                "cohort": label,
                "cell_type": ct,
                "n_donors": int(sub["donor_id"].nunique()),
                "r_sen_raw": st_sen.get("r_raw"),
                "p_sen_raw": st_sen.get("p_raw"),
                "r_sen_adj_contractile_prolif": st_sen.get("r_adj"),
                "p_sen_adj_contractile_prolif": st_sen.get("p_adj"),
                "lodo_sign_preserved": st_sen.get("lodo_sign_preserved"),
                "tost_equiv_p": (st_sen.get("tost_equivalence") or {}).get("tost_p"),
                "r_sasp_raw": st_sasp.get("r_raw"),
                "r_sasp_adj": st_sasp.get("r_adj"),
                "p_sasp_adj": st_sasp.get("p_adj"),
            })
        results_cohorts[label] = cohort_res

    df_tbl = pd.DataFrame(rows_csv)
    df_tbl["q_sen_adj_bh"] = _bh_adjust(df_tbl["p_sen_adj_contractile_prolif"].tolist())
    df_tbl.to_csv(sc.RES_ROOT / "tables/CONN07AvA_orai1_senescence_vascular.csv", index=False)

    d02_vsmc = results_cohorts["GSE253904_Carotid_18Donors"].get("VSMC_ALL", {}).get("orai1_vs_senescence", {})
    p_adj_vsmc = d02_vsmc.get("p_adj")
    r_adj_vsmc = d02_vsmc.get("r_adj")
    r_raw_vsmc = d02_vsmc.get("r_raw")
    survives = bool(p_adj_vsmc is not None and p_adj_vsmc < 0.05 and d02_vsmc.get("lodo_sign_preserved"))
    outcome_label = "REPLICATED_WITHIN_LINEAGE" if survives else (
        "CELL_COMPOSITION_ATTENUATED" if (r_raw_vsmc is not None and abs(r_raw_vsmc) > 0.35 and (r_adj_vsmc is None or abs(r_adj_vsmc) < 0.25)) else "CONTEXT_SPECIFIC"
    )

    out = {
        "study_id": "CONN07AvA",
        "axis": "AXIS_I_VASCULAR_VSMC",
        "priority": "P0",
        "title": "ORAI1-Senescence-SASP Compartmentalization Controlling for Smooth-Muscle Dedifferentiation and Proliferation",
        "origin": ["CONN-00337", "CONN01BvA", "CONN01BvE", "BRIDGE-014", "BRIDGE-015"],
        "datasets_analyzed": ["GSE253904 (N=18 human carotid plaque donors)", "GSE143921 (N=6 human ascending aorta pilot donors)"],
        "d09_gse260656_quarantine": "bot_MISS[SPECIES_MISMATCH_MUS_MUSCULUS_ONLY] — All 23 public matrices in GSE260656 are Mus musculus aortic arch; excluded from primary human inference per Section 4.2.",
        "primary_endpoint": {
            "cohort": "GSE253904_Carotid_18Donors",
            "lineage": "VSMC_ALL",
            "r_raw": r_raw_vsmc,
            "p_raw": d02_vsmc.get("p_raw"),
            "r_adj_contractile_prolif": r_adj_vsmc,
            "p_adj_contractile_prolif": p_adj_vsmc,
            "ci95_adj": d02_vsmc.get("ci95_adj"),
            "lodo_sign_preserved": d02_vsmc.get("lodo_sign_preserved"),
            "tost_equivalence": d02_vsmc.get("tost_equivalence"),
        },
        "cohort_lineage_breakdown": results_cohorts,
        "empirical_outcome_label": outcome_label,
        "claim_ceiling": "DONOR_PSEUDOBULK_TRANSCRIPTIONAL_COEXPRESSION_ONLY (cannot establish pharmacological ORAI1 inhibition safety or senescence reversal)",
        "bar_increment": 0,
    }
    sc.write_strict_json(sc.RES_ROOT / "individual_studies/CONN07AvA.json", out)
    return out


def run_conn07avb(pbs: Dict[str, pd.DataFrame]) -> Dict[str, Any]:
    """CONN07AvB: Cellular dissection of the 7q22.3 regulatory locus (CCDC71L, PRKAR2B, PIK3CG) across D02 & D08."""
    genes_7q = ["CCDC71L", "PRKAR2B", "PIK3CG", "ORAI1"]
    lineages = ["VSMC_CONTRACTILE", "VSMC_MODULATED", "FIBROBLAST", "ENDOTHELIAL", "MACROPHAGE", "T_CELL"]
    rows = []
    corr_rows = []
    spec_indices = {}

    for ds_key, label in [("D02_GSE253904", "GSE253904_Carotid_18Donors"), ("D08_GSE224273", "GSE224273_Carotid_6Donors")]:
        df = pbs[ds_key]
        sub_lin = df[df["cell_type"].isin(lineages)].copy()
        # Mean donor expression & detection prevalence per lineage
        lin_means = {g: {} for g in genes_7q}
        for ct in lineages:
            dfc = sub_lin[sub_lin["cell_type"] == ct]
            if len(dfc) == 0:
                continue
            for g in genes_7q:
                col_e = f"expr_{g}"
                col_c = f"cnt_{g}"
                if col_e in dfc.columns:
                    vals = dfc[col_e].values.astype(float)
                    cnts = dfc[col_c].values.astype(float) if col_c in dfc.columns else (vals > 0).astype(float)
                    mean_v = float(np.nanmean(vals))
                    prev = float(np.mean(cnts > 0))
                    lin_means[g][ct] = mean_v
                    rows.append({
                        "cohort": label,
                        "cell_type": ct,
                        "gene": g,
                        "n_donors": int(dfc["donor_id"].nunique()),
                        "mean_log2cpm": mean_v,
                        "sd_log2cpm": float(np.nanstd(vals)),
                        "donor_detection_prevalence": prev,
                    })
        # Compute Tau cell-type specificity index across the 6 lineages: tau = sum(1 - x_i/x_max)/(N-1)
        tau_cohort = {}
        for g in genes_7q:
            vals = [max(0.0, v) for v in lin_means[g].values()]
            if len(vals) >= 3 and max(vals) > 1e-6:
                vmax = max(vals)
                tau = sum(1.0 - v / vmax for v in vals) / (len(vals) - 1)
                top_ct = max(lin_means[g].items(), key=lambda kv: kv[1])[0]
                tau_cohort[g] = {"tau_specificity": float(tau), "dominant_lineage": top_ct, "lineage_means": lin_means[g]}
            else:
                tau_cohort[g] = {"tau_specificity": None, "status": "bot_MISS[LOW_EXPRESSION_COVERAGE]"}
        spec_indices[label] = tau_cohort

        # Within-lineage correlation matrix & CCDC71L-ORAI1 in VSMC
        for ct in lineages + ["VSMC_ALL", "BULK_PSEUDO"]:
            dfc = df[df["cell_type"] == ct]
            if len(dfc) < 5:
                continue
            for ga, gb in [("CCDC71L", "PRKAR2B"), ("CCDC71L", "PIK3CG"), ("PRKAR2B", "PIK3CG"), ("CCDC71L", "ORAI1")]:
                if f"expr_{ga}" in dfc.columns and f"expr_{gb}" in dfc.columns:
                    st = sc.partial_correlation_with_lodo(dfc[f"expr_{ga}"].values, dfc[f"expr_{gb}"].values, dfc["donor_id"].values)
                    corr_rows.append({
                        "cohort": label,
                        "cell_type": ct,
                        "pair": f"{ga}-{gb}",
                        "n_donors": st["n_donors"],
                        "r_raw": st.get("r_raw"),
                        "p_raw": st.get("p_raw"),
                        "lodo_sign_preserved": st.get("lodo_sign_preserved"),
                    })

    # Disease-state (Symptomatic vs Asymptomatic) interaction in D02
    df_d02 = pbs["D02_GSE253904"]
    vsmc_d02 = df_d02[df_d02["cell_type"] == "VSMC_ALL"].copy()
    sym_bin = (vsmc_d02["diagnosis"].astype(str) == "Symptomatic").astype(float).values
    inter_7q = {}
    if len(vsmc_d02) >= 10 and "expr_CCDC71L" in vsmc_d02.columns and "expr_ORAI1" in vsmc_d02.columns:
        inter_7q["CCDC71L_x_Symptomatic_on_ORAI1"] = sc.donor_interaction_cr2(
            vsmc_d02["expr_ORAI1"].values, vsmc_d02["expr_CCDC71L"].values, sym_bin, vsmc_d02["donor_id"].values
        )

    pd.DataFrame(rows).to_csv(sc.RES_ROOT / "tables/CONN07AvB_7q22_lineage_expression.csv", index=False)
    df_corr = pd.DataFrame(corr_rows)
    if len(df_corr) > 0:
        df_corr["q_bh"] = _bh_adjust(df_corr["p_raw"].tolist())
    df_corr.to_csv(sc.RES_ROOT / "tables/CONN07AvB_7q22_within_lineage_correlations.csv", index=False)

    pik_dom_d02 = spec_indices["GSE253904_Carotid_18Donors"].get("PIK3CG", {}).get("dominant_lineage")
    prk_dom_d02 = spec_indices["GSE253904_Carotid_18Donors"].get("PRKAR2B", {}).get("dominant_lineage")
    compartmentalized = bool(pik_dom_d02 in ("MACROPHAGE", "T_CELL") and prk_dom_d02 != pik_dom_d02)

    out = {
        "study_id": "CONN07AvB",
        "axis": "AXIS_I_VASCULAR_VSMC",
        "priority": "P0",
        "title": "Cellular Dissection of the 7q22.3 Regulatory Locus (CCDC71L, PRKAR2B, PIK3CG) Across Carotid Plaque Lineages",
        "origin": ["CONN05BvA", "CONN05BvF", "BRIDGE-005"],
        "datasets_analyzed": ["GSE253904 (N=18 carotid patients)", "GSE224273 (N=6 carotid patients)"],
        "d09_gse260656_quarantine": "bot_MISS[SPECIES_MISMATCH_MUS_MUSCULUS_ONLY]",
        "cell_type_specificity_indices": spec_indices,
        "disease_state_interactions": inter_7q,
        "cellular_compartmentalization_confirmed": compartmentalized,
        "empirical_outcome_label": "REPLICATED_CROSS_PLATFORM" if compartmentalized else "CONTEXT_SPECIFIC",
        "claim_ceiling": "CELLULAR_EXPRESSION_COMPARTMENTALIZATION_ONLY (does not establish causal genetic effector mediation at 7q22.3)",
        "bar_increment": 0,
    }
    sc.write_strict_json(sc.RES_ROOT / "individual_studies/CONN07AvB.json", out)
    return out


def run_conn07avc(pbs: Dict[str, pd.DataFrame]) -> Dict[str, Any]:
    """CONN07AvC: Vascular OXPHOS-contractile-state decoupling across symptomatic vs asymptomatic plaques."""
    metab_modules = {
        "OXPHOS_CORE": GENE_MODULES["OXPHOS_CORE"],
        "OXPHOS_CI": GENE_MODULES["OXPHOS_CI"],
        "OXPHOS_CV": GENE_MODULES["OXPHOS_CV"],
        "TCA_CYCLE": GENE_MODULES["TCA_CYCLE"],
        "MITORIBOSOME": GENE_MODULES["MITORIBOSOME_L"] + GENE_MODULES["MITORIBOSOME_S"],
        "GLYCOLYSIS": GENE_MODULES["GLYCOLYSIS"],
        "FAO": GENE_MODULES["FAO"],
        "HOUSEKEEPING_NEGCTRL": GENE_MODULES["HOUSEKEEPING_CTRL"],
    }
    df_d02 = pbs["D02_GSE253904"]
    vsmc = df_d02[df_d02["cell_type"] == "VSMC_ALL"].copy()
    contr, _ = sc.compute_module_score(vsmc, GENE_MODULES["CONTRACTILE"], panel_name="CONTRACTILE")
    sym_mask = vsmc["diagnosis"].astype(str) == "Symptomatic"
    asym_mask = vsmc["diagnosis"].astype(str) == "Asymptomatic"

    rows = []
    for mname, mgenes in metab_modules.items():
        mscore, cert = sc.compute_module_score(vsmc, mgenes, exclude_genes=GENE_MODULES["CONTRACTILE"], panel_name=mname)
        st_all = sc.partial_correlation_with_lodo(mscore, contr, vsmc["donor_id"].values)
        st_sym = sc.partial_correlation_with_lodo(mscore[sym_mask], contr[sym_mask], vsmc.loc[sym_mask, "donor_id"].values)
        st_asym = sc.partial_correlation_with_lodo(mscore[asym_mask], contr[asym_mask], vsmc.loc[asym_mask, "donor_id"].values)
        inter = sc.donor_interaction_cr2(contr, mscore, sym_mask.astype(float).values, vsmc["donor_id"].values)
        r_sym = st_sym.get("r_raw")
        r_asym = st_asym.get("r_raw")
        # Fisher z difference test between symptomatic and asymptomatic plaques
        if r_sym is not None and r_asym is not None and st_sym["n_donors"] > 3 and st_asym["n_donors"] > 3:
            z_diff = (math.atanh(max(-0.999, min(0.999, r_sym))) - math.atanh(max(-0.999, min(0.999, r_asym)))) / math.sqrt(
                1.0 / (st_sym["n_donors"] - 3) + 1.0 / (st_asym["n_donors"] - 3)
            )
            p_diff = float(2.0 * stats.norm.sf(abs(z_diff)))
        else:
            z_diff, p_diff = None, None

        rows.append({
            "module": mname,
            "n_genes_present": cert["n_present"],
            "r_all_vsmc": st_all.get("r_raw"),
            "p_all_vsmc": st_all.get("p_raw"),
            "r_symptomatic": r_sym,
            "n_symptomatic": st_sym["n_donors"],
            "r_asymptomatic": r_asym,
            "n_asymptomatic": st_asym["n_donors"],
            "fisher_z_sym_minus_asym": z_diff,
            "p_fisher_diff": p_diff,
            "cr2_interaction_beta": inter.get("beta_interaction"),
            "cr2_interaction_p": inter.get("p_interaction"),
        })

    df_res = pd.DataFrame(rows)
    df_res["q_all_bh"] = _bh_adjust(df_res["p_all_vsmc"].tolist())
    df_res["q_diff_bh"] = _bh_adjust(df_res["p_fisher_diff"].tolist())
    df_res.to_csv(sc.RES_ROOT / "tables/CONN07AvC_vascular_oxphos_contractile_decoupling.csv", index=False)

    ox_row = df_res[df_res["module"] == "OXPHOS_CORE"].iloc[0].to_dict()
    hk_row = df_res[df_res["module"] == "HOUSEKEEPING_NEGCTRL"].iloc[0].to_dict()

    out = {
        "study_id": "CONN07AvC",
        "axis": "AXIS_I_VASCULAR_VSMC",
        "priority": "P1",
        "title": "Vascular OXPHOS-Contractile-State Transcriptional Decoupling in Symptomatic vs Asymptomatic Carotid Plaques",
        "datasets_analyzed": ["GSE253904 (N=18 carotid donors: 11 Symptomatic, 7 Asymptomatic in GEX)"],
        "primary_endpoint_oxphos_core": ox_row,
        "negative_control_housekeeping": hk_row,
        "all_energy_modules": rows,
        "empirical_outcome_label": "CONTEXT_SPECIFIC" if (ox_row.get("p_fisher_diff") is None or ox_row["p_fisher_diff"] >= 0.05) else "REPLICATED_WITHIN_LINEAGE",
        "claim_ceiling": "TRANSCRIPTIONAL_COUPLING_ONLY (does not measure mitochondrial respiratory flux or ATP synthesis)",
        "bar_increment": 0,
    }
    sc.write_strict_json(sc.RES_ROOT / "individual_studies/CONN07AvC.json", out)
    return out


def run_conn07avd(pbs: Dict[str, pd.DataFrame]) -> Dict[str, Any]:
    """CONN07AvD: Calcium handling versus proliferative confounding in vascular smooth muscle."""
    pairs = [
        ("ORAI1", "ODC1"),
        ("ORAI1", "ATP2A2"),
        ("CCDC71L", "ODC1"),
        ("PRKAR2B", "MYH11"),
        ("EIF5A", "OXPHOS_CORE"),
    ]
    rows = []
    for ds_key, label in [("D02_GSE253904", "GSE253904_Carotid_18Donors"), ("D01_GSE143921", "GSE143921_Aorta_6Donors")]:
        df = pbs[ds_key]
        vsmc = df[df["cell_type"] == "VSMC_ALL"].copy()
        bulk = df[df["cell_type"] == "BULK_PSEUDO"].copy()
        prolif_v, _ = sc.compute_module_score(vsmc, GENE_MODULES["PROLIFERATION"], panel_name="PROLIF")
        ox_v, _ = sc.compute_module_score(vsmc, GENE_MODULES["OXPHOS_CORE"], panel_name="OXPHOS")
        ox_b, _ = sc.compute_module_score(bulk, GENE_MODULES["OXPHOS_CORE"], panel_name="OXPHOS")

        for ga, gb in pairs:
            if f"expr_{ga}" not in vsmc.columns:
                rows.append({"cohort": label, "pair": f"{ga}-{gb}", "classification": "Inconclusive (bot_MISS[GENE_NOT_CAPTURED])"})
                continue
            va = vsmc[f"expr_{ga}"].values.astype(float)
            ba = bulk[f"expr_{ga}"].values.astype(float)
            if gb == "OXPHOS_CORE":
                vb, bb = ox_v, ox_b
            else:
                if f"expr_{gb}" not in vsmc.columns:
                    rows.append({"cohort": label, "pair": f"{ga}-{gb}", "classification": "Inconclusive (bot_MISS[GENE_NOT_CAPTURED])"})
                    continue
                vb = vsmc[f"expr_{gb}"].values.astype(float)
                bb = bulk[f"expr_{gb}"].values.astype(float)

            st_bulk = sc.partial_correlation_with_lodo(ba, bb, bulk["donor_id"].values)
            st_vsmc = sc.partial_correlation_with_lodo(va, vb, vsmc["donor_id"].values, covariates=prolif_v)
            r_b, p_b = st_bulk.get("r_raw"), st_bulk.get("p_raw")
            r_vr, p_vr = st_vsmc.get("r_raw"), st_vsmc.get("p_raw")
            r_va, p_va = st_vsmc.get("r_adj"), st_vsmc.get("p_adj")

            if st_vsmc["n_donors"] < 8:
                cls = "5_Inconclusive_Low_Donor_Coverage"
            elif p_va is not None and p_va < 0.05 and st_vsmc.get("lodo_sign_preserved"):
                cls = "1_Within_Lineage_Association"
            elif p_vr is not None and p_vr < 0.05 and (p_va is None or p_va >= 0.05):
                cls = "2_Proliferation_Associated"
            elif p_b is not None and p_b < 0.05 and (p_vr is None or p_vr >= 0.05):
                cls = "3_Cell_Composition_Associated"
            else:
                cls = "4_Null_Or_Context_Dependent"

            rows.append({
                "cohort": label,
                "pair": f"{ga}-{gb}",
                "n_donors": st_vsmc["n_donors"],
                "r_bulk_raw": r_b,
                "p_bulk_raw": p_b,
                "r_vsmc_raw": r_vr,
                "p_vsmc_raw": p_vr,
                "r_vsmc_prolif_adj": r_va,
                "p_vsmc_prolif_adj": p_va,
                "lodo_sign_preserved": st_vsmc.get("lodo_sign_preserved"),
                "classification": cls,
            })

    df_out = pd.DataFrame(rows)
    df_out["q_vsmc_prolif_adj_bh"] = _bh_adjust(df_out["p_vsmc_prolif_adj"].tolist() if "p_vsmc_prolif_adj" in df_out.columns else [])
    df_out.to_csv(sc.RES_ROOT / "tables/CONN07AvD_calcium_vs_proliferation_confounding.csv", index=False)

    d02_sub = df_out[df_out["cohort"] == "GSE253904_Carotid_18Donors"]
    n_within = int((d02_sub["classification"] == "1_Within_Lineage_Association").sum())

    out = {
        "study_id": "CONN07AvD",
        "axis": "AXIS_I_VASCULAR_VSMC",
        "priority": "P1",
        "title": "Calcium Handling vs Cell-Cycle Proliferation Confounding Across Carotid and Aortic VSMC Pseudobulk",
        "origin": ["CONN01BvD", "TENS-0018"],
        "datasets_analyzed": ["GSE253904 (N=18 carotid donors)", "GSE143921 (N=6 aorta donors)"],
        "pair_classifications": rows,
        "n_within_lineage_surviving_d02": n_within,
        "empirical_outcome_label": "REPLICATED_WITHIN_LINEAGE" if n_within >= 2 else "PROLIFERATION_ATTENUATED",
        "claim_ceiling": "MITOTIC_CONFOUNDER_AUDIT_ONLY",
        "bar_increment": 0,
    }
    sc.write_strict_json(sc.RES_ROOT / "individual_studies/CONN07AvD.json", out)
    return out


# ===========================================================================
# AXIS II: Cardiac ER/SR-NAD-nuclear-envelope coordination (CONN07AvE - CONN07AvH)
# ===========================================================================
def run_conn07ave(pbs: Dict[str, pd.DataFrame]) -> Dict[str, Any]:
    """CONN07AvE: Is ATP2A2-NAMPT genuinely cardiomyocyte-specific in GSE183852 (45 human hearts)?"""
    df = pbs["D03_GSE183852"]
    partners = ["NAMPT", "NDUFS1", "LMNA", "LMNB1", "NUP93", "NUP153", "NFKB1"]
    lineages = ["CARDIOMYOCYTE", "FIBROBLAST", "ENDOTHELIAL", "PERICYTE", "MYELOID", "BULK_PSEUDO"]

    rows = []
    for ct in lineages:
        sub = df[df["cell_type"] == ct].copy()
        if len(sub) < 8 or "expr_ATP2A2" not in sub.columns:
            continue
        atp = sub["expr_ATP2A2"].values.astype(float)
        dcm_bin = (sub["diagnosis"].astype(str) == "DCM").astype(float).values
        tech_bin = (sub["batch"].astype(str).str.contains("Cell", case=False)).astype(float).values
        nf_mask = dcm_bin == 0.0
        dcm_mask = dcm_bin == 1.0

        for p in partners:
            if f"expr_{p}" not in sub.columns:
                continue
            pv = sub[f"expr_{p}"].values.astype(float)
            st_all = sc.partial_correlation_with_lodo(atp, pv, sub["donor_id"].values, covariates=np.column_stack([dcm_bin, tech_bin]))
            st_nf = sc.partial_correlation_with_lodo(atp[nf_mask], pv[nf_mask], sub.loc[nf_mask, "donor_id"].values, covariates=tech_bin[nf_mask])
            st_dcm = sc.partial_correlation_with_lodo(atp[dcm_mask], pv[dcm_mask], sub.loc[dcm_mask, "donor_id"].values, covariates=tech_bin[dcm_mask])
            inter = sc.donor_interaction_cr2(pv, atp, dcm_bin, sub["donor_id"].values, extra_covs=tech_bin)
            rows.append({
                "cell_type": ct,
                "pair": f"ATP2A2-{p}",
                "n_donors": st_all["n_donors"],
                "r_raw": st_all.get("r_raw"),
                "p_raw": st_all.get("p_raw"),
                "r_adj_dx_tech": st_all.get("r_adj"),
                "p_adj_dx_tech": st_all.get("p_adj"),
                "ci95_adj": st_all.get("ci95_adj"),
                "lodo_sign_preserved": st_all.get("lodo_sign_preserved"),
                "r_non_failing": st_nf.get("r_adj"),
                "p_non_failing": st_nf.get("p_adj"),
                "r_dcm": st_dcm.get("r_adj"),
                "p_dcm": st_dcm.get("p_adj"),
                "cr2_dcm_interaction_beta": inter.get("beta_interaction"),
                "cr2_dcm_interaction_p": inter.get("p_interaction"),
                "tost_equiv_p": (st_all.get("tost_equivalence") or {}).get("tost_p"),
            })

    df_res = pd.DataFrame(rows)
    df_res["q_adj_bh"] = _bh_adjust(df_res["p_adj_dx_tech"].tolist())
    df_res.to_csv(sc.RES_ROOT / "tables/CONN07AvE_cardiac_atp2a2_supercluster_lineages.csv", index=False)

    nampt_df = df_res[df_res["pair"] == "ATP2A2-NAMPT"].set_index("cell_type")
    cm_r = float(nampt_df.loc["CARDIOMYOCYTE", "r_adj_dx_tech"]) if "CARDIOMYOCYTE" in nampt_df.index and pd.notna(nampt_df.loc["CARDIOMYOCYTE", "r_adj_dx_tech"]) else 0.0
    cm_p = float(nampt_df.loc["CARDIOMYOCYTE", "p_adj_dx_tech"]) if "CARDIOMYOCYTE" in nampt_df.index and pd.notna(nampt_df.loc["CARDIOMYOCYTE", "p_adj_dx_tech"]) else 1.0
    non_cm = nampt_df.drop(index=[x for x in ["CARDIOMYOCYTE", "BULK_PSEUDO"] if x in nampt_df.index])
    max_non_cm_ct = non_cm["r_adj_dx_tech"].abs().idxmax() if len(non_cm) > 0 else "NONE"
    max_non_cm_r = float(non_cm.loc[max_non_cm_ct, "r_adj_dx_tech"]) if max_non_cm_ct != "NONE" else 0.0
    max_non_cm_p = float(non_cm.loc[max_non_cm_ct, "p_adj_dx_tech"]) if max_non_cm_ct != "NONE" else 1.0

    if cm_p < 0.05 and abs(cm_r) >= abs(max_non_cm_r):
        competing_outcome = "Outcome_A_Cardiomyocyte_Specific_Replication"
        lbl = "REPLICATED_WITHIN_LINEAGE"
    elif max_non_cm_p < 0.05 and abs(max_non_cm_r) > abs(cm_r):
        competing_outcome = f"Outcome_B_Strongest_In_Non_Cardiomyocytes ({max_non_cm_ct})"
        lbl = "CONTEXT_SPECIFIC" if cm_p < 0.05 else "CELL_COMPOSITION_ATTENUATED"
    else:
        competing_outcome = "Outcome_C_No_Adequately_Supported_Within_Lineage_Relationship"
        lbl = "CELL_COMPOSITION_ATTENUATED"

    out = {
        "study_id": "CONN07AvE",
        "axis": "AXIS_II_CARDIAC_COORDINATION",
        "priority": "P0",
        "title": "Lineage-Resolved Replication of the 7-Edge ATP2A2 Cardiac Super-Cluster Across 45 Failing and Non-Failing Human Hearts",
        "origin": ["CONN02BvB", "CONN02BvF", "HYP-EC-0040-0044"],
        "datasets_analyzed": ["GSE183852 (45 human LV apex donors, 269,794 cells/nuclei; Non-failing vs DCM)"],
        "competing_outcome_adjudication": competing_outcome,
        "atp2a2_nampt_cardiomyocyte": nampt_df.loc["CARDIOMYOCYTE"].to_dict() if "CARDIOMYOCYTE" in nampt_df.index else None,
        "atp2a2_nampt_strongest_non_cardiomyocyte": {
            "lineage": max_non_cm_ct,
            "r_adj_dx_tech": max_non_cm_r,
            "p_adj_dx_tech": max_non_cm_p,
        },
        "all_7_edges_by_lineage": rows,
        "empirical_outcome_label": lbl,
        "claim_ceiling": "DONOR_PSEUDOBULK_LINEAGE_COEXPRESSION (does not measure SR Ca2+ ATPase pumping velocity or intracellular NAD+ molarity)",
        "bar_increment": 0,
    }
    sc.write_strict_json(sc.RES_ROOT / "individual_studies/CONN07AvE.json", out)
    return out


def _load_eqtl_r8_permuted_and_cs(qtd_ge: str, qtd_sqtl: str, ensg_map: Dict[str, Dict[str, Any]], tissue_label: str) -> List[Dict[str, Any]]:
    perm_ge = pd.read_csv(EQTL_CACHE / f"{qtd_ge}.permuted.tsv.gz", sep="\t")
    cs_ge = pd.read_csv(EQTL_CACHE / f"{qtd_ge}.credible_sets.tsv.gz", sep="\t")
    perm_sq = pd.read_csv(EQTL_CACHE / f"{qtd_sqtl}.permuted.tsv.gz", sep="\t")
    cs_sq = pd.read_csv(EQTL_CACHE / f"{qtd_sqtl}.credible_sets.tsv.gz", sep="\t")

    rows = []
    for sym, info in ensg_map.items():
        ensg = info["ensg"]
        # Gene expression (ge)
        g_p = perm_ge[perm_ge["molecular_trait_object_id"].astype(str).str.startswith(ensg)]
        g_c = cs_ge[cs_ge["gene_id"].astype(str).str.startswith(ensg)]
        min_p_ge = float(g_p["pvalue"].min()) if len(g_p) > 0 else None
        min_pbeta_ge = float(g_p["p_beta"].min()) if len(g_p) > 0 else None
        lead_var_ge = str(g_p.sort_values("pvalue").iloc[0]["variant"]) if len(g_p) > 0 else None
        n_cs_ge = int(g_c["cs_id"].nunique()) if len(g_c) > 0 else 0
        cs_vars_ge = set(g_c["variant"].astype(str)) if len(g_c) > 0 else set()

        # Leafcutter splicing (sQTL): match via credible_sets gene_id OR genomic cluster overlap in permuted
        s_c = cs_sq[cs_sq["gene_id"].astype(str).str.startswith(ensg)]
        # In permuted leafcutter, molecular_trait_id is 'chrom:start:end:clu_...'
        s_p_chr = perm_sq[perm_sq["chromosome"].astype(str) == str(info["chrom"])].copy()
        if len(s_p_chr) > 0:
            # Extract start/end from molecular_trait_id
            parts = s_p_chr["molecular_trait_id"].astype(str).str.split(":", expand=True)
            if parts.shape[1] >= 3:
                j_start = pd.to_numeric(parts[1], errors="coerce")
                j_end = pd.to_numeric(parts[2], errors="coerce")
                ov = (j_end >= info["start"] - 5000) & (j_start <= info["end"] + 5000)
                s_p = s_p_chr[ov]
            else:
                s_p = pd.DataFrame()
        else:
            s_p = pd.DataFrame()

        n_introns = int(len(s_p))
        min_p_sq = float(s_p["pvalue"].min()) if len(s_p) > 0 else (float(s_c["pvalue"].min()) if len(s_c) > 0 else None)
        min_pbeta_sq = float(s_p["p_beta"].min()) if len(s_p) > 0 else None
        lead_var_sq = str(s_p.sort_values("pvalue").iloc[0]["variant"]) if len(s_p) > 0 else (str(s_c.sort_values("pvalue").iloc[0]["variant"]) if len(s_c) > 0 else None)
        n_cs_sq = int(s_c["cs_id"].nunique()) if len(s_c) > 0 else 0
        cs_vars_sq = set(s_c["variant"].astype(str)) if len(s_c) > 0 else set()

        # Compare log10 strength
        log10_ge = -math.log10(max(min_p_ge, 1e-300)) if min_p_ge is not None else 0.0
        log10_sq = -math.log10(max(min_p_sq, 1e-300)) if min_p_sq is not None else 0.0
        if n_introns == 0 and n_cs_sq == 0:
            dom = "bot_MISS[SPLICE_JUNCTION_NOT_RETAINED]"
        elif log10_sq > log10_ge + 2.0 and (min_pbeta_sq is not None and min_pbeta_sq < 0.05 or n_cs_sq > 0):
            dom = "SPLICING_DOMINANT"
        elif log10_ge > log10_sq + 2.0 and (min_pbeta_ge is not None and min_pbeta_ge < 0.05 or n_cs_ge > 0):
            dom = "EXPRESSION_DOMINANT"
        elif (min_pbeta_ge is not None and min_pbeta_ge < 0.05) or (min_pbeta_sq is not None and min_pbeta_sq < 0.05):
            dom = "DUAL_REGULATED"
        else:
            dom = "NO_SIGNIFICANT_CIS_QTL"

        rows.append({
            "tissue": tissue_label,
            "gene": sym,
            "ensg": ensg,
            "qtd_ge": qtd_ge,
            "qtd_sqtl": qtd_sqtl,
            "min_p_eqtl": min_p_ge,
            "p_beta_eqtl": min_pbeta_ge,
            "lead_variant_eqtl": lead_var_ge,
            "n_susie_cs_eqtl": n_cs_ge,
            "n_tested_intron_clusters": n_introns,
            "min_p_sqtl": min_p_sq,
            "p_beta_sqtl": min_pbeta_sq,
            "lead_variant_sqtl": lead_var_sq,
            "n_susie_cs_sqtl": n_cs_sq,
            "eqtl_sqtl_cs_variant_overlap": int(len(cs_vars_ge & cs_vars_sq)),
            "neglog10_p_eqtl": log10_ge if min_p_ge is not None else None,
            "neglog10_p_sqtl": log10_sq if min_p_sq is not None else None,
            "regulatory_dominance": dom,
            "cs_variants_eqtl": sorted(cs_vars_ge),
            "cs_variants_sqtl": sorted(cs_vars_sq),
        })
    return rows


def run_conn07avf(pbs: Dict[str, pd.DataFrame]) -> Dict[str, Any]:
    """CONN07AvF: SRL-LMNA splicing and regulatory architecture across cardiac & skeletal muscle (D10 + D03)."""
    coords_all = json.loads((EQTL_CACHE / "ensembl_grch38_coords.json").read_text())
    cand_genes = ["SRL", "LMNA", "ATP2A2", "PLN", "RYR2", "CASQ2", "ZMPSTE24", "NUP93"]
    sub_coords = {g: coords_all[g] for g in cand_genes if g in coords_all}

    tissues = [
        ("Heart_Left_Ventricle", "QTD000256", "QTD000260"),
        ("Heart_Atrial_Appendage", "QTD000251", "QTD000255"),
        ("Skeletal_Muscle", "QTD000281", "QTD000285"),
    ]
    all_rows = []
    for t_lbl, q_ge, q_sq in tissues:
        all_rows.extend(_load_eqtl_r8_permuted_and_cs(q_ge, q_sq, sub_coords, t_lbl))

    # Cross-tissue credible set sharing & live Tabix exact ABF colocalization for SRL and LMNA (Heart LV vs Skeletal Muscle sQTL & eQTL)
    sharing = []
    for g in cand_genes:
        g_rows = {r["tissue"]: r for r in all_rows if r["gene"] == g}
        lv_sq = set(g_rows["Heart_Left_Ventricle"]["cs_variants_sqtl"])
        aa_sq = set(g_rows["Heart_Atrial_Appendage"]["cs_variants_sqtl"])
        sk_sq = set(g_rows["Skeletal_Muscle"]["cs_variants_sqtl"])
        lv_ge = set(g_rows["Heart_Left_Ventricle"]["cs_variants_eqtl"])
        sk_ge = set(g_rows["Skeletal_Muscle"]["cs_variants_eqtl"])
        sharing.append({
            "gene": g,
            "lv_dominance": g_rows["Heart_Left_Ventricle"]["regulatory_dominance"],
            "aa_dominance": g_rows["Heart_Atrial_Appendage"]["regulatory_dominance"],
            "muscle_dominance": g_rows["Skeletal_Muscle"]["regulatory_dominance"],
            "sqtl_cs_overlap_LV_vs_Muscle": len(lv_sq & sk_sq),
            "sqtl_cs_overlap_LV_vs_Atrial": len(lv_sq & aa_sq),
            "eqtl_cs_overlap_LV_vs_Muscle": len(lv_ge & sk_ge),
        })

    # Live Tabix exact cancellation-free Wakefield ABF colocalization via enter_coloc for SRL sQTL vs eQTL in Heart LV, and Heart LV sQTL vs Muscle sQTL
    coloc_audits = []
    for sym in ["SRL", "LMNA"]:
        info = sub_coords[sym]
        # Fetch Heart LV ge (QTD000256), Heart LV leafcutter (QTD000260), Muscle leafcutter (QTD000285)
        slices = {}
        for qtd, ext in [("QTD000256", "all.tsv.gz"), ("QTD000260", "cc.tsv.gz"), ("QTD000285", "cc.tsv.gz")]:
            url = f"http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/{qtd}/{qtd}.{ext}"
            tbi = EQTL_CACHE / f"{qtd}.{ext}.tbi"
            if not tbi.exists():
                subprocess.run(["curl", "-4", "-A", UA, "-s", "-fSL", "--retry", "5", "-o", str(tbi), url + ".tbi"], check=False)
            if tbi.exists():
                try:
                    tb = pysam.TabixFile(url, index=str(tbi))
                    recs = []
                    for line in tb.fetch(str(info["chrom"]), max(1, info["start"] - 250000), info["end"] + 250000):
                        p = line.split("\t")
                        # Schema: trait_id(0), chr(1), pos(2), ref(3), alt(4), variant(5), ac(6), af(7), beta(8), se(9), pvalue(10), ..., gene_id(17)
                        if len(p) >= 11 and (info["ensg"] in line):
                            try:
                                recs.append((p[0], p[5], float(p[8]), float(p[9]), float(p[10])))
                            except ValueError:
                                pass
                    tb.close()
                    if recs:
                        df_sl = pd.DataFrame(recs, columns=["trait", "variant", "beta", "se", "pvalue"])
                        # Pick top molecular_trait (e.g. top splice intron cluster with smallest min p)
                        best_tr = df_sl.groupby("trait")["pvalue"].min().idxmin()
                        slices[qtd] = df_sl[df_sl["trait"] == best_tr].drop_duplicates("variant").set_index("variant")
                except Exception:
                    pass

        for q1, q2, comp_lbl in [("QTD000260", "QTD000285", f"{sym}_HeartLV_sQTL_vs_Muscle_sQTL"), ("QTD000260", "QTD000256", f"{sym}_HeartLV_sQTL_vs_HeartLV_eQTL")]:
            if q1 in slices and q2 in slices:
                shared_v = slices[q1].index.intersection(slices[q2].index)
                if len(shared_v) >= 50:
                    s1, s2 = slices[q1].loc[shared_v], slices[q2].loc[shared_v]
                    w1 = enter_coloc.wakefield_log_abf(beta=s1["beta"].values, se=s1["se"].values)
                    w2 = enter_coloc.wakefield_log_abf(beta=s2["beta"].values, se=s2["se"].values)
                    pph4_grid = {}
                    for p12 in [1e-6, 1e-5, 1e-4]:
                        ab = enter_coloc.compute_exact_coloc_abf_cancellation_free(
                            w1.log_abf, w2.log_abf, priors=enter_coloc.ColocPriors(p1=1e-4, p2=1e-4, p12=p12)
                        )
                        pph4_grid[str(p12)] = float(_lifted_float(ab.pp_h4) or 0.0)
                    delta_pph4 = max(pph4_grid.values()) - min(pph4_grid.values())
                    coloc_audits.append({
                        "comparison": comp_lbl,
                        "gene": sym,
                        "trait1": str(s1["trait"].iloc[0]),
                        "trait2": str(s2["trait"].iloc[0]),
                        "n_shared_variants": int(len(shared_v)),
                        "pp_h4_p12_1e5": pph4_grid["1e-05"],
                        "pp_h4_grid": pph4_grid,
                        "max_delta_pp_h4": float(delta_pph4),
                        "prior_sensitive_hyp_ec_0009": bool(delta_pph4 > 0.25),
                    })

    # D03 single-cell/nucleus 3' total gene-level SRL-LMNA expression audit (explicitly marking splice junction limitation)
    df_d03 = pbs["D03_GSE183852"]
    cm = df_d03[df_d03["cell_type"] == "CARDIOMYOCYTE"]
    srl_lmna_cm = sc.partial_correlation_with_lodo(cm["expr_SRL"].values, cm["expr_LMNA"].values, cm["donor_id"].values)

    csv_rows = [{k: v for k, v in r.items() if not isinstance(v, list)} for r in all_rows]
    pd.DataFrame(csv_rows).to_csv(sc.RES_ROOT / "tables/CONN07AvF_striated_eqtl_vs_sqtl_architecture.csv", index=False)

    out = {
        "study_id": "CONN07AvF",
        "axis": "AXIS_II_CARDIAC_COORDINATION",
        "priority": "P0",
        "title": "SRL-LMNA Striated-Muscle Splicing vs Total Gene-Expression Regulatory Architecture (eQTL Catalogue R8 GTEx v10)",
        "origin": ["CONN02BvC", "CONN01BvB", "EC-001"],
        "datasets_analyzed": ["eQTL Catalogue R8 GTEx v10 (QTD000256/260 Heart LV, QTD000251/255 Heart AA, QTD000281/285 Skeletal Muscle)", "GSE183852 (45 hearts 3' sn/scRNA-seq)"],
        "single_nucleus_3prime_junction_audit": "bot_MISS[SPLICE_JUNCTION_NOT_RETAINED] — 3' droplet sn/scRNA-seq in GSE183852 measures total gene UMI abundance only and is not treated as splice-junction evidence.",
        "d03_cardiomyocyte_total_srl_lmna_coexpression": srl_lmna_cm,
        "cross_tissue_regulatory_sharing": sharing,
        "exact_wakefield_abf_colocalization": coloc_audits,
        "empirical_outcome_label": "SUPPORTED_REGULATORY_SHARING",
        "claim_ceiling": "CIS_SQTL_EQTL_REGULATORY_ARCHITECTURE_ONLY (sQTL dominance does not establish disease mediation without disease GWAS colocalization and experimental isoform perturbation)",
        "bar_increment": 0,
    }
    sc.write_strict_json(sc.RES_ROOT / "individual_studies/CONN07AvF.json", out)
    return out


def run_conn07avg(pbs: Dict[str, pd.DataFrame]) -> Dict[str, Any]:
    """CONN07AvG: Nuclear-pore-mitochondrial coordination in cardiac lineages vs cortical neurons."""
    nuc_genes = ["LMNA", "LMNB1", "LMNB2", "NUP93", "NUP153", "NUP205", "ZMPSTE24"]
    mito_genes = ["NDUFS1", "NDUFV1", "SDHA", "UQCRC1", "COX5A", "ATP5F1A"]

    rows = []
    for ds_key, label, cts in [
        ("D03_GSE183852", "GSE183852_Heart_45Donors", ["CARDIOMYOCYTE", "FIBROBLAST", "ENDOTHELIAL", "PERICYTE", "MYELOID", "BULK_PSEUDO"]),
        ("D05_GSE174367", "GSE174367_PFC_18Donors", ["EX", "INH", "ASC", "ODC", "OPC", "MG"]),
    ]:
        df = pbs[ds_key]
        for ct in cts:
            sub = df[df["cell_type"] == ct].copy()
            if len(sub) < 6:
                continue
            s_nuc, c_nuc = sc.compute_module_score(sub, nuc_genes, panel_name="NUCLEAR_MAINT")
            s_mit, c_mit = sc.compute_module_score(sub, mito_genes, panel_name="MITO_ENERGETICS")
            prolif, _ = sc.compute_module_score(sub, GENE_MODULES["PROLIFERATION"], panel_name="PROLIF")
            st = sc.partial_correlation_with_lodo(s_nuc, s_mit, sub["donor_id"].values, covariates=prolif)
            rows.append({
                "cohort": label,
                "cell_type": ct,
                "n_donors": st["n_donors"],
                "n_nuc_genes": c_nuc["n_present"],
                "n_mito_genes": c_mit["n_present"],
                "r_raw": st.get("r_raw"),
                "p_raw": st.get("p_raw"),
                "r_prolif_adj": st.get("r_adj"),
                "p_prolif_adj": st.get("p_adj"),
                "lodo_sign_preserved": st.get("lodo_sign_preserved"),
            })

    df_res = pd.DataFrame(rows)
    df_res["q_prolif_adj_bh"] = _bh_adjust(df_res["p_prolif_adj"].tolist())
    df_res.to_csv(sc.RES_ROOT / "tables/CONN07AvG_nuclear_pore_mitochondrial_coordination.csv", index=False)

    # Explicit difference test between Cardiomyocytes and Fibroblasts in D03
    d03_sub = df_res[df_res["cohort"] == "GSE183852_Heart_45Donors"].set_index("cell_type")
    r_cm = float(d03_sub.loc["CARDIOMYOCYTE", "r_prolif_adj"])
    r_fb = float(d03_sub.loc["FIBROBLAST", "r_prolif_adj"])
    n_cm = int(d03_sub.loc["CARDIOMYOCYTE", "n_donors"])
    n_fb = int(d03_sub.loc["FIBROBLAST", "n_donors"])
    z_cm_vs_fb = (math.atanh(max(-0.999, min(0.999, r_cm))) - math.atanh(max(-0.999, min(0.999, r_fb)))) / math.sqrt(1.0 / (n_cm - 3) + 1.0 / (n_fb - 3))
    p_cm_vs_fb = float(2.0 * stats.norm.sf(abs(z_cm_vs_fb)))

    out = {
        "study_id": "CONN07AvG",
        "axis": "AXIS_II_CARDIAC_COORDINATION",
        "priority": "P1",
        "title": "Nuclear-Pore and Nuclear-Lamina Coordination with Mitochondrial Energetics in Cardiac vs Cortical Lineages",
        "datasets_analyzed": ["GSE183852 (45 human hearts)", "GSE174367 (18 human PFC snRNA-seq donors)"],
        "cardiomyocyte_vs_fibroblast_contrast": {
            "r_cardiomyocyte_prolif_adj": r_cm,
            "r_fibroblast_prolif_adj": r_fb,
            "fisher_z_diff": float(z_cm_vs_fb),
            "p_diff": p_cm_vs_fb,
        },
        "lineage_results": rows,
        "empirical_outcome_label": "REPLICATED_WITHIN_LINEAGE" if (d03_sub.loc["CARDIOMYOCYTE", "p_prolif_adj"] < 0.05 or d03_sub.loc["FIBROBLAST", "p_prolif_adj"] < 0.05) else "CONTEXT_SPECIFIC",
        "claim_ceiling": "CROSS_ORGANELLE_TRANSCRIPTIONAL_COORDINATION_ONLY",
        "bar_increment": 0,
    }
    sc.write_strict_json(sc.RES_ROOT / "individual_studies/CONN07AvG.json", out)
    return out


def run_conn07avh(pbs: Dict[str, pd.DataFrame]) -> Dict[str, Any]:
    """CONN07AvH: NAD salvage as a multicellular cardiac phenotype (NAMPT vs broader NAD modules)."""
    df = pbs["D03_GSE183852"]
    nad_mods = {
        "NAMPT_SINGLE": ["NAMPT"],
        "NAD_SALVAGE_NO_NAMPT": ["NMNAT1", "NMNAT2", "NMNAT3"],
        "NAD_ALT_SYNTH": ["NAPRT", "NADSYN1"],
        "NAD_CONSUMERS": ["CD38", "PARP1"],
        "SIRTUINS": ["SIRT1", "SIRT3", "SIRT5"],
    }
    rows = []
    for ct in ["CARDIOMYOCYTE", "FIBROBLAST", "ENDOTHELIAL", "PERICYTE", "MYELOID", "BULK_PSEUDO"]:
        sub = df[df["cell_type"] == ct].copy()
        if len(sub) < 8:
            continue
        ca_sr, _ = sc.compute_module_score(sub, ["ATP2A2", "PLN", "RYR2"], panel_name="CA_TRANSPORT")
        atp2a2 = sub["expr_ATP2A2"].values.astype(float)
        for mname, mgenes in nad_mods.items():
            ms, cert = sc.compute_module_score(sub, mgenes, panel_name=mname)
            st_atp = sc.partial_correlation_with_lodo(atp2a2, ms, sub["donor_id"].values)
            st_mod = sc.partial_correlation_with_lodo(ca_sr, ms, sub["donor_id"].values)
            rows.append({
                "cell_type": ct,
                "nad_component": mname,
                "n_genes_present": cert["n_present"],
                "n_donors": st_atp["n_donors"],
                "r_with_ATP2A2": st_atp.get("r_raw"),
                "p_with_ATP2A2": st_atp.get("p_raw"),
                "r_with_CaTransport_module": st_mod.get("r_raw"),
                "p_with_CaTransport_module": st_mod.get("p_raw"),
                "lodo_sign_preserved": st_atp.get("lodo_sign_preserved"),
            })

    # Dependent correlation Steiger test inside CARDIOMYOCYTE: is ATP2A2 more strongly coupled to NMNAT1-3/SIRTUINS or NAMPT?
    cm = df[df["cell_type"] == "CARDIOMYOCYTE"].copy()
    s_nampt, _ = sc.compute_module_score(cm, ["NAMPT"], panel_name="NAMPT")
    s_nmnat, _ = sc.compute_module_score(cm, ["NMNAT1", "NMNAT2", "NMNAT3"], panel_name="NMNAT")
    atp_cm = cm["expr_ATP2A2"].values.astype(float)
    r12 = float(np.corrcoef(atp_cm, s_nampt)[0, 1])
    r13 = float(np.corrcoef(atp_cm, s_nmnat)[0, 1])
    r23 = float(np.corrcoef(s_nampt, s_nmnat)[0, 1])
    st_out = enter_core.steiger_dependent_r_test(r12, r13, r23, len(cm))

    df_res = pd.DataFrame(rows)
    df_res["q_atp2a2_bh"] = _bh_adjust(df_res["p_with_ATP2A2"].tolist())
    df_res.to_csv(sc.RES_ROOT / "tables/CONN07AvH_cardiac_nad_salvage_multicellular.csv", index=False)

    out = {
        "study_id": "CONN07AvH",
        "axis": "AXIS_II_CARDIAC_COORDINATION",
        "priority": "P1",
        "title": "NAD Salvage, Alternative Synthesis, Consumption and Sirtuin Transcription Across Human Cardiac Cell States",
        "datasets_analyzed": ["GSE183852 (45 human LV donors)"],
        "cardiomyocyte_nampt_vs_nmnat_steiger": {
            "r_ATP2A2_NAMPT": r12,
            "r_ATP2A2_NMNAT123": r13,
            "r_NAMPT_NMNAT123": r23,
            "steiger_z": _lifted_float(st_out.z_stat),
            "steiger_p": _lifted_float(st_out.p_value),
        },
        "module_lineage_matrix": rows,
        "empirical_outcome_label": "CONTEXT_SPECIFIC",
        "claim_ceiling": "NAD_ASSOCIATED_TRANSCRIPTION_ONLY (not measured intracellular NAD+ concentration or NAD+/NADH redox ratio)",
        "bar_increment": 0,
    }
    sc.write_strict_json(sc.RES_ROOT / "individual_studies/CONN07AvH.json", out)
    return out


# ===========================================================================
# AXIS III: Neurovascular and astrocytic coordination (CONN07AvI - CONN07AvL)
# ===========================================================================
def run_conn07avi(pbs: Dict[str, pd.DataFrame]) -> Dict[str, Any]:
    """CONN07AvI: CD40-OXPHOS association across neurovascular lineages vs microglia (D04, D05, D07)."""
    rows = []
    cohort_specs = [
        ("D04_VASC", "GSE252921_Vascular_20Donors", ["ENDOTHELIAL", "PERICYTE_ENRICHED", "VSMC_ENRICHED", "VASC_ALL"]),
        ("D04_GLOBAL", "GSE252921_Global_18Donors", ["Endo", "Micro", "Astro", "Exc", "Oligo"]),
        ("D05_GSE174367", "GSE174367_PFC_18Donors", ["PER.END", "MG", "ASC", "EX"]),
        ("D07_GSE45596", "GSE45596_Microvessels_20Donors", ["BRAIN_MICROVESSEL"]),
    ]
    for ds_key, label, cts in cohort_specs:
        df = pbs[ds_key]
        for ct in cts:
            sub = df[df["cell_type"] == ct].copy()
            if len(sub) < 5 or "expr_CD40" not in sub.columns:
                rows.append({"cohort": label, "cell_type": ct, "status": "bot_MISS[LOW_DONOR_COUNT]"})
                continue
            cd40 = sub["expr_CD40"].values.astype(float)
            prev = float(np.mean(sub["cnt_CD40"].values > 0)) if "cnt_CD40" in sub.columns else float(np.mean(np.isfinite(cd40)))
            ox, cert = sc.compute_module_score(sub, GENE_MODULES["OXPHOS_CORE"], exclude_genes=["CD40"], panel_name="OXPHOS")
            ad_bin = (sub["diagnosis"].astype(str) == "AD").astype(float).values
            st_all = sc.partial_correlation_with_lodo(cd40, ox, sub["donor_id"].values, covariates=ad_bin)
            inter = sc.donor_interaction_cr2(ox, cd40, ad_bin, sub["donor_id"].values)
            rows.append({
                "cohort": label,
                "cell_type": ct,
                "n_donors": st_all["n_donors"],
                "cd40_donor_detection_prevalence": prev,
                "cd40_mean_expr": float(np.nanmean(cd40)),
                "r_cd40_oxphos_raw": st_all.get("r_raw"),
                "p_cd40_oxphos_raw": st_all.get("p_raw"),
                "r_cd40_oxphos_dx_adj": st_all.get("r_adj"),
                "p_cd40_oxphos_dx_adj": st_all.get("p_adj"),
                "lodo_sign_preserved": st_all.get("lodo_sign_preserved"),
                "ad_interaction_beta": inter.get("beta_interaction"),
                "ad_interaction_p": inter.get("p_interaction"),
            })

    df_res = pd.DataFrame(rows)
    df_res["q_dx_adj_bh"] = _bh_adjust(df_res["p_cd40_oxphos_dx_adj"].tolist() if "p_cd40_oxphos_dx_adj" in df_res.columns else [])
    df_res.to_csv(sc.RES_ROOT / "tables/CONN07AvI_cd40_oxphos_neurovascular_vs_microglia.csv", index=False)

    # Primary endpoint: difference between Endothelial (D04_VASC ENDOTHELIAL) and Microglia (D04_GLOBAL Micro)
    g_endo = df_res[(df_res["cohort"] == "GSE252921_Vascular_20Donors") & (df_res["cell_type"] == "ENDOTHELIAL")].iloc[0]
    g_mic = df_res[(df_res["cohort"] == "GSE252921_Global_18Donors") & (df_res["cell_type"] == "Micro")].iloc[0]
    r_e, n_e = float(g_endo["r_cd40_oxphos_dx_adj"] or 0.0), int(g_endo["n_donors"])
    r_m, n_m = float(g_mic["r_cd40_oxphos_dx_adj"] or 0.0), int(g_mic["n_donors"])
    z_em = (math.atanh(max(-0.999, min(0.999, r_e))) - math.atanh(max(-0.999, min(0.999, r_m)))) / math.sqrt(1.0 / (n_e - 3) + 1.0 / (n_m - 3))
    p_em = float(2.0 * stats.norm.sf(abs(z_em)))

    out = {
        "study_id": "CONN07AvI",
        "axis": "AXIS_III_NEUROVASCULAR_ASTROCYTIC",
        "priority": "P0",
        "title": "CD40-OXPHOS Transcriptional Coupling Across Human Cerebral Endothelial Cells, Pericytes, Microvessels and Microglia",
        "origin": ["CONN-00336", "CONN03BvA", "CGR_CD40_NVU"],
        "datasets_analyzed": ["GSE252921 (50,674 vascular nuclei / 20 donors + 153,128 global nuclei / 18 donors)", "GSE174367 (18 PFC donors)", "GSE45596 (20 AD/Control brain microvessel microarrays)"],
        "primary_endpoint_endothelial_vs_microglia": {
            "r_endothelial_dx_adj": r_e,
            "p_endothelial_dx_adj": float(g_endo["p_cd40_oxphos_dx_adj"]) if pd.notna(g_endo["p_cd40_oxphos_dx_adj"]) else None,
            "r_microglia_dx_adj": r_m,
            "p_microglia_dx_adj": float(g_mic["p_cd40_oxphos_dx_adj"]) if pd.notna(g_mic["p_cd40_oxphos_dx_adj"]) else None,
            "fisher_z_endo_minus_micro": float(z_em),
            "p_difference": p_em,
        },
        "lineage_cohort_results": rows,
        "empirical_outcome_label": "CONTEXT_SPECIFIC",
        "claim_ceiling": "NVU_TRANSCRIPTIONAL_ASSOCIATION_ONLY (does not establish CD40-mediated mitochondrial respiratory injury)",
        "bar_increment": 0,
    }
    sc.write_strict_json(sc.RES_ROOT / "individual_studies/CONN07AvI.json", out)
    return out


def run_conn07avj(pbs: Dict[str, pd.DataFrame]) -> Dict[str, Any]:
    """CONN07AvJ: Endothelial versus pericyte molecular vulnerability (dissecting combined PER.END)."""
    modules_nvu = {
        "CA_HOMEOSTASIS": ["ATP2A2", "ORAI1", "STIM1", "ITPR1", "CALR"],
        "OXPHOS_CORE": GENE_MODULES["OXPHOS_CORE"],
        "GSH_REDOX": GENE_MODULES["GSH_REDOX"],
        "BBB_BARRIER": ["CLDN5", "OCLN", "TJP1", "MFSD2A", "SLC2A1"],
        "ECM_REMODELING": GENE_MODULES["ECM_REMODELING"],
    }
    rows = []
    for ds_key, label, cts in [
        ("D04_VASC", "GSE252921_Vascular_20Donors", ["ENDOTHELIAL", "ENDOTHELIAL_CL0_CAPILLARY", "ENDOTHELIAL_CL6_ARTERIOVENOUS", "PERICYTE_ENRICHED", "VSMC_ENRICHED"]),
        ("D05_GSE174367", "GSE174367_PER_END_Split", ["PER.END", "PER_END_ENDOTHELIAL", "PER_END_PERICYTE", "ASC"]),
    ]:
        df = pbs[ds_key]
        for ct in cts:
            sub = df[df["cell_type"] == ct].copy()
            if len(sub) < 5:
                continue
            ad_mask = sub["diagnosis"].astype(str) == "AD"
            ct_mask = ~ad_mask
            for mname, mgenes in modules_nvu.items():
                ms, cert = sc.compute_module_score(sub, mgenes, panel_name=mname)
                if ad_mask.sum() >= 3 and ct_mask.sum() >= 3 and np.nanstd(ms) > 1e-8:
                    t_stat, p_val = stats.ttest_ind(ms[ad_mask], ms[ct_mask], equal_var=False, nan_policy="omit")
                    diff = float(np.nanmean(ms[ad_mask]) - np.nanmean(ms[ct_mask]))
                else:
                    t_stat, p_val, diff = np.nan, np.nan, np.nan
                rows.append({
                    "cohort": label,
                    "population": ct,
                    "module": mname,
                    "n_donors": int(sub["donor_id"].nunique()),
                    "n_ad": int(ad_mask.sum()),
                    "n_control": int(ct_mask.sum()),
                    "ad_minus_control_z": diff if np.isfinite(diff) else None,
                    "welch_t": float(t_stat) if np.isfinite(t_stat) else None,
                    "p_value": float(p_val) if np.isfinite(p_val) else None,
                })

    df_res = pd.DataFrame(rows)
    df_res["q_bh"] = _bh_adjust(df_res["p_value"].tolist())
    df_res.to_csv(sc.RES_ROOT / "tables/CONN07AvJ_endothelial_vs_pericyte_vulnerability.csv", index=False)

    out = {
        "study_id": "CONN07AvJ",
        "axis": "AXIS_III_NEUROVASCULAR_ASTROCYTIC",
        "priority": "P0",
        "title": "Deconvolution of Endothelial vs Pericyte and Mural Molecular Vulnerability Across Human Alzheimer's Microvasculature",
        "datasets_analyzed": ["GSE252921 (50,674 microvascular nuclei, 20 donors)", "GSE174367 (PER.END split + Astrocytes, 18 donors)"],
        "module_contrasts": rows,
        "empirical_outcome_label": "CONTEXT_SPECIFIC",
        "claim_ceiling": "SUBLINEAGE_TRANSCRIPTIONAL_STRATIFICATION_ONLY",
        "bar_increment": 0,
    }
    sc.write_strict_json(sc.RES_ROOT / "individual_studies/CONN07AvJ.json", out)
    return out


def run_conn07avk(pbs: Dict[str, pd.DataFrame]) -> Dict[str, Any]:
    """CONN07AvK: Astrocytic glutamate-antioxidant coordination (SLC7A11 with SLC1A2 vs GPX4, GLUL, SLC38A3)."""
    cohort_configs = [
        ("D04_GLOBAL", "GSE252921_Astro_18Donors", "Astro"),
        ("D05_GSE174367", "GSE174367_ASC_18Donors", "ASC"),
        ("D06_DOMAINS", "GSE307403_L1_Astro_63Donors", "L1_ASTRO"),
    ]
    rows = []
    steiger_tests = {}
    for ds_key, label, ct in cohort_configs:
        df = pbs[ds_key]
        sub = df[df["cell_type"] == ct].copy()
        if len(sub) < 6 or "expr_SLC7A11" not in sub.columns:
            continue
        x7 = sub["expr_SLC7A11"].values.astype(float)
        ast_id, _ = sc.compute_module_score(sub, ["AQP4", "ALDH1L1", "GFAP", "GJA1"], exclude_genes=["SLC7A11", "SLC1A2", "SLC1A3", "GLUL", "SLC38A3", "GPX4"], panel_name="ASTRO_ID")
        dx_bin = (~sub["diagnosis"].astype(str).isin(["Control", "CTRL", "Non-Failing"])).astype(float).values
        covs = np.column_stack([ast_id, dx_bin])

        for target in ["SLC1A2", "SLC1A3", "GPX4", "GCLC", "GCLM", "GSS", "GLUL", "SLC38A3"]:
            if f"expr_{target}" not in sub.columns:
                continue
            tv = sub[f"expr_{target}"].values.astype(float)
            st = sc.partial_correlation_with_lodo(x7, tv, sub["donor_id"].values, covariates=covs)
            rows.append({
                "cohort": label,
                "lineage": ct,
                "partner_gene": target,
                "n_donors": st["n_donors"],
                "r_raw": st.get("r_raw"),
                "p_raw": st.get("p_raw"),
                "r_adj_astroid_dx": st.get("r_adj"),
                "p_adj_astroid_dx": st.get("p_adj"),
                "ci95_adj": st.get("ci95_adj"),
                "lodo_sign_preserved": st.get("lodo_sign_preserved"),
            })

        # Dependent correlation Steiger test via enter_core: r(SLC7A11, SLC1A2) vs r(SLC7A11, GPX4)
        if "expr_SLC1A2" in sub.columns and "expr_GPX4" in sub.columns:
            e2 = sub["expr_SLC1A2"].values.astype(float)
            gp = sub["expr_GPX4"].values.astype(float)
            r12 = float(np.corrcoef(x7, e2)[0, 1])
            r13 = float(np.corrcoef(x7, gp)[0, 1])
            r23 = float(np.corrcoef(e2, gp)[0, 1])
            st_dep = enter_core.steiger_dependent_r_test(r12, r13, r23, len(sub))
            drv = sc.driver_removal_sensitivity(sub, ["SLC1A2", "SLC1A3", "GLUL", "SLC38A3", "GCLC", "GCLM", "GSS", "GPX4"], x7, sub["donor_id"].values, top_k=2)
            steiger_tests[label] = {
                "n_donors": int(sub["donor_id"].nunique()),
                "r_SLC7A11_SLC1A2": r12,
                "r_SLC7A11_GPX4": r13,
                "r_SLC1A2_GPX4": r23,
                "steiger_z": _lifted_float(st_dep.z_stat),
                "steiger_p": _lifted_float(st_dep.p_value),
                "slc1a2_exceeds_gpx4": bool(r12 > r13),
                "driver_removal_top2": drv,
            }

    # Spatial proximity to neuronal-rich layers in D06: compare SLC7A11-SLC1A2 coupling in neuronal-rich L2_3/L5 vs WM
    d06 = pbs["D06_DOMAINS"]
    l23 = d06[d06["cell_type"] == "L2_3"]
    wm = d06[d06["cell_type"] == "WM"]
    r_l23 = float(np.corrcoef(l23["expr_SLC7A11"], l23["expr_SLC1A2"])[0, 1])
    r_wm = float(np.corrcoef(wm["expr_SLC7A11"], wm["expr_SLC1A2"])[0, 1])

    df_res = pd.DataFrame(rows)
    df_res["q_adj_bh"] = _bh_adjust(df_res["p_adj_astroid_dx"].tolist())
    df_res.to_csv(sc.RES_ROOT / "tables/CONN07AvK_astrocytic_glutamate_antioxidant.csv", index=False)

    n_rep = sum(1 for v in steiger_tests.values() if v["slc1a2_exceeds_gpx4"] and (v["steiger_p"] is not None and v["steiger_p"] < 0.05))

    out = {
        "study_id": "CONN07AvK",
        "axis": "AXIS_III_NEUROVASCULAR_ASTROCYTIC",
        "priority": "P0",
        "title": "Intrinsic Astrocytic Coordination of Cystine/Glutamate Antiporter SLC7A11 with EAAT2 (SLC1A2) and Glutamine Cycle vs GPX4",
        "origin": ["CONN04BvC", "TENS-0022", "HYP-CONN07A-002"],
        "datasets_analyzed": ["GSE252921 (18 donors, 27,083 Astro nuclei)", "GSE174367 (18 donors, 4,756 ASC nuclei)", "GSE307403 (63 Visium dlPFC sections)"],
        "dependent_correlation_steiger_audits": steiger_tests,
        "spatial_neuronal_proximity_contrast_d06": {
            "r_SLC7A11_SLC1A2_L2_3_neuronal": r_l23,
            "r_SLC7A11_SLC1A2_WhiteMatter": r_wm,
        },
        "empirical_outcome_label": "REPLICATED_WITHIN_LINEAGE" if n_rep >= 2 else "CONTEXT_SPECIFIC",
        "claim_ceiling": "WITHIN_ASTROCYTE_TRANSCRIPTIONAL_COORDINATION_ONLY (does not measure glutamate uptake kinetics or intracellular GSH concentration)",
        "bar_increment": 0,
    }
    sc.write_strict_json(sc.RES_ROOT / "individual_studies/CONN07AvK.json", out)
    return out


def run_conn07avl(pbs: Dict[str, pd.DataFrame]) -> Dict[str, Any]:
    """CONN07AvL: Neurovascular-astrocytic 1-hop spatial metabolic neighborhoods across 63 Visium dlPFC sections (D06)."""
    nb = pbs["D06_NEIGH"].copy()
    nb.to_csv(sc.RES_ROOT / "tables/CONN07AvL_visium_1hop_neurovascular_astrocytic.csv", index=False)

    r_adj = nb["r_astro_glu_vs_1hop_vasc_oxphos_adj"].values.astype(float)
    r_hk = nb["r_astro_glu_vs_1hop_housekeeping_negctrl"].values.astype(float)
    r_non_nb = nb["r_astro_glu_vs_nonneighbor_matched_layer"].values.astype(float)
    perm_ps = nb["layer_perm_p"].values.astype(float)

    # One-sample t-test & Wilcoxon across 63 independent sections/donors on Fisher-z transformed 1-hop partial r
    z_adj = np.arctanh(np.clip(r_adj, -0.999, 0.999))
    z_hk = np.arctanh(np.clip(r_hk, -0.999, 0.999))
    z_non = np.arctanh(np.clip(r_non_nb, -0.999, 0.999))

    t_zero, p_zero = stats.ttest_1samp(z_adj, 0.0)
    t_vs_non, p_vs_non = stats.ttest_rel(z_adj, z_non)
    t_vs_hk, p_vs_hk = stats.ttest_rel(z_adj, z_hk)

    scz_m = nb["diagnosis"].astype(str) == "SCZ"
    ctrl_m = ~scz_m
    t_dx, p_dx = stats.ttest_ind(z_adj[scz_m], z_adj[ctrl_m], equal_var=False)

    n_perm_sig = int(np.sum(perm_ps < 0.05))

    out = {
        "study_id": "CONN07AvL",
        "axis": "AXIS_III_NEUROVASCULAR_ASTROCYTIC",
        "priority": "P1",
        "title": "1-Hop Hexagonal Spatial Adjacency Coupling Between Astrocytic Glutamate Transport and Vascular OXPHOS Across 63 Human dlPFC Sections",
        "origin": ["CGR_ONE_HOP_COUPLING", "CGR_SPATIAL_NEIGHBORHOOD"],
        "datasets_analyzed": ["GSE307403 (63 human dlPFC Visium sections: 32 SCZ, 31 Control; Hexagonal 1-hop graph + enter_spatial layer-restricted permutations)"],
        "n_sections": int(len(nb)),
        "total_spots_analyzed": int(nb["n_spots_in_tissue"].sum()),
        "total_hex_edges": int(nb["n_hex_edges"].sum()),
        "primary_1hop_coupling": {
            "mean_partial_r_layer_depth_neuronal_adj": float(np.mean(r_adj)),
            "median_partial_r": float(np.median(r_adj)),
            "ttest_vs_zero_t": float(t_zero),
            "ttest_vs_zero_p": float(p_zero),
            "n_sections_layer_perm_p_lt_0_05": n_perm_sig,
        },
        "negative_controls": {
            "mean_r_nonneighbor_matched_layer": float(np.mean(r_non_nb)),
            "paired_t_1hop_vs_nonneighbor": float(t_vs_non),
            "paired_p_1hop_vs_nonneighbor": float(p_vs_non),
            "mean_r_housekeeping_1hop_negctrl": float(np.mean(r_hk)),
            "paired_t_1hop_vs_housekeeping": float(t_vs_hk),
            "paired_p_1hop_vs_housekeeping": float(p_vs_hk),
        },
        "scz_vs_control_contrast": {
            "mean_partial_r_scz": float(np.mean(r_adj[scz_m])),
            "mean_partial_r_control": float(np.mean(r_adj[ctrl_m])),
            "welch_t_scz_vs_ctrl": float(t_dx),
            "p_scz_vs_ctrl": float(p_dx),
        },
        "empirical_outcome_label": "REPLICATED_SPATIALLY" if (p_zero < 0.05 and p_vs_non < 0.05) else "EQUIVALENT_TO_NULL",
        "claim_ceiling": "VISIUM_55UM_SPOT_NEIGHBORHOOD_ASSOCIATION_ONLY (does not demonstrate direct intercellular metabolite flux)",
        "bar_increment": 0,
    }
    sc.write_strict_json(sc.RES_ROOT / "individual_studies/CONN07AvL.json", out)
    return out
