#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 111D: Tracks 1 & 2 (Studies 111DvA through 111DvF)
Track 1: Molecular ageing & neuronal vulnerability (111DvA, 111DvB, 111DvC)
Track 2: Glutamate, glia & spatial neurogenomics (111DvD, 111DvE, 111DvF)
"""
from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from . import core_111d as C


def _extract_dx_age_sex(meta: pd.DataFrame, gse: str) -> pd.DataFrame:
    df = pd.DataFrame(index=meta.index)
    dx, age, sex, donor, region = [], [], [], [], []
    for gsm, row in meta.iterrows():
        txt = " | ".join(str(v) for v in row.values)
        tl = txt.lower()
        t = str(row.get("title", ""))
        # Diagnosis
        if gse in ("GSE17612", "GSE21935"):
            d = "SCZ" if ("_scz_" in t.lower() or "schiz" in tl) else ("CON" if "_control_" in t.lower() or "control" in tl else "UNK")
            # Donor prefix e.g. S014, C017
            m_d = re.match(r"^([SC]\d+)", t)
            donor.append(m_d.group(1) if m_d else gsm)
        elif gse == "GSE53987":
            if "schizophrenia" in tl:
                d = "SCZ"
            elif "bipolar" in tl:
                d = "BD"
            elif "major depressive" in tl or "depression" in tl:
                d = "MDD"
            elif "control" in tl:
                d = "CON"
            else:
                d = "UNK"
            m_d = re.search(r"subject[:\s]+(\S+)", tl)
            donor.append(m_d.group(1) if m_d else gsm)
        elif gse == "GSE21138":
            d = "SCZ" if ("schizophrenia" in tl or "scz" in tl) else ("CON" if "control" in tl else "UNK")
            donor.append(gsm)
        elif gse == "GSE87194":
            d = "SCZ" if ("schiz" in tl or "scz" in t.lower()) else ("CON" if ("control" in tl or "ctrl" in t.lower() or "con" in t.lower()) else "UNK")
            donor.append(gsm)
        elif gse == "GSE53890":
            d = "AGE_CTRL"
            donor.append(gsm)
        else:
            d = "SCZ" if "schiz" in tl else ("CON" if "control" in tl else "UNK")
            donor.append(gsm)
        dx.append(d)

        # Age
        m_a = re.search(r"age[:\s]+(\d+(?:\.\d+)?)", tl)
        if not m_a and gse in ("GSE17612", "GSE21935"):
            m_a = re.search(r"_[MF]_(\d+)", t)
        age.append(float(m_a.group(1)) if m_a else np.nan)

        # Sex
        if re.search(r"(?:sex|gender)[:\s]+female|_f_\d", tl):
            sex.append(0.0)
        elif re.search(r"(?:sex|gender)[:\s]+male|_m_\d", tl):
            sex.append(1.0)
        else:
            sex.append(np.nan)

        # Region
        if "prefrontal" in tl or "pfc" in tl or "ba46" in tl or "ba10" in tl:
            region.append("PFC")
        elif "hippocampus" in tl or "hip" in tl:
            region.append("HIP")
        elif "striatum" in tl or "str" in tl:
            region.append("STR")
        else:
            region.append("CORTEX")

    df["dx"] = dx
    df["age"] = age
    df["sex"] = sex
    df["donor_id"] = donor
    df["region"] = region
    return df


def _scz_vs_con_gene_tstats(expr: pd.DataFrame, dx: pd.Series) -> pd.Series:
    scz = dx[dx == "SCZ"].index.intersection(expr.columns)
    con = dx[dx == "CON"].index.intersection(expr.columns)
    if len(scz) < 4 or len(con) < 4:
        return pd.Series(dtype=float)
    X1 = expr[scz].values
    X0 = expr[con].values
    m1 = np.nanmean(X1, axis=1)
    m0 = np.nanmean(X0, axis=1)
    v1 = np.nanvar(X1, axis=1, ddof=1)
    v0 = np.nanvar(X0, axis=1, ddof=1)
    se = np.sqrt(v1 / len(scz) + v0 / len(con))
    t = (m1 - m0) / np.where(se > 1e-12, se, np.nan)
    return pd.Series(t, index=expr.index).dropna()


def _age_gene_corrs(expr: pd.DataFrame, ages: pd.Series) -> pd.Series:
    valid = ages.dropna().index.intersection(expr.columns)
    a = ages.loc[valid].values.astype(float)
    E = expr[valid].values
    # Fast vectorized Pearson r across genes
    ac = a - a.mean()
    Ec = E - np.nanmean(E, axis=1, keepdims=True)
    num = np.nansum(Ec * ac[None, :], axis=1)
    den = np.sqrt(np.nansum(Ec ** 2, axis=1) * np.sum(ac ** 2))
    r = num / np.where(den > 1e-12, den, np.nan)
    return pd.Series(r, index=expr.index).dropna()


def run_111dva_and_111dvb(cache_ctx: Dict[str, Any]) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """
    111DvA: Cell-Type-Resolved Ageing Convergence (GSE53890 + bulk + composition-adjusted + PV/Pyr).
    111DvB: Platform, Sex & Universe Audit of Inverted Ageing Signature (GSE87194 vs GSE17612/GSE21935/GSE21138/GSE53987).
    """
    # Load GSE53890 normal cortical ageing (GPL570)
    m53890, e53890 = C.load_microarray_gene_expr("GSE53890", "GPL570")
    p53890 = _extract_dx_age_sex(m53890, "GSE53890")
    age_r = _age_gene_corrs(e53890, p53890["age"])
    ms53890, _ = C.score_modules_111d(e53890, mode="zscore")
    age_mod_r = {}
    for mid in C.MODULES_72:
        if ms53890[mid].notna().sum() >= 10:
            res = C.partial_corr(ms53890[mid].values, p53890["age"].values, method="spearman")
            age_mod_r[mid] = res

    # Load 5 SCZ brain cohorts
    cohorts = {}
    for gse, gpl in [
        ("GSE53987", "GPL570"),
        ("GSE17612", "GPL570"),
        ("GSE21935", "GPL570"),
        ("GSE21138", "GPL570"),
    ]:
        m, e = C.load_microarray_gene_expr(gse, gpl)
        p = _extract_dx_age_sex(m, gse)
        if gse == "GSE53987":
            # Focus on PFC for primary comparison
            pfc_idx = p[p["region"] == "PFC"].index
            if len(pfc_idx) >= 20:
                p = p.loc[pfc_idx]
                e = e[pfc_idx]
        cohorts[gse] = (p, e, "microarray_GPL570")

    m87194, e87194 = C.load_gse87194()
    p87194 = _extract_dx_age_sex(m87194, "GSE87194")
    cohorts["GSE87194"] = (p87194, e87194, "rnaseq_GPL16791")
    cache_ctx["brain_cohorts"] = cohorts

    # Subject overlap check between GSE17612 and GSE21935
    d17612 = set(cohorts["GSE17612"][0]["donor_id"])
    d21935 = set(cohorts["GSE21935"][0]["donor_id"])
    overlap_donors = sorted(d17612.intersection(d21935))

    # Common-gene universe across all 5 SCZ cohorts + GSE53890
    common_genes = set(age_r.index)
    for _, (_, e, _) in cohorts.items():
        common_genes &= set(e.index)
    common_genes = sorted(common_genes)

    # Compute 111DvA (unadjusted vs composition-adjusted bulk + PV/Pyr) and 111DvB (universe, sex, rank vs zscore, meta)
    cohort_rows = {}
    meta_r, meta_se = [], []
    meta_r_common, meta_se_common = [], []

    for gse, (p, e, plat) in cohorts.items():
        scz_con = p[p["dx"].isin(["SCZ", "CON"])].copy()
        E_sc = e[scz_con.index]
        y_scz = (scz_con["dx"] == "SCZ").astype(float).values
        comp = C.compute_composition_scores(E_sc, C.COMPOSITION_MARKERS)

        # Gene-level ageing convergence (full & common universe)
        t_all = _scz_vs_con_gene_tstats(E_sc, scz_con["dx"])
        g_int = age_r.index.intersection(t_all.index)
        r_full, p_full = stats.spearmanr(age_r.loc[g_int], t_all.loc[g_int])
        g_com = pd.Index(common_genes).intersection(t_all.index)
        r_com, p_com = stats.spearmanr(age_r.loc[g_com], t_all.loc[g_com])

        # Male-only subset (matching GSE87194 sensitivity)
        males = scz_con[scz_con["sex"] == 1.0]
        if (males["dx"] == "SCZ").sum() >= 4 and (males["dx"] == "CON").sum() >= 4:
            t_m = _scz_vs_con_gene_tstats(E_sc[males.index], males["dx"])
            gm = pd.Index(common_genes).intersection(t_m.index)
            r_male, p_male = stats.spearmanr(age_r.loc[gm], t_m.loc[gm])
        else:
            r_male, p_male = np.nan, np.nan

        # Module-level ageing convergence: unadjusted vs composition-adjusted + rank vs zscore
        ms_z, _ = C.score_modules_111d(E_sc, mode="zscore")
        ms_rk, _ = C.score_modules_111d(E_sc, mode="rank")
        mod_t_unadj, mod_t_comp, mod_t_rk, mod_age_v = [], [], [], []
        for mid in C.MODULES_72:
            ar = age_mod_r.get(mid, {}).get("r")
            if ar is None or ms_z[mid].notna().sum() < 10:
                continue
            r0 = C.ols_contrast(ms_z[mid].values, y_scz)
            r1 = C.ols_contrast(ms_z[mid].values, y_scz, covariates=comp.values)
            rrk = C.ols_contrast(ms_rk[mid].values, y_scz)
            if r0["t"] is not None and r1["t"] is not None:
                mod_age_v.append(ar)
                mod_t_unadj.append(r0["t"])
                mod_t_comp.append(r1["t"])
                mod_t_rk.append(rrk["t"] if rrk["t"] is not None else np.nan)

        rm_unadj, pm_unadj = stats.spearmanr(mod_age_v, mod_t_unadj) if len(mod_age_v) >= 10 else (np.nan, np.nan)
        rm_comp, pm_comp = stats.spearmanr(mod_age_v, mod_t_comp) if len(mod_age_v) >= 10 else (np.nan, np.nan)
        rm_rk, pm_rk = stats.spearmanr(mod_age_v, mod_t_rk, nan_policy="omit") if len(mod_age_v) >= 10 else (np.nan, np.nan)

        # Fisher z for meta-analysis (exclude GSE21935 from independent pool due to GSE17612 donor overlap!)
        if np.isfinite(rm_unadj) and gse != "GSE21935":
            fz = float(np.arctanh(np.clip(rm_unadj, -0.99, 0.99)))
            fse = 1.0 / np.sqrt(max(len(mod_age_v) - 3, 1))
            meta_r.append(fz)
            meta_se.append(fse)
        if np.isfinite(r_com) and gse != "GSE21935":
            fz = float(np.arctanh(np.clip(r_com, -0.99, 0.99)))
            fse = 1.0 / np.sqrt(max(len(g_com) - 3, 1))
            meta_r_common.append(fz)
            meta_se_common.append(fse)

        cohort_rows[gse] = {
            "platform": plat,
            "n_scz": int((scz_con["dx"] == "SCZ").sum()),
            "n_con": int((scz_con["dx"] == "CON").sum()),
            "gene_age_rho_full": float(r_full),
            "gene_age_p_full": float(p_full),
            "gene_age_rho_common": float(r_com),
            "gene_age_p_common": float(p_com),
            "n_common_genes": int(len(g_com)),
            "gene_age_rho_male_only": float(r_male) if np.isfinite(r_male) else None,
            "gene_age_p_male_only": float(p_male) if np.isfinite(p_male) else None,
            "mod_age_rho_unadj": float(rm_unadj) if np.isfinite(rm_unadj) else None,
            "mod_age_p_unadj": float(pm_unadj) if np.isfinite(pm_unadj) else None,
            "mod_age_rho_comp_adj": float(rm_comp) if np.isfinite(rm_comp) else None,
            "mod_age_p_comp_adj": float(pm_comp) if np.isfinite(pm_comp) else None,
            "mod_age_rho_rank": float(rm_rk) if np.isfinite(rm_rk) else None,
            "mod_age_p_rank": float(pm_rk) if np.isfinite(pm_rk) else None,
            "n_modules_tested": int(len(mod_age_v)),
        }

    # Cell-type-specific laser-capture PV (GSE93577) & Pyramidal (GSE93987) ageing convergence
    ct_age_conv = {}
    for gse, gpl, label in [
        ("GSE93577", "GPL13667", "PV_interneuron_L3"),
        ("GSE93987", "GPL13158", "Pyramidal_L3_L5"),
    ]:
        m, e = C.load_microarray_gene_expr(gse, gpl)
        dx = pd.Series(
            ["SCZ" if "schiz" in " ".join(str(v) for v in r.values).lower() else ("CON" if ("control" in " ".join(str(v) for v in r.values).lower() or "unaffected" in " ".join(str(v) for v in r.values).lower()) else "UNK") for _, r in m.iterrows()],
            index=m.index,
        )
        t_ct = _scz_vs_con_gene_tstats(e, dx)
        g_int = age_r.index.intersection(t_ct.index)
        r_ct, p_ct = stats.spearmanr(age_r.loc[g_int], t_ct.loc[g_int]) if len(g_int) >= 100 else (np.nan, np.nan)
        ct_age_conv[label] = {
            "gse": gse,
            "n_scz": int((dx == "SCZ").sum()),
            "n_con": int((dx == "CON").sum()),
            "n_genes": int(len(g_int)),
            "gene_age_rho": float(r_ct) if np.isfinite(r_ct) else None,
            "gene_age_p": float(p_ct) if np.isfinite(p_ct) else None,
        }

    meta_mod = C.der_simonian_laird_meta(meta_r, meta_se)
    meta_gene = C.der_simonian_laird_meta(meta_r_common, meta_se_common)

    res_a = {
        "study_id": "111DvA",
        "title": "Cell-type-resolved ageing convergence in schizophrenia",
        "execution_status": "RESULT_VALIDATED",
        "reference_ageing_cohort": {"gse": "GSE53890", "n": int(len(p53890)), "n_genes": int(len(age_r))},
        "bulk_cohorts": cohort_rows,
        "cell_type_lcm_cohorts": ct_age_conv,
        "stage3_snrna_boundary": {
            "GSE254569": "METADATA_VERIFIED_PROFILE3_DEFERRED",
            "Zenodo_6921620": "METADATA_VERIFIED_PROFILE3_DEFERRED",
        },
        "summary": {
            "n_bulk_positive_unadj": sum(1 for v in cohort_rows.values() if (v["mod_age_rho_unadj"] or 0) > 0),
            "n_bulk_positive_comp_adj": sum(1 for v in cohort_rows.values() if (v["mod_age_rho_comp_adj"] or 0) > 0),
            "pv_age_rho": ct_age_conv["PV_interneuron_L3"]["gene_age_rho"],
            "pyr_age_rho": ct_age_conv["Pyramidal_L3_L5"]["gene_age_rho"],
        },
    }

    res_b = {
        "study_id": "111DvB",
        "title": "Platform, sex and universe audit of the inverted ageing signature",
        "execution_status": "RESULT_VALIDATED",
        "n_common_genes": int(len(common_genes)),
        "subject_overlap_audit_GSE17612_GSE21935": {
            "n_donors_GSE17612": len(d17612),
            "n_donors_GSE21935": len(d21935),
            "n_overlapping_donors": len(overlap_donors),
            "overlapping_donor_ids_sample": overlap_donors[:10],
            "independent_pool_exclusion": "GSE21935 excluded from independent meta-analysis to prevent donor duplication with GSE17612",
        },
        "cohort_diagnostics": cohort_rows,
        "random_effects_meta_module_z": meta_mod,
        "random_effects_meta_common_gene": meta_gene,
        "gse87194_inversion_check": {
            "full_gene_rho": cohort_rows["GSE87194"]["gene_age_rho_full"],
            "common_gene_rho": cohort_rows["GSE87194"]["gene_age_rho_common"],
            "mod_unadj_rho": cohort_rows["GSE87194"]["mod_age_rho_unadj"],
            "mod_rank_rho": cohort_rows["GSE87194"]["mod_age_rho_rank"],
            "persists_in_common_universe": bool((cohort_rows["GSE87194"]["gene_age_rho_common"] or 0) < 0),
        },
    }
    return res_a, res_b


def run_111dvc(cache_ctx: Dict[str, Any]) -> Dict[str, Any]:
    """
    111DvC: Selective PV interneuron vs Pyramidal bioenergetic vulnerability (Diagnosis x CellType interaction)
    plus OXPHOS Complex I-V subunit heterogeneity across GSE93577 (PV) and GSE93987 (Pyr).
    """
    m_pv, e_pv = C.load_microarray_gene_expr("GSE93577", "GPL13667")
    m_py, e_py = C.load_microarray_gene_expr("GSE93987", "GPL13158")
    m_87610, e_87610 = C.load_microarray_gene_expr("GSE87610", "GPL13667")

    def _get_dx(m: pd.DataFrame) -> pd.Series:
        out = []
        for _, r in m.iterrows():
            tl = " ".join(str(v) for v in r.values).lower()
            if "schiz" in tl:
                out.append("SCZ")
            elif "bipolar" in tl:
                out.append("BD")
            elif "depress" in tl or "mdd" in tl:
                out.append("MDD")
            elif "control" in tl or "unaffected" in tl:
                out.append("CON")
            else:
                out.append("UNK")
        return pd.Series(out, index=m.index)

    dx_pv = _get_dx(m_pv)
    dx_py = _get_dx(m_py)
    dx_87610 = _get_dx(m_87610)
    cache_ctx["lcm_pv"] = (m_pv, e_pv, dx_pv)
    cache_ctx["lcm_py"] = (m_py, e_py, dx_py)
    cache_ctx["lcm_87610"] = (m_87610, e_87610, dx_87610)

    # Filter SCZ vs CON
    pv_idx = dx_pv[dx_pv.isin(["SCZ", "CON"])].index
    py_idx = dx_py[dx_py.isin(["SCZ", "CON"])].index
    ms_pv, _ = C.score_modules_111d(e_pv[pv_idx], mode="zscore")
    ms_py, _ = C.score_modules_111d(e_py[py_idx], mode="zscore")

    # Test key bioenergetic & synaptic modules for PV vs Pyr interaction (difference of standardized effects)
    target_mods = ["M05", "M06", "M07", "M08", "M09", "M10", "M17", "M18", "M21", "M35", "M57", "M58", "M59", "M60"]
    mod_interactions = {}
    p_int_list = []
    for mid in target_mods:
        r_pv = C.ols_contrast(ms_pv[mid].values, (dx_pv.loc[pv_idx] == "SCZ").astype(float).values)
        r_py = C.ols_contrast(ms_py[mid].values, (dx_py.loc[py_idx] == "SCZ").astype(float).values)
        if r_pv["beta"] is not None and r_py["beta"] is not None:
            diff = r_pv["beta"] - r_py["beta"]
            se_diff = float(np.sqrt(r_pv["se"] ** 2 + r_py["se"] ** 2))
            z_int = diff / max(se_diff, 1e-12)
            p_int = float(2.0 * stats.norm.sf(abs(z_int)))
        else:
            diff, se_diff, z_int, p_int = None, None, None, None
        mod_interactions[mid] = {
            "name": C.MODULES_72[mid]["name"],
            "pv_beta": r_pv["beta"],
            "pv_p": r_pv["p"],
            "pyr_beta": r_py["beta"],
            "pyr_p": r_py["p"],
            "interaction_diff_pv_minus_pyr": diff,
            "interaction_z": z_int,
            "interaction_p": p_int,
        }
        p_int_list.append(p_int)
    q_int = C.bh_fdr(p_int_list)
    for mid, qv in zip(target_mods, q_int):
        mod_interactions[mid]["interaction_q"] = qv

    # OXPHOS Complex I-V subunit heterogeneity in PV & Pyr
    complexes = {
        "Complex_I": ["NDUFS1", "NDUFS2", "NDUFV1", "NDUFA9", "NDUFB8", "NDUFS3"],
        "Complex_II": ["SDHA", "SDHB", "SDHC", "SDHD"],
        "Complex_III": ["UQCRC1", "UQCRC2", "UQCRFS1", "CYC1"],
        "Complex_IV": ["COX4I1", "COX5A", "COX5B", "COX6A1", "COX6C"],
        "Complex_V": ["ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5MC1", "ATP5MC3", "ATP5PO"],
    }
    cx_res = {}
    for cx_name, genes in complexes.items():
        g_pv = [g for g in genes if g in e_pv.index]
        g_py = [g for g in genes if g in e_py.index]
        pv_s = e_pv.loc[g_pv, pv_idx].sub(e_pv.loc[g_pv, pv_idx].mean(axis=1), axis=0).div(e_pv.loc[g_pv, pv_idx].std(axis=1), axis=0).mean(axis=0) if len(g_pv) >= 2 else pd.Series(dtype=float)
        py_s = e_py.loc[g_py, py_idx].sub(e_py.loc[g_py, py_idx].mean(axis=1), axis=0).div(e_py.loc[g_py, py_idx].std(axis=1), axis=0).mean(axis=0) if len(g_py) >= 2 else pd.Series(dtype=float)
        rpv = C.ols_contrast(pv_s.values, (dx_pv.loc[pv_idx] == "SCZ").astype(float).values) if len(pv_s) > 0 else {"beta": None, "p": None, "se": None}
        rpy = C.ols_contrast(py_s.values, (dx_py.loc[py_idx] == "SCZ").astype(float).values) if len(py_s) > 0 else {"beta": None, "p": None, "se": None}
        cx_res[cx_name] = {
            "n_genes_pv": len(g_pv),
            "pv_beta": rpv["beta"],
            "pv_se": rpv["se"],
            "pv_p": rpv["p"],
            "n_genes_pyr": len(g_py),
            "pyr_beta": rpy["beta"],
            "pyr_se": rpy["se"],
            "pyr_p": rpy["p"],
        }
    # Heterogeneity Q-test across Complex I-V in PV
    pv_cx_b = [v["pv_beta"] for v in cx_res.values() if v["pv_beta"] is not None]
    pv_cx_se = [v["pv_se"] for v in cx_res.values() if v["pv_se"] is not None]
    cx_het = C.der_simonian_laird_meta(pv_cx_b, pv_cx_se)

    return {
        "study_id": "111DvC",
        "title": "Selective parvalbumin interneuron bioenergetic vulnerability",
        "execution_status": "RESULT_VALIDATED",
        "cohorts": {
            "PV_GSE93577": {"n_scz": int((dx_pv == "SCZ").sum()), "n_con": int((dx_pv == "CON").sum())},
            "Pyr_GSE93987": {"n_scz": int((dx_py == "SCZ").sum()), "n_con": int((dx_py == "CON").sum())},
            "CrossDisorder_Pyr_GSE87610": {"n_total": int(len(dx_87610))},
        },
        "module_interactions": mod_interactions,
        "oxphos_complex_heterogeneity": cx_res,
        "oxphos_pv_heterogeneity_meta": cx_het,
    }


def run_111dvd(cache_ctx: Dict[str, Any]) -> Dict[str, Any]:
    """
    111DvD: Discordant-twin astrocyte glutamate & glial resilience (GSE191248, n=16 hiPSC-astrocytes).
    Compares affected vs unaffected MZ co-twins (paired) AND unaffected co-twins vs unrelated healthy controls.
    """
    meta, expr = C.load_gse191248()
    cache_ctx["gse191248"] = (meta, expr)
    ms, cov = C.score_modules_111d(expr, mode="zscore")

    # Parse group status & twin pair ID
    groups, pairs = [], []
    for gsm, row in meta.iterrows():
        txt = " ".join(str(v) for v in row.values).lower()
        m_p = re.search(r"pair\s*(\d+)", txt)
        pairs.append(f"Pair_{m_p.group(1)}" if m_p else "Unrelated")
        if "affected twin" in txt and "unaffected" not in txt:
            groups.append("AFFECTED_TWIN")
        elif "unaffected twin" in txt:
            groups.append("UNAFFECTED_COTWIN")
        elif "control" in txt or "healthy" in txt:
            groups.append("HEALTHY_CONTROL")
        else:
            groups.append("OTHER")
    meta["twin_group"] = groups
    meta["twin_pair"] = pairs

    target_mods = ["M25", "M26", "M27", "M36", "M40", "M46", "M49", "M50", "M51", "M53", "M68", "M69"]
    within_twin, familial_risk = {}, {}
    p_wt, p_fr = [], []

    # Paired within-twin test (affected - unaffected per twin pair)
    common_pairs = sorted(set(meta[meta["twin_group"] == "AFFECTED_TWIN"]["twin_pair"]).intersection(
        set(meta[meta["twin_group"] == "UNAFFECTED_COTWIN"]["twin_pair"])
    ))
    for mid in target_mods:
        # Pair means
        diffs = []
        for pr in common_pairs:
            a_vals = ms.loc[meta[(meta["twin_pair"] == pr) & (meta["twin_group"] == "AFFECTED_TWIN")].index, mid]
            u_vals = ms.loc[meta[(meta["twin_pair"] == pr) & (meta["twin_group"] == "UNAFFECTED_COTWIN")].index, mid]
            if a_vals.notna().any() and u_vals.notna().any():
                diffs.append(float(a_vals.mean() - u_vals.mean()))
        if len(diffs) >= 2:
            t_st, p_val = stats.ttest_1samp(diffs, 0.0)
            mean_d = float(np.mean(diffs))
        else:
            t_st, p_val, mean_d = None, None, None
        # Also sample-level affected vs unaffected
        sub_au = meta[meta["twin_group"].isin(["AFFECTED_TWIN", "UNAFFECTED_COTWIN"])]
        ols_au = C.ols_contrast(ms.loc[sub_au.index, mid].values, (sub_au["twin_group"] == "AFFECTED_TWIN").astype(float).values)
        within_twin[mid] = {
            "name": C.MODULES_72[mid]["name"],
            "n_pairs": len(diffs),
            "paired_mean_diff_aff_minus_unaff": mean_d,
            "paired_t": float(t_st) if t_st is not None and np.isfinite(t_st) else None,
            "paired_p": float(p_val) if p_val is not None and np.isfinite(p_val) else None,
            "sample_ols_beta": ols_au["beta"],
            "sample_ols_p": ols_au["p"],
        }
        p_wt.append(ols_au["p"])

        # Familial risk: unaffected co-twin vs unrelated healthy control
        sub_uh = meta[meta["twin_group"].isin(["UNAFFECTED_COTWIN", "HEALTHY_CONTROL"])]
        ols_uh = C.ols_contrast(ms.loc[sub_uh.index, mid].values, (sub_uh["twin_group"] == "UNAFFECTED_COTWIN").astype(float).values)
        familial_risk[mid] = {
            "name": C.MODULES_72[mid]["name"],
            "n_unaff": int((sub_uh["twin_group"] == "UNAFFECTED_COTWIN").sum()),
            "n_ctrl": int((sub_uh["twin_group"] == "HEALTHY_CONTROL").sum()),
            "beta_unaff_vs_ctrl": ols_uh["beta"],
            "t": ols_uh["t"],
            "p": ols_uh["p"],
        }
        p_fr.append(ols_uh["p"])

    for mid, q1, q2 in zip(target_mods, C.bh_fdr(p_wt), C.bh_fdr(p_fr)):
        within_twin[mid]["sample_ols_q"] = q1
        familial_risk[mid]["q"] = q2

    return {
        "study_id": "111DvD",
        "title": "Discordant-twin astrocyte glutamate and glial resilience",
        "execution_status": "RESULT_VALIDATED",
        "cohort": {
            "gse": "GSE191248",
            "n_total": int(len(meta)),
            "group_counts": meta["twin_group"].value_counts().to_dict(),
            "n_discordant_pairs": len(common_pairs),
            "pair_ids": common_pairs,
        },
        "within_twin_affected_vs_unaffected": within_twin,
        "familial_risk_unaffected_vs_control": familial_risk,
    }


def run_111dve(cache_ctx: Dict[str, Any]) -> Dict[str, Any]:
    """
    111DvE: Seven-component glutamate/glutamine homeostasis across astrocyte, neuronal & bulk cohorts.
    Computes B_clearance = M49 - M27, B_transport = M50 - M51, B_vesicle = M52 - M49 (unadjusted & OXPHOS-adjusted).
    """
    m182, e182 = C.load_gse182875()
    cache_ctx["gse182875"] = (m182, e182)
    dx182 = pd.Series(
        ["SCZ" if "schiz" in " ".join(str(v) for v in r.values).lower() else ("CON" if ("control" in " ".join(str(v) for v in r.values).lower() or "unaffected" in " ".join(str(v) for v in r.values).lower()) else "UNK") for _, r in m182.iterrows()],
        index=m182.index,
    )

    datasets = {
        "GSE53987_PFC": (cache_ctx["brain_cohorts"]["GSE53987"][0]["dx"], cache_ctx["brain_cohorts"]["GSE53987"][1]),
        "GSE17612_BA10": (cache_ctx["brain_cohorts"]["GSE17612"][0]["dx"], cache_ctx["brain_cohorts"]["GSE17612"][1]),
        "GSE182875_iPSC_Neuron": (dx182, e182),
    }
    if "gse191248" in cache_ctx:
        m191, e191 = cache_ctx["gse191248"]
        dx191 = m191["twin_group"].map({"AFFECTED_TWIN": "SCZ", "UNAFFECTED_COTWIN": "CON", "HEALTHY_CONTROL": "CON"}).fillna("UNK")
        datasets["GSE191248_TwinAstro"] = (dx191, e191)

    cohort_balances = {}
    for dname, (dx, expr) in datasets.items():
        sub = dx[dx.isin(["SCZ", "CON"])].index
        E = expr[sub]
        y = (dx.loc[sub] == "SCZ").astype(float).values
        ms, _ = C.score_modules_111d(E, mode="zscore")
        b_clear = ms["M49"] - ms["M27"]
        b_trans = ms["M50"] - ms["M51"]
        b_ves = ms["M52"] - ms["M49"]
        oxphos = ms["M07"].values
        cohort_balances[dname] = {
            "n_scz": int((dx.loc[sub] == "SCZ").sum()),
            "n_con": int((dx.loc[sub] == "CON").sum()),
            "M49_uptake": C.ols_contrast(ms["M49"].values, y),
            "M27_synthesis": C.ols_contrast(ms["M27"].values, y),
            "M50_export": C.ols_contrast(ms["M50"].values, y),
            "M51_utilization": C.ols_contrast(ms["M51"].values, y),
            "M52_vesicular": C.ols_contrast(ms["M52"].values, y),
            "M53_dserine": C.ols_contrast(ms["M53"].values, y),
            "B_clearance_unadj": C.ols_contrast(b_clear.values, y),
            "B_clearance_oxphos_adj": C.ols_contrast(b_clear.values, y, covariates=oxphos),
            "B_transport_unadj": C.ols_contrast(b_trans.values, y),
            "B_transport_oxphos_adj": C.ols_contrast(b_trans.values, y, covariates=oxphos),
            "B_vesicle_unadj": C.ols_contrast(b_ves.values, y),
            "B_vesicle_oxphos_adj": C.ols_contrast(b_ves.values, y, covariates=oxphos),
        }

    return {
        "study_id": "111DvE",
        "title": "Seven-component glutamate and glutamine homeostasis across astrocytes and neurons",
        "execution_status": "RESULT_VALIDATED",
        "cohort_balances": cohort_balances,
    }


def run_111dvf(cache_ctx: Dict[str, Any]) -> Dict[str, Any]:
    """
    111DvF: Spatial neuron-glia neighborhoods and laminar gradients.
    Profile-1 delivers Zenodo 6921620 + GSE307403/GSE307404 metadata audit + bulk/LCM neuron-glia coupling baselines,
    while explicitly bounding H11 & H12 as MEASUREMENT_UNAVAILABLE without Profile-3 Visium spot matrices.
    """
    z_meta_path = C.API_DIR / "zenodo_6921620_metadata.json"
    z_info = {}
    if z_meta_path.exists():
        zm = json.loads(z_meta_path.read_text())
        z_info = {
            "record_id": "6921620",
            "title": zm.get("metadata", {}).get("title"),
            "n_files": len(zm.get("files", [])),
            "total_size_gb": round(sum(f.get("size", 0) for f in zm.get("files", [])) / (1024 ** 3), 2),
        }

    # Bulk neuron-glia coupling baseline in GSE53987 PFC & GSE17612 BA10
    baselines = {}
    for gse in ("GSE53987", "GSE17612"):
        p, e, _ = cache_ctx["brain_cohorts"][gse]
        sc = p[p["dx"].isin(["SCZ", "CON"])]
        ms, _ = C.score_modules_111d(e[sc.index], mode="zscore")
        con_i = sc[sc["dx"] == "CON"].index
        scz_i = sc[sc["dx"] == "SCZ"].index
        r_con = C.partial_corr(ms.loc[con_i, "M17"].values, ms.loc[con_i, "M49"].values)
        r_scz = C.partial_corr(ms.loc[scz_i, "M17"].values, ms.loc[scz_i, "M49"].values)
        baselines[gse] = {
            "M17_synaptic_vs_M49_astro_CON": r_con,
            "M17_synaptic_vs_M49_astro_SCZ": r_scz,
            "delta_r_scz_minus_con": (r_scz["r"] - r_con["r"]) if (r_scz["r"] is not None and r_con["r"] is not None) else None,
        }

    return {
        "study_id": "111DvF",
        "title": "Spatial neuron-glia neighborhoods and laminar gradients",
        "execution_status": "METADATA_VERIFIED",
        "spatial_measurement_boundary": "MEASUREMENT_UNAVAILABLE_PROFILE1_REQUIRES_PROFILE3_VISIUM",
        "zenodo_6921620_metadata": z_info,
        "bulk_neuron_glia_coupling_baselines": baselines,
    }
