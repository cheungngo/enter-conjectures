"""Track 2 (111CvD, 111CvE, 111CvF, 111CvG, 111CvH) for Programme EC-2026 Suite 111C."""
from __future__ import annotations

import gzip
import re
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats

from .core_111c import (
    GOVERNANCE_111C,
    MODULES_48,
    RAW_DIR,
    RESULTS_DIR,
    between_module_coupling_perm,
    bh_fdr,
    canonical_symbol,
    ledoit_wolf_coordination,
    load_brainspan_expression,
    load_gse243841,
    load_gse87194,
    load_microarray_gene_expr,
    module_scores,
    ols_contrast,
    parse_geo_series_matrix,
    tost_and_mde,
    write_json,
)
from .track0_1_ageing_glutamate_ei import (
    _clean_gse21138_pheno,
    _clean_gse53987_pheno,
    _clean_gse93577_pheno,
    _clean_gse93987_pheno,
    _extract_num,
    _norm_sex,
    aggregate_by_donor_group,
)


def _load_gse355836_e2() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE355836 E2 organoid counts (combined 24h & 7d estradiol vs vehicle)."""
    pheno, _ = parse_geo_series_matrix("GSE355836")
    sdir = RAW_DIR / "GEO" / "GSE355836"
    dfs = []
    time_map = {}
    for fname, tp in [("GSE355836_raw_counts_24hrs_Samples.csv.gz", "24h"), ("GSE355836_raw_counts_7days_Samples.csv.gz", "7d")]:
        fp = sdir / fname
        if fp.exists():
            d = pd.read_csv(fp, index_col=0)
            if "X" in d.columns:
                d.index = [canonical_symbol(g) for g in d["X"]]
                d = d.drop(columns=["X"])
            d = d.apply(pd.to_numeric, errors="coerce").groupby(d.index).sum()
            for c in d.columns:
                time_map[str(c)] = tp
            dfs.append(d)
    if not dfs:
        return pheno, pd.DataFrame()
    df = pd.concat(dfs, axis=1).dropna(how="all")
    lib = df.sum(axis=0).replace(0, np.nan)
    df = np.log2(df.div(lib, axis=1) * 1e6 + 1.0)
    # Match numeric sample IDs (e.g. "210") to GSE355836 series matrix metadata
    rows = []
    for col in df.columns:
        cs = str(col).strip()
        matched_txt = ""
        for gsm, r in pheno.iterrows():
            desc_vals = [str(r.get(c, "")).strip() for c in pheno.columns if c.startswith("description_")]
            if cs in desc_vals or any(dv.endswith(f"_{cs}") for dv in desc_vals):
                matched_txt = str(r.get("treatment", "")) + " " + str(r.get("title", ""))
                break
        ml = matched_txt.lower()
        if any(k in ml for k in ("estradiol", "17b-e2", "e2", "estrogen")) and not any(k in ml for k in ("vehicle", "ethanol", "etoh", "control", "dmso")):
            treat = "E2"
        elif any(k in ml for k in ("vehicle", "ethanol", "etoh", "control", "dmso")):
            treat = "Vehicle"
        else:
            treat = "Unknown"
        rows.append({"sample_id": cs, "treatment": treat, "timepoint": time_map.get(cs, "Unspecified")})
    meta = pd.DataFrame(rows).set_index("sample_id")
    return meta, df


# ==============================================================================
# Study 111CvD — Estrogen Receptor, ER Calcium and Synaptic Plasticity Coupling
# ==============================================================================

def run_111CvD() -> Dict[str, Any]:
    # 1. BrainSpan developmental trajectories with ENSG00000164850 -> GPER1 resolution (111C-AUDIT-01!)
    bs_cols, bs_expr = load_brainspan_expression(["ESR1", "ESR2", "GPER1", "ATP2A2", "RYR2", "MCU", "CAMK2A", "MAPK3"])
    bs_is_prenatal = bs_cols["age"].astype(str).str.contains("pcw", case=False, na=False).to_numpy()
    brainspan_er = {}
    for g in ["ESR1", "ESR2", "GPER1"]:
        if g in bs_expr.index:
            vals = bs_expr.loc[g].to_numpy(dtype=float)
            pre = vals[bs_is_prenatal]
            post = vals[~bs_is_prenatal]
            t_st, p_val = stats.ttest_ind(post, pre, equal_var=False, nan_policy="omit")
            brainspan_er[g] = {
                "resolved": True,
                "n_prenatal": int(np.sum(~np.isnan(pre))),
                "n_postnatal": int(np.sum(~np.isnan(post))),
                "mean_log2rpkm_prenatal": float(np.nanmean(pre)),
                "mean_log2rpkm_postnatal": float(np.nanmean(post)),
                "delta_post_minus_pre": float(np.nanmean(post) - np.nanmean(pre)),
                "welch_t": float(t_st),
                "p": float(p_val),
            }
        else:
            brainspan_er[g] = {"resolved": False}

    # 2. GTEx v10 brain region median TPM for ESR1, ESR2, GPER1
    gtex_path = RAW_DIR / "GTEx" / "GTEx_v10_gene_median_tpm.gct.gz"
    gtex_er = {}
    with gzip.open(gtex_path, "rt", encoding="utf-8", errors="ignore") as f:
        _ = f.readline(); _ = f.readline()
        hdr = f.readline().rstrip("\r\n").split("\t")
        brain_idx = [i for i, c in enumerate(hdr) if "brain" in c.lower()]
        brain_names = [hdr[i].replace("Brain - ", "") for i in brain_idx]
        for ln in f:
            parts = ln.rstrip("\r\n").split("\t")
            sym = canonical_symbol(parts[1])
            if sym in ("ESR1", "ESR2", "GPER1"):
                vals = [float(parts[i]) for i in brain_idx]
                gtex_er[sym] = {
                    "mean_brain_tpm": float(np.mean(vals)),
                    "median_brain_tpm": float(np.median(vals)),
                    "max_region": brain_names[int(np.argmax(vals))],
                    "max_tpm": float(np.max(vals)),
                    "by_region": dict(zip(brain_names, vals)),
                }

    # 3. GSE355836 E2 organoid response with strict TOST + MDE (111C-AUDIT-02)
    e2_meta, e2_expr = _load_gse355836_e2()
    tost_results = {}
    n_e2_valid = 0
    if not e2_expr.empty:
        valid = e2_meta["treatment"].isin(["E2", "Vehicle"])
        e2_m = e2_meta[valid]
        e2_x = e2_expr[e2_m.index]
        n_e2_valid = int(len(e2_m))
        if n_e2_valid >= 6:
            mods_d = ["M01", "M02", "M03", "M04", "M07", "M11", "M12", "M14", "M15", "M17", "M30"]
            ms_e2, cov_e2 = module_scores(e2_x, {k: MODULES_48[k] for k in mods_d})
            tr = (e2_m["treatment"] == "E2").astype(float).to_numpy()
            has_time = e2_m["timepoint"].nunique() > 1 and set(e2_m["timepoint"]).issubset({"24h", "7d"})
            tm = (e2_m["timepoint"] == "7d").astype(float).to_numpy() if has_time else None
            X_main = np.column_stack([np.ones(len(tr)), tr, tm]) if has_time else np.column_stack([np.ones(len(tr)), tr])
            X_int = np.column_stack([np.ones(len(tr)), tr, tm, tr * tm]) if has_time else None
            ps = []
            for mid in mods_d:
                st = ols_contrast(ms_e2[mid].to_numpy(), X_main, col_idx=1)
                tm_res = tost_and_mde(st["beta"], st["se"], st["df"], delta=GOVERNANCE_111C["tost_delta_log2fc"]) if st["beta"] is not None else {"status": "NOT_ESTIMABLE"}
                inter = ols_contrast(ms_e2[mid].to_numpy(), X_int, col_idx=3) if X_int is not None else None
                tost_results[mid] = {"ols": st, "tost_mde": tm_res, "treat_x_time": inter, "coverage": cov_e2[mid]["coverage"]}
                ps.append(st["p"])
            for mid, q in zip(mods_d, bh_fdr(ps)):
                tost_results[mid]["ols"]["q"] = q

    # 4. ER Ca2+ (M11/M12) <-> Mito Ca2+ (M15) <-> Synaptic plasticity (M30) coupling in brain cohorts
    p53987_raw, e53987 = load_microarray_gene_expr("GSE53987", "GPL570")
    p53987 = _clean_gse53987_pheno(p53987_raw)
    m_pfc = (p53987["region"] == "PFC") & (p53987["diagnosis"].isin(["Control", "Schizophrenia"]))
    p21138_raw, e21138 = load_microarray_gene_expr("GSE21138", "GPL570")
    p21138 = _clean_gse21138_pheno(p21138_raw)
    m_21 = p21138["diagnosis"].isin(["Control", "Schizophrenia"])
    p87194, e87194 = load_gse87194()

    ca_coupling = {}
    for cname, ph, ex in [
        ("GSE53987_PFC", p53987[m_pfc], e53987[p53987.index[m_pfc]]),
        ("GSE21138_BA46", p21138[m_21], e21138[p21138.index[m_21]]),
        ("GSE87194_DLPFC", p87194, e87194),
    ]:
        ms, _ = module_scores(ex, {k: MODULES_48[k] for k in ["M11", "M12", "M14", "M15", "M17", "M30"]})
        is_s = (ph["diagnosis"] == "Schizophrenia").to_numpy()
        is_c = (ph["diagnosis"] == "Control").to_numpy()
        ca_coupling[cname] = {
            "M11_ER_uptake_vs_M15_Mito_Ca": between_module_coupling_perm(ms["M11"].to_numpy()[is_s], ms["M15"].to_numpy()[is_s], ms["M11"].to_numpy()[is_c], ms["M15"].to_numpy()[is_c]),
            "M12_ER_release_vs_M30_LTP": between_module_coupling_perm(ms["M12"].to_numpy()[is_s], ms["M30"].to_numpy()[is_s], ms["M12"].to_numpy()[is_c], ms["M30"].to_numpy()[is_c]),
            "M15_Mito_Ca_vs_M17_Synaptic": between_module_coupling_perm(ms["M15"].to_numpy()[is_s], ms["M17"].to_numpy()[is_s], ms["M15"].to_numpy()[is_c], ms["M17"].to_numpy()[is_c]),
        }

    res = {
        "study_id": "111CvD",
        "title": "Estrogen Receptor, ER Calcium and Synaptic Plasticity Coupling",
        "brainspan_er_developmental": brainspan_er,
        "gtex_v10_brain_er": gtex_er,
        "gse355836_e2_n_valid": n_e2_valid,
        "gse355836_e2_tost_mde": tost_results,
        "er_ca_mito_synaptic_coupling": ca_coupling,
    }
    write_json(RESULTS_DIR / "111CvD_estrogen_ca_plasticity.json", res)
    return res


# ==============================================================================
# Study 111CvE — Mitochondrial RNA Maintenance and Respiratory Coordination
# ==============================================================================

def run_111CvE() -> Dict[str, Any]:
    # Load MitoCarta 3.0 gene count for provenance
    mc_path = RAW_DIR / "MitoCarta" / "Human.MitoPathways3.0.gmx"
    mc_pathways = 0
    if mc_path.exists():
        with open(mc_path, "r", encoding="utf-8", errors="ignore") as f:
            mc_pathways = len(f.readline().rstrip("\n").split("\t"))

    p53987_raw, e53987 = load_microarray_gene_expr("GSE53987", "GPL570")
    p53987 = _clean_gse53987_pheno(p53987_raw)
    m_pfc = (p53987["region"] == "PFC") & (p53987["diagnosis"].isin(["Control", "Schizophrenia"]))
    p21138_raw, e21138 = load_microarray_gene_expr("GSE21138", "GPL570")
    p21138 = _clean_gse21138_pheno(p21138_raw)
    m_21 = p21138["diagnosis"].isin(["Control", "Schizophrenia"])
    p87194, e87194 = load_gse87194()
    p93577_raw, e93577 = load_microarray_gene_expr("GSE93577", "GPL13667")
    p93577 = _clean_gse93577_pheno(p93577_raw)
    p_pv, e_pv = aggregate_by_donor_group(e93577, p93577[p93577["diagnosis"].isin(["Control", "Schizophrenia"])], ["donor_id"])

    cohorts = [
        ("GSE87194_DLPFC_MaleOnly", p87194, e87194, "Male-only cohort (19 SCZ vs 19 CON); sex interaction not estimable"),
        ("GSE53987_PFC", p53987[m_pfc], e53987[p53987.index[m_pfc]], "Mixed-sex PFC bulk"),
        ("GSE21138_BA46", p21138[m_21], e21138[p21138.index[m_21]], "Mixed-sex BA46 bulk"),
        ("GSE93577_L3_PV", p_pv, e_pv, "Laser-captured Layer 3 PV interneurons"),
    ]

    mitorna_models = {}
    oxphos_coord = {}
    for cname, ph, ex, note in cohorts:
        ms, _ = module_scores(ex, {k: MODULES_48[k] for k in ["M07", "M08", "M10", "M41", "M42"]})
        d = (ph["diagnosis"] == "Schizophrenia").astype(float).to_numpy()
        y = ms["M10"].to_numpy()
        ox = ms["M07"].to_numpy()
        dyn = ms["M41"].to_numpy()
        st_unadj = ols_contrast(y, np.column_stack([np.ones(len(d)), d]), col_idx=1)
        st_oxadj = ols_contrast(y, np.column_stack([np.ones(len(d)), d, ox]), col_idx=1)
        st_dynadj = ols_contrast(y, np.column_stack([np.ones(len(d)), d, dyn]), col_idx=1)
        # Classify residual vs OXPHOS-sensitive vs sign-reversal
        b0, b1 = st_unadj["beta"], st_oxadj["beta"]
        if b0 is None or b1 is None:
            cls = "NOT_ESTIMABLE"
        elif b0 * b1 < 0 and (st_oxadj["p"] is not None and st_oxadj["p"] < 0.05):
            cls = "Sign_reversal"
        elif st_oxadj["p"] is not None and st_oxadj["p"] < 0.05:
            cls = "Residual_independent"
        else:
            cls = "OXPHOS_sensitive"
        mitorna_models[cname] = {
            "cohort_note": note,
            "M10_unadjusted": st_unadj,
            "M10_oxphos_adjusted": st_oxadj,
            "M10_mito_dynamics_adjusted": st_dynadj,
            "M07_oxphos_main": ols_contrast(ox, np.column_stack([np.ones(len(d)), d]), col_idx=1),
            "classification": cls,
        }
        # Ledoit-Wolf respiratory-chain (M07) coordination (2,000 perms)
        m07_genes = [g for g in MODULES_48["M07"]["genes"] if g in ex.index]
        is_s = (ph["diagnosis"] == "Schizophrenia").to_numpy()
        is_c = (ph["diagnosis"] == "Control").to_numpy()
        X_s = ex.loc[m07_genes, ph.index[is_s]].T.to_numpy(dtype=float)
        X_c = ex.loc[m07_genes, ph.index[is_c]].T.to_numpy(dtype=float)
        oxphos_coord[cname] = ledoit_wolf_coordination(X_s, X_c, n_perm=GOVERNANCE_111C["n_perm_coordination"], n_boot=GOVERNANCE_111C["n_boot_ci"])

    res = {
        "study_id": "111CvE",
        "title": "Mitochondrial RNA Maintenance and Respiratory Coordination",
        "mitocarta3_pathways_verified": mc_pathways,
        "mitorna_models": mitorna_models,
        "respiratory_chain_coordination": oxphos_coord,
    }
    write_json(RESULTS_DIR / "111CvE_mitorna_respiratory.json", res)
    return res


# ==============================================================================
# Study 111CvF — NAD Biosynthesis, Consumption and Redox Resilience
# ==============================================================================

def run_111CvF() -> Dict[str, Any]:
    nad_mods = {
        "NAD_Synth": {"name": "NAD synthesis", "genes": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NAPRT"]},
        "NAD_Cons": {"name": "NAD consumption", "genes": ["CD38", "PARP1", "SARM1"]},
        "Sirtuins": {"name": "Sirtuin signaling", "genes": ["SIRT1", "SIRT2", "SIRT3", "SIRT5", "SIRT6"]},
        "M40": MODULES_48["M40"],
        "M07": MODULES_48["M07"],
    }

    # 1. Healthy ageing (GSE53890)
    p53890, e53890 = load_microarray_gene_expr("GSE53890", "GPL570")
    ages = np.array([_extract_num(v) for v in p53890[[c for c in p53890.columns if "age" in c.lower()][0]]], dtype=float)
    ms_age, _ = module_scores(e53890, nad_mods, min_cov=0.40)
    b_nad_age = ms_age["NAD_Synth"].to_numpy() - ms_age["NAD_Cons"].to_numpy()
    age_nad = {
        "B_NAD_vs_age": ols_contrast(b_nad_age, np.column_stack([np.ones(len(ages)), (ages - np.nanmean(ages)) / 10.0]), col_idx=1),
        "Sirtuins_vs_age": ols_contrast(ms_age["Sirtuins"].to_numpy(), np.column_stack([np.ones(len(ages)), (ages - np.nanmean(ages)) / 10.0]), col_idx=1),
        "M40_Redox_vs_age": ols_contrast(ms_age["M40"].to_numpy(), np.column_stack([np.ones(len(ages)), (ages - np.nanmean(ages)) / 10.0]), col_idx=1),
    }

    # 2. SCZ brain + drug-naive blood cohorts
    p53987_raw, e53987 = load_microarray_gene_expr("GSE53987", "GPL570")
    p53987 = _clean_gse53987_pheno(p53987_raw)
    m_pfc = (p53987["region"] == "PFC") & (p53987["diagnosis"].isin(["Control", "Schizophrenia"]))
    p21138_raw, e21138 = load_microarray_gene_expr("GSE21138", "GPL570")
    p21138 = _clean_gse21138_pheno(p21138_raw)
    m_21 = p21138["diagnosis"].isin(["Control", "Schizophrenia"])
    p87194, e87194 = load_gse87194()
    p93577_raw, e93577 = load_microarray_gene_expr("GSE93577", "GPL13667")
    p93577 = _clean_gse93577_pheno(p93577_raw)
    p_pv, e_pv = aggregate_by_donor_group(e93577, p93577[p93577["diagnosis"].isin(["Control", "Schizophrenia"])], ["donor_id"])
    p_bl, e_bl = load_gse243841()

    cohort_nad = {}
    for cname, ph, ex in [
        ("GSE53987_PFC", p53987[m_pfc], e53987[p53987.index[m_pfc]]),
        ("GSE21138_BA46", p21138[m_21], e21138[p21138.index[m_21]]),
        ("GSE87194_DLPFC", p87194, e87194),
        ("GSE93577_L3_PV", p_pv, e_pv),
        ("GSE243841_Blood_DrugNaive", p_bl, e_bl),
    ]:
        ms, _ = module_scores(ex, nad_mods, min_cov=0.40)
        b_nad = ms["NAD_Synth"].to_numpy() - ms["NAD_Cons"].to_numpy()
        d = (ph["diagnosis"] == "Schizophrenia").astype(float).to_numpy()
        X = np.column_stack([np.ones(len(d)), d])
        X_ox = np.column_stack([np.ones(len(d)), d, ms["M07"].to_numpy()])
        r_redox, p_redox = stats.pearsonr(b_nad[~np.isnan(b_nad) & ~np.isnan(ms["M40"].to_numpy())],
                                          ms["M40"].to_numpy()[~np.isnan(b_nad) & ~np.isnan(ms["M40"].to_numpy())])
        cohort_nad[cname] = {
            "B_NAD_raw": ols_contrast(b_nad, X, col_idx=1),
            "B_NAD_oxphos_adj": ols_contrast(b_nad, X_ox, col_idx=1),
            "NAD_Synth": ols_contrast(ms["NAD_Synth"].to_numpy(), X, col_idx=1),
            "NAD_Cons": ols_contrast(ms["NAD_Cons"].to_numpy(), X, col_idx=1),
            "Sirtuins_separate": ols_contrast(ms["Sirtuins"].to_numpy(), X, col_idx=1),
            "M40_Redox": ols_contrast(ms["M40"].to_numpy(), X, col_idx=1),
            "corr_BNAD_vs_M40_redox": {"r": float(r_redox), "p": float(p_redox)},
        }

    res = {
        "study_id": "111CvF",
        "title": "NAD Biosynthesis, Consumption and Redox Resilience",
        "healthy_ageing_GSE53890": age_nad,
        "cohort_nad_redox": cohort_nad,
    }
    write_json(RESULTS_DIR / "111CvF_nad_redox.json", res)
    return res


# ==============================================================================
# Study 111CvG — Polyamine, Hypusination and Synaptic Translation
# ==============================================================================

def run_111CvG() -> Dict[str, Any]:
    poly_mods = {
        "Poly_Synth": {"name": "Polyamine synthesis", "genes": ["ODC1", "AMD1", "SRM", "SMS"]},
        "Poly_Catab": {"name": "Polyamine catabolism", "genes": ["SAT1", "SMOX", "PAOX"]},
        "Hypusination": {"name": "Hypusination", "genes": ["DHPS", "DOHH", "EIF5A", "EIF5A2"]},
        "Syn_Transl": {"name": "Synaptic translation", "genes": ["FMR1", "CYFIP1", "EIF4E", "ARC", "MTOR", "RPS6KB1"]},
        "Autophagy": {"name": "Autophagy", "genes": ["BECN1", "ATG5", "ATG7", "MAP1LC3B", "SQSTM1"]},
    }

    p53890, e53890 = load_microarray_gene_expr("GSE53890", "GPL570")
    ages = np.array([_extract_num(v) for v in p53890[[c for c in p53890.columns if "age" in c.lower()][0]]], dtype=float)
    ms_age, _ = module_scores(e53890, poly_mods, min_cov=0.40)
    age_poly = {k: ols_contrast(ms_age[k].to_numpy(), np.column_stack([np.ones(len(ages)), (ages - np.nanmean(ages)) / 10.0]), col_idx=1) for k in poly_mods}

    p93577_raw, e93577 = load_microarray_gene_expr("GSE93577", "GPL13667")
    p93577 = _clean_gse93577_pheno(p93577_raw)
    p_pv, e_pv = aggregate_by_donor_group(e93577, p93577[p93577["diagnosis"].isin(["Control", "Schizophrenia"])], ["donor_id"])

    p93987_raw, e93987 = load_microarray_gene_expr("GSE93987", "GPL13158")
    p93987 = _clean_gse93987_pheno(p93987_raw)
    p_pyr, e_pyr = aggregate_by_donor_group(e93987, p93987[p93987["diagnosis"].isin(["Control", "Schizophrenia"])], ["donor_id"])

    p53987_raw, e53987 = load_microarray_gene_expr("GSE53987", "GPL570")
    p53987 = _clean_gse53987_pheno(p53987_raw)
    m_pfc = (p53987["region"] == "PFC") & (p53987["diagnosis"].isin(["Control", "Schizophrenia"]))
    p87194, e87194 = load_gse87194()

    cohort_poly = {}
    for cname, ph, ex in [
        ("GSE93577_L3_PV", p_pv, e_pv),
        ("GSE93987_Pyramidal", p_pyr, e_pyr),
        ("GSE53987_PFC", p53987[m_pfc], e53987[p53987.index[m_pfc]]),
        ("GSE87194_DLPFC", p87194, e87194),
    ]:
        ms, _ = module_scores(ex, poly_mods, min_cov=0.40)
        d = (ph["diagnosis"] == "Schizophrenia").astype(float).to_numpy()
        X = np.column_stack([np.ones(len(d)), d])
        effs = {k: ols_contrast(ms[k].to_numpy(), X, col_idx=1) for k in poly_mods}
        for k, q in zip(poly_mods, bh_fdr([effs[m]["p"] for m in poly_mods])):
            effs[k]["q"] = q
        # Hypusination <-> Synaptic translation correlation & difference
        h_v, s_v = ms["Hypusination"].to_numpy(), ms["Syn_Transl"].to_numpy()
        valid = ~np.isnan(h_v) & ~np.isnan(s_v)
        r_hs, p_hs = stats.pearsonr(h_v[valid], s_v[valid])
        is_s = (ph["diagnosis"] == "Schizophrenia").to_numpy()
        is_c = (ph["diagnosis"] == "Control").to_numpy()
        coup = between_module_coupling_perm(h_v[is_s], s_v[is_s], h_v[is_c], s_v[is_c], n_perm=1000)
        cohort_poly[cname] = {
            "module_effects": effs,
            "hypusination_vs_translation_corr": {"r": float(r_hs), "p": float(p_hs)},
            "hypusination_translation_coupling_diff": coup,
        }

    res = {
        "study_id": "111CvG",
        "title": "Polyamine, Hypusination and Synaptic Translation",
        "healthy_ageing_GSE53890": age_poly,
        "cohort_results": cohort_poly,
    }
    write_json(RESULTS_DIR / "111CvG_polyamine_hypusination.json", res)
    return res


# ==============================================================================
# Study 111CvH — CCT/TRiC Chaperonin and Proteostasis Coordination
# ==============================================================================

def run_111CvH() -> Dict[str, Any]:
    cct_genes = MODULES_48["M43"]["genes"]

    p53987_raw, e53987 = load_microarray_gene_expr("GSE53987", "GPL570")
    p53987 = _clean_gse53987_pheno(p53987_raw)
    m_pfc = (p53987["region"] == "PFC") & (p53987["diagnosis"].isin(["Control", "Schizophrenia"]))
    p21138_raw, e21138 = load_microarray_gene_expr("GSE21138", "GPL570")
    p21138 = _clean_gse21138_pheno(p21138_raw)
    m_21 = p21138["diagnosis"].isin(["Control", "Schizophrenia"])
    p87194, e87194 = load_gse87194()
    p93577_raw, e93577 = load_microarray_gene_expr("GSE93577", "GPL13667")
    p93577 = _clean_gse93577_pheno(p93577_raw)
    p_pv, e_pv = aggregate_by_donor_group(e93577, p93577[p93577["diagnosis"].isin(["Control", "Schizophrenia"])], ["donor_id"])

    # Ageing trajectory of CCT/TRiC in GSE53890
    p53890, e53890 = load_microarray_gene_expr("GSE53890", "GPL570")
    ages = np.array([_extract_num(v) for v in p53890[[c for c in p53890.columns if "age" in c.lower()][0]]], dtype=float)
    ms_age, _ = module_scores(e53890, {k: MODULES_48[k] for k in ["M43", "M44", "M45"]})
    age_cct = {k: ols_contrast(ms_age[k].to_numpy(), np.column_stack([np.ones(len(ages)), (ages - np.nanmean(ages)) / 10.0]), col_idx=1) for k in ["M43", "M44", "M45"]}

    cohort_cct = {}
    perm_ps, cohort_names = [], []
    for cname, ph, ex in [
        ("GSE87194_DLPFC", p87194, e87194),
        ("GSE53987_PFC", p53987[m_pfc], e53987[p53987.index[m_pfc]]),
        ("GSE21138_BA46", p21138[m_21], e21138[p21138.index[m_21]]),
        ("GSE93577_L3_PV", p_pv, e_pv),
    ]:
        ms, _ = module_scores(ex, {k: MODULES_48[k] for k in ["M43", "M44", "M45"]})
        d = (ph["diagnosis"] == "Schizophrenia").astype(float).to_numpy()
        X = np.column_stack([np.ones(len(d)), d])
        mean_effs = {k: ols_contrast(ms[k].to_numpy(), X, col_idx=1) for k in ["M43", "M44", "M45"]}

        pres = [g for g in cct_genes if g in ex.index]
        is_s = (ph["diagnosis"] == "Schizophrenia").to_numpy()
        is_c = (ph["diagnosis"] == "Control").to_numpy()
        X_s = ex.loc[pres, ph.index[is_s]].T.to_numpy(dtype=float)
        X_c = ex.loc[pres, ph.index[is_c]].T.to_numpy(dtype=float)
        coord = ledoit_wolf_coordination(X_s, X_c, n_perm=GOVERNANCE_111C["n_perm_coordination"], n_boot=GOVERNANCE_111C["n_boot_ci"])
        perm_ps.append(coord["p_perm"])
        cohort_names.append(cname)

        # Leave-one-subunit-out sensitivity
        loso = {}
        for drop_g in pres:
            sub_g = [g for g in pres if g != drop_g]
            c_sub = ledoit_wolf_coordination(
                ex.loc[sub_g, ph.index[is_s]].T.to_numpy(dtype=float),
                ex.loc[sub_g, ph.index[is_c]].T.to_numpy(dtype=float),
                n_perm=200, n_boot=100,
            )
            loso[f"drop_{drop_g}"] = c_sub["delta_c"]

        # Expression-matched 8-gene negative-control module
        gene_means = ex.mean(axis=1)
        cct_mean = float(gene_means.loc[pres].mean())
        pool_genes = gene_means.drop(index=pres, errors="ignore")
        near = (pool_genes - cct_mean).abs().sort_values().index[:80].tolist()
        rng = np.random.default_rng(GOVERNANCE_111C["seed"])
        ctrl_g = rng.choice(near, size=len(pres), replace=False).tolist()
        neg_ctrl = ledoit_wolf_coordination(
            ex.loc[ctrl_g, ph.index[is_s]].T.to_numpy(dtype=float),
            ex.loc[ctrl_g, ph.index[is_c]].T.to_numpy(dtype=float),
            n_perm=500, n_boot=200,
        )

        cohort_cct[cname] = {
            "mean_effects": mean_effs,
            "cct_coordination": coord,
            "leave_one_subunit_out_delta_c": loso,
            "expression_matched_negative_control": neg_ctrl,
        }

    # Unrounded BH-FDR across cohorts (111C-AUDIT-09)
    for cname, q in zip(cohort_names, bh_fdr(perm_ps)):
        cohort_cct[cname]["cct_coordination"]["q_perm"] = q

    res = {
        "study_id": "111CvH",
        "title": "CCT/TRiC Chaperonin and Proteostasis Coordination",
        "healthy_ageing_GSE53890": age_cct,
        "cohort_cct_proteostasis": cohort_cct,
    }
    write_json(RESULTS_DIR / "111CvH_cct_proteostasis.json", res)
    return res
