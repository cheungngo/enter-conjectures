"""Track 3 (111CvI, 111CvJ) and Track 4 (111CvK, 111CvL, 111CvM) for Programme EC-2026 Suite 111C."""
from __future__ import annotations

import gzip
import json
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .core_111c import (
    API_DIR,
    GOVERNANCE_111C,
    MODULES_48,
    RAW_DIR,
    RESULTS_DIR,
    between_module_coupling_perm,
    bh_fdr,
    brown_forsythe_var_test,
    canonical_symbol,
    load_gencode_v39,
    load_gse87194,
    load_microarray_gene_expr,
    module_scores,
    ols_contrast,
    parse_geo_series_matrix,
    wakefield_abf_coloc,
    write_json,
)
from .track0_1_ageing_glutamate_ei import (
    _clean_gse21138_pheno,
    _clean_gse53987_pheno,
    _clean_gse87610_pheno,
    _clean_gse93577_pheno,
    _clean_gse93987_pheno,
    _extract_num,
    _norm_sex,
    aggregate_by_donor_group,
)

# GRCh38 / hg19 canonical chromosome lengths (bp) for subtelomeric distance calculation
CHR_LENGTHS_GRCH38 = {
    "1": 248956422, "2": 242193529, "3": 198295559, "4": 190214555, "5": 181538259,
    "6": 170805979, "7": 159345973, "8": 145138636, "9": 138394717, "10": 133797422,
    "11": 135086622, "12": 133275309, "13": 114364328, "14": 107043718, "15": 101991189,
    "16": 90338345, "17": 83257441, "18": 80373285, "19": 58617616, "20": 64444167,
    "21": 46709983, "22": 50818468, "X": 156040895, "Y": 57227415,
}


# ==============================================================================
# Study 111CvI — Spatial Neuron-Glia Metabolic Neighborhoods
# ==============================================================================

def run_111CvI() -> Dict[str, Any]:
    # 1. Audit GSE307403 (Visium 63 donors) & GSE307404 (Xenium 24 donors) metadata (111C-AUDIT-07)
    p307403, _ = parse_geo_series_matrix("GSE307403")
    p307404, _ = parse_geo_series_matrix("GSE307404")

    # 2. Laminar microdissection (Layer 3 vs Layer 5 pyramidal GSE93987 & GSE87610) + DLPFC bulk neuron-glia pairs
    p93987_raw, e93987 = load_microarray_gene_expr("GSE93987", "GPL13158")
    p93987 = _clean_gse93987_pheno(p93987_raw)
    p_pyr, e_pyr = aggregate_by_donor_group(e93987, p93987[p93987["diagnosis"].isin(["Control", "Schizophrenia"])], ["donor_id", "layer"])

    p53987_raw, e53987 = load_microarray_gene_expr("GSE53987", "GPL570")
    p53987 = _clean_gse53987_pheno(p53987_raw)
    m_pfc = (p53987["region"] == "PFC") & (p53987["diagnosis"].isin(["Control", "Schizophrenia"]))
    p_pfc, e_pfc = p53987[m_pfc], e53987[p53987.index[m_pfc]]

    p87194, e87194 = load_gse87194()

    # Laminar (L3 vs L5) metabolic & neuron-glia gene enrichment in GSE93987
    laminar_genes = ["SLC1A2", "GLUL", "SLC38A1", "SLC38A3", "ATP5MC3", "NDUFS1", "NAMPT", "GCLC", "CLDN5", "MBP", "PVALB", "CAMK2A"]
    laminar_effects = {}
    lay_bin = (p_pyr["layer"] == "L5").astype(float).to_numpy()
    diag_bin = (p_pyr["diagnosis"] == "Schizophrenia").astype(float).to_numpy()
    X_lay = np.column_stack([np.ones(len(lay_bin)), lay_bin, diag_bin, lay_bin * diag_bin])
    cl = p_pyr["donor_id"].to_numpy()
    for g in laminar_genes:
        if g in e_pyr.index:
            y = e_pyr.loc[g].to_numpy(dtype=float)
            laminar_effects[g] = {
                "L5_vs_L3": ols_contrast(y, np.column_stack([np.ones(len(lay_bin)), lay_bin, diag_bin]), col_idx=1, cluster_ids=cl),
                "SCZ_main": ols_contrast(y, np.column_stack([np.ones(len(lay_bin)), diag_bin, lay_bin]), col_idx=1, cluster_ids=cl),
                "Layer_x_SCZ": ols_contrast(y, X_lay, col_idx=3, cluster_ids=cl),
            }

    # Neuron-glia metabolic gene-pair coupling in DLPFC bulk (GSE53987 PFC & GSE87194)
    pairs = [
        ("SLC1A2", "SLC38A1", "Astrocytic_EAAT2_vs_Neuronal_SNAT1"),
        ("GLUL", "ATP5MC3", "Astrocytic_GS_vs_OXPHOS_ATP5MC3"),
        ("SLC1A2", "NDUFS1", "Astrocytic_EAAT2_vs_ComplexI_NDUFS1"),
        ("NAMPT", "GCLC", "NAD_Salvage_vs_Glutathione_GCLC"),
        ("CLDN5", "SLC1A2", "Neurovascular_CLDN5_vs_EAAT2"),
    ]
    ng_coupling = {}
    for cname, ph, ex in [("GSE53987_PFC", p_pfc, e_pfc), ("GSE87194_DLPFC", p87194, e87194)]:
        is_s = (ph["diagnosis"] == "Schizophrenia").to_numpy()
        is_c = (ph["diagnosis"] == "Control").to_numpy()
        c_dict = {}
        ps = []
        pnames = []
        for g1, g2, label in pairs:
            if g1 in ex.index and g2 in ex.index:
                res_p = between_module_coupling_perm(
                    ex.loc[g1, ph.index[is_s]].to_numpy(dtype=float),
                    ex.loc[g2, ph.index[is_s]].to_numpy(dtype=float),
                    ex.loc[g1, ph.index[is_c]].to_numpy(dtype=float),
                    ex.loc[g2, ph.index[is_c]].to_numpy(dtype=float),
                    n_perm=GOVERNANCE_111C["n_perm_coordination"],
                )
                c_dict[label] = res_p
                ps.append(res_p["p_perm"])
                pnames.append(label)
        for lbl, q in zip(pnames, bh_fdr(ps)):
            c_dict[lbl]["q_perm"] = q
        ng_coupling[cname] = c_dict

    res = {
        "study_id": "111CvI",
        "title": "Spatial Neuron-Glia Metabolic Neighborhoods",
        "spatial_archive_audit": {
            "GSE307403_Visium_records": int(len(p307403)),
            "GSE307404_Xenium_records": int(len(p307404)),
            "spot_level_matrices_status": "bot_MISS[SPATIAL_SPOT_MATRICES_STAGE2_COLAB_PRO]",
            "governance_note": "Per 111C-AUDIT-07, 2.6 GB Visium spot matrices are staged for Colab Pro Stage-2; no spot-level Moran I or spatial autocorrelation is claimed from Profile-1 alone.",
        },
        "laminar_microdissection_GSE93987": laminar_effects,
        "neuron_glia_metabolic_coupling_bulk": ng_coupling,
    }
    write_json(RESULTS_DIR / "111CvI_spatial_neuron_glia.json", res)
    return res


# ==============================================================================
# Study 111CvJ — Oligodendrocyte Maturation, Myelin and Lipid Resilience
# ==============================================================================

def run_111CvJ() -> Dict[str, Any]:
    # MANDATORY ANTI-CIRCULARITY (111C-AUDIT-06):
    # Strictly exclude ABCA8 from WM/Oligo reference; strictly exclude NR4A2 from L6 excitatory reference!
    wm_ref_no_abca8 = ["MBP", "PLP1", "MAG", "MOG", "MOBP", "CNP", "SOX10", "OLIG1", "OLIG2", "ERMN"]
    l6_ref_no_nr4a2 = ["FOXP2", "TLE4", "SYT6", "OPRK1", "SEMA3E", "THEMIS"]
    assert "ABCA8" not in wm_ref_no_abca8
    assert "NR4A2" not in l6_ref_no_nr4a2

    p53987_raw, e53987 = load_microarray_gene_expr("GSE53987", "GPL570")
    p53987 = _clean_gse53987_pheno(p53987_raw)
    m_pfc = (p53987["region"] == "PFC") & (p53987["diagnosis"].isin(["Control", "Schizophrenia"]))
    p21138_raw, e21138 = load_microarray_gene_expr("GSE21138", "GPL570")
    p21138 = _clean_gse21138_pheno(p21138_raw)
    m_21 = p21138["diagnosis"].isin(["Control", "Schizophrenia"])
    p87194, e87194 = load_gse87194()

    anticirc = {}
    oligo_effects = {}
    oligo_mods = {
        "M37": MODULES_48["M37"],
        "M38": MODULES_48["M38"],
        "M39": MODULES_48["M39"],
        "M19": MODULES_48["M19"],
        "Metab_Support": {"name": "Oligo lactate support", "genes": ["SLC16A1", "LDHA", "LDHB"]},
        "WM_Ref_NoABCA8": {"name": "Leave-ABCA8-out WM/Oligo", "genes": wm_ref_no_abca8},
        "L6_Ref_NoNR4A2": {"name": "Leave-NR4A2-out L6", "genes": l6_ref_no_nr4a2},
    }

    for cname, ph, ex in [
        ("GSE53987_PFC", p53987[m_pfc], e53987[p53987.index[m_pfc]]),
        ("GSE21138_BA46", p21138[m_21], e21138[p21138.index[m_21]]),
        ("GSE87194_DLPFC", p87194, e87194),
    ]:
        ms, _ = module_scores(ex, oligo_mods, min_cov=0.40)
        # Anti-circularity check: corr(ABCA8, WM_Ref_NoABCA8) and corr(NR4A2, L6_Ref_NoNR4A2)
        ac = {"abca8_excluded_from_wm_ref": True, "nr4a2_excluded_from_l6_ref": True}
        if "ABCA8" in ex.index:
            x = ex.loc["ABCA8"].to_numpy(dtype=float)
            y = ms["WM_Ref_NoABCA8"].to_numpy(dtype=float)
            v = ~np.isnan(x) & ~np.isnan(y)
            r, p = stats.pearsonr(x[v], y[v])
            ac["ABCA8_vs_WM_Ref_NoABCA8"] = {"r": float(r), "p": float(p), "n": int(v.sum())}
        if "NR4A2" in ex.index:
            x = ex.loc["NR4A2"].to_numpy(dtype=float)
            y = ms["L6_Ref_NoNR4A2"].to_numpy(dtype=float)
            v = ~np.isnan(x) & ~np.isnan(y)
            if v.sum() >= 5:
                r, p = stats.pearsonr(x[v], y[v])
                ac["NR4A2_vs_L6_Ref_NoNR4A2"] = {"r": float(r), "p": float(p), "n": int(v.sum())}
        anticirc[cname] = ac

        d = (ph["diagnosis"] == "Schizophrenia").astype(float).to_numpy()
        X = np.column_stack([np.ones(len(d)), d])
        mat_idx = ms["M38"].to_numpy() - ms["M37"].to_numpy()  # Mature myelin minus OPC
        eff = {
            "M37_OPC": ols_contrast(ms["M37"].to_numpy(), X, col_idx=1),
            "M38_MatureMyelin": ols_contrast(ms["M38"].to_numpy(), X, col_idx=1),
            "Maturation_Index_M38_minus_M37": ols_contrast(mat_idx, X, col_idx=1),
            "M39_Lipid": ols_contrast(ms["M39"].to_numpy(), X, col_idx=1),
            "Metab_Support": ols_contrast(ms["Metab_Support"].to_numpy(), X, col_idx=1),
        }
        if "ABCA8" in ex.index:
            eff["ABCA8_gene"] = ols_contrast(ex.loc["ABCA8"].to_numpy(dtype=float), X, col_idx=1)
        # Age x Diagnosis interaction if age available
        if "age" in ph.columns and ph["age"].notna().sum() > 20:
            ag = (ph["age"].to_numpy(dtype=float) - np.nanmean(ph["age"])) / 10.0
            X_int = np.column_stack([np.ones(len(d)), d, ag, d * ag])
            eff["M38_Diag_x_Age"] = ols_contrast(ms["M38"].to_numpy(), X_int, col_idx=3)
        oligo_effects[cname] = eff

    # GTEx v10 cross-brain-region anti-circularity check for ABCA8 vs WM_Ref_NoABCA8
    gtex_path = RAW_DIR / "GTEx" / "GTEx_v10_gene_median_tpm.gct.gz"
    gtex_vals = {}
    want = set(wm_ref_no_abca8 + l6_ref_no_nr4a2 + ["ABCA8", "NR4A2"])
    with gzip.open(gtex_path, "rt", encoding="utf-8", errors="ignore") as f:
        _ = f.readline(); _ = f.readline()
        hdr = f.readline().rstrip("\r\n").split("\t")
        b_idx = [i for i, c in enumerate(hdr) if "brain" in c.lower()]
        for ln in f:
            parts = ln.rstrip("\r\n").split("\t")
            sym = canonical_symbol(parts[1])
            if sym in want and sym not in gtex_vals:
                gtex_vals[sym] = np.log2(np.array([float(parts[i]) for i in b_idx]) + 1.0)
    if "ABCA8" in gtex_vals:
        wm_g = np.mean([gtex_vals[g] for g in wm_ref_no_abca8 if g in gtex_vals], axis=0)
        r_gt, p_gt = stats.spearmanr(gtex_vals["ABCA8"], wm_g)
        anticirc["GTEx_v10_13BrainRegions"] = {
            "ABCA8_vs_WM_Ref_NoABCA8_spearman": {"rho": float(r_gt), "p": float(p_gt), "n_regions": len(b_idx)}
        }

    res = {
        "study_id": "111CvJ",
        "title": "Oligodendrocyte Maturation, Myelin and Lipid Resilience",
        "anti_circularity_validation": anticirc,
        "oligodendrocyte_effects": oligo_effects,
    }
    write_json(RESULTS_DIR / "111CvJ_oligodendrocyte_myelin.json", res)
    return res


# ==============================================================================
# Study 111CvK — Neurodevelopmental DNA Methylation and Epigenetic Ageing
# ==============================================================================

def _load_gpl13534_map() -> Dict[str, Tuple[str, int, str]]:
    p = RAW_DIR / "GEO" / "GPL13534" / "GPL13534_compact.tsv.gz"
    mp = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="ignore") as f:
        _ = f.readline()
        for ln in f:
            parts = ln.rstrip("\r\n").split("\t")
            if len(parts) >= 4:
                cid, ch, pos, gene = parts[0], parts[1], parts[2], parts[3]
                try:
                    pos_i = int(float(pos))
                except ValueError:
                    pos_i = -1
                mp[cid] = (ch, pos_i, canonical_symbol(gene) if gene else "")
    return mp


def run_111CvK() -> Dict[str, Any]:
    # 1. Parse GSE61380 (33 Montreal BA9 PFC samples: 18 SCZ vs 15 CON, 447,274 CpGs)
    p61380_raw = RAW_DIR / "GEO" / "GSE61380" / "GSE61380_series_matrix.txt.gz"
    cpg_map = _load_gpl13534_map()
    priority_genes = set()
    for mid in ["M01", "M07", "M09", "M10", "M11", "M12", "M23", "M25", "M26", "M27", "M28", "M30", "M34", "M35", "M38", "M39", "M40", "M43", "M48"]:
        priority_genes.update(MODULES_48[mid]["genes"])

    # Stream GSE61380 matrix once: keep ALL priority-gene CpGs + systematic 1-in-20 genome-wide sample (~22,000 CpGs)
    gsms, diags, ages, sexes = [], [], [], []
    meta_char = []
    cpg_ids, cpg_genes, cpg_chrs, cpg_pos, beta_rows = [], [], [], [], []
    in_tbl = False
    hdr_seen = False
    row_i = 0
    with gzip.open(p61380_raw, "rt", encoding="latin1", errors="ignore") as f:
        for ln in f:
            s = ln.rstrip("\r\n")
            if s.startswith("!Sample_geo_accession"):
                gsms = [x.strip('"') for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_characteristics_ch1"):
                meta_char.append([x.strip('"') for x in s.split("\t")[1:]])
            elif s.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            elif s.startswith("!series_matrix_table_end"):
                break
            elif in_tbl:
                if not hdr_seen:
                    hdr_seen = True
                    continue
                row_i += 1
                tab1 = s.find("\t")
                cid = s[:tab1].strip('"')
                info = cpg_map.get(cid)
                if info is None:
                    continue
                ch, pos_i, gsym = info
                is_prio = gsym in priority_genes
                if not is_prio and (row_i % 20 != 0):
                    continue
                parts = s.split("\t")[1:]
                if len(parts) != len(gsms):
                    continue
                try:
                    vals = [np.nan if (v == "" or v.upper() in ("NA", "NULL")) else float(v) for v in parts]
                except ValueError:
                    continue
                cpg_ids.append(cid)
                cpg_chrs.append(ch)
                cpg_pos.append(pos_i)
                cpg_genes.append(gsym)
                beta_rows.append(vals)

    # Parse metadata
    ph_dict = {}
    for row in meta_char:
        if len(row) == len(gsms) and ":" in row[0]:
            k = row[0].split(":", 1)[0].strip().lower()
            ph_dict[k] = [x.split(":", 1)[1].strip() if ":" in x else x for x in row]
    ph = pd.DataFrame(ph_dict, index=gsms)
    d_col = [c for c in ph.columns if "diag" in c][0]
    a_col = [c for c in ph.columns if "age" in c][0]
    s_col = [c for c in ph.columns if "sex" in c or "gender" in c][0]
    diag_bin = ph[d_col].str.lower().str.contains("schizo").astype(float).to_numpy()
    age_num = np.array([_extract_num(v) for v in ph[a_col]], dtype=float)
    sex_num = np.array([_norm_sex(v) for v in ph[s_col]], dtype=float)

    B = np.asarray(beta_rows, dtype=float)
    B_clip = np.clip(B, 1e-4, 1.0 - 1e-4)
    M = np.log2(B_clip / (1.0 - B_clip))
    n_cpg = M.shape[0]

    # Vectorized OLS for M ~ 1 + Diag + Age + Sex
    X = np.column_stack([np.ones(len(gsms)), diag_bin, (age_num - np.nanmean(age_num)) / 10.0, sex_num])
    valid_s = ~np.isnan(X).any(axis=1)
    Xv = X[valid_s]
    Mv = M[:, valid_s]
    Bv = B[:, valid_s]
    dv = diag_bin[valid_s]
    XtX_inv = np.linalg.pinv(Xv.T @ Xv)
    df_res = Xv.shape[0] - Xv.shape[1]

    # Fit all CpGs in vectorized numpy
    # Handle any NaN CpGs by keeping complete rows
    row_ok = ~np.isnan(Mv).any(axis=1)
    Mv_ok = Mv[row_ok]
    Bv_ok = Bv[row_ok]
    ids_ok = [cpg_ids[i] for i in range(n_cpg) if row_ok[i]]
    chrs_ok = [cpg_chrs[i] for i in range(n_cpg) if row_ok[i]]
    pos_ok = [cpg_pos[i] for i in range(n_cpg) if row_ok[i]]
    genes_ok = [cpg_genes[i] for i in range(n_cpg) if row_ok[i]]

    betas = (XtX_inv @ Xv.T) @ Mv_ok.T  # shape (4, n_ok)
    preds = Xv @ betas                  # shape (n_s, n_ok)
    resids = Mv_ok.T - preds            # shape (n_s, n_ok)
    s2 = np.sum(resids ** 2, axis=0) / df_res
    se_diag = np.sqrt(s2 * XtX_inv[1, 1])
    se_age = np.sqrt(s2 * XtX_inv[2, 2])
    t_diag = betas[1] / np.clip(se_diag, 1e-12, None)
    t_age = betas[2] / np.clip(se_age, 1e-12, None)
    p_diag = 2.0 * stats.t.sf(np.abs(t_diag), df=df_res)
    p_age = 2.0 * stats.t.sf(np.abs(t_age), df=df_res)
    q_diag = np.array(bh_fdr(p_diag), dtype=float)
    q_age = np.array(bh_fdr(p_age), dtype=float)
    delta_beta = np.mean(Bv_ok[:, dv == 1], axis=1) - np.mean(Bv_ok[:, dv == 0], axis=1)

    # K2. Brown-Forsythe differential methylation variability on age+sex adjusted residuals (exclude diag from covs)
    X_cov = Xv[:, [0, 2, 3]]
    b_cov = (np.linalg.pinv(X_cov.T @ X_cov) @ X_cov.T) @ Mv_ok.T
    res_cov = Mv_ok.T - (X_cov @ b_cov)  # (n_s, n_ok)
    r_scz = res_cov[dv == 1]
    r_con = res_cov[dv == 0]
    med_s = np.median(r_scz, axis=0)
    med_c = np.median(r_con, axis=0)
    z_s = np.abs(r_scz - med_s)
    z_c = np.abs(r_con - med_c)
    # Vectorized two-sample t-test on absolute deviations from median (exact Brown-Forsythe F = t^2!)
    ns1, ns0 = z_s.shape[0], z_c.shape[0]
    m1, m0 = np.mean(z_s, axis=0), np.mean(z_c, axis=0)
    v1, v0 = np.var(z_s, axis=0, ddof=1), np.var(z_c, axis=0, ddof=1)
    sp2 = ((ns1 - 1) * v1 + (ns0 - 1) * v0) / (ns1 + ns0 - 2)
    t_bf = (m1 - m0) / np.sqrt(np.clip(sp2 * (1.0 / ns1 + 1.0 / ns0), 1e-15, None))
    p_bf = 2.0 * stats.t.sf(np.abs(t_bf), df=ns1 + ns0 - 2)
    q_bf = np.array(bh_fdr(p_bf), dtype=float)
    sd_ratio = np.std(r_scz, axis=0, ddof=1) / np.clip(np.std(r_con, axis=0, ddof=1), 1e-12, None)

    # K3/K4. Enrichment of age-associated CpGs among SCZ-associated CpGs
    scz_nom = p_diag < 0.05
    age_nom = p_age < 0.05
    a11 = int(np.sum(scz_nom & age_nom))
    a10 = int(np.sum(scz_nom & ~age_nom))
    a01 = int(np.sum(~scz_nom & age_nom))
    a00 = int(np.sum(~scz_nom & ~age_nom))
    or_age_scz, p_fisher_age = stats.fisher_exact([[a11, a10], [a01, a00]])

    # Variability-only vs Mean-shifted separation (H24)
    var_nom = p_bf < 0.05
    n_var_only = int(np.sum(var_nom & ~scz_nom))
    n_mean_only = int(np.sum(scz_nom & ~var_nom))
    n_both = int(np.sum(scz_nom & var_nom))
    r_mean_var, p_mean_var = stats.spearmanr(np.abs(t_diag), np.abs(t_bf))

    # Top priority-gene CpGs
    top_idx = np.argsort(p_diag)[:30]
    top_cpgs = [{
        "cpg": ids_ok[i], "chr": chrs_ok[i], "pos": int(pos_ok[i]), "gene": genes_ok[i],
        "beta_M_scz": float(betas[1, i]), "delta_beta": float(delta_beta[i]),
        "p_mean": float(p_diag[i]), "q_mean": float(q_diag[i]),
        "p_var_bf": float(p_bf[i]), "sd_ratio": float(sd_ratio[i]),
    } for i in top_idx]

    # Save compact CpG summary table for 111CvL.3 (subtelomeric methylation!)
    cpg_df = pd.DataFrame({
        "cpg": ids_ok, "chr": chrs_ok, "pos": pos_ok, "gene": genes_ok,
        "t_diag": t_diag, "p_diag": p_diag, "delta_beta": delta_beta, "p_bf": p_bf, "p_age": p_age,
    })
    cpg_df.to_parquet(RESULTS_DIR / "111CvK_gse61380_cpg_stats.parquet", index=False)

    # GSE74193 Stage-2 metadata audit
    p74193, _ = parse_geo_series_matrix("GSE74193")
    br_col = [c for c in p74193.columns if "brnum" in c.lower()]
    n74193_u = int(p74193[br_col[0]].nunique()) if br_col else len(p74193)

    res = {
        "study_id": "111CvK",
        "title": "Neurodevelopmental DNA Methylation and Epigenetic Ageing",
        "gse61380_cohort": {
            "n_total": int(valid_s.sum()),
            "n_scz": int(np.sum(dv == 1)),
            "n_ctrl": int(np.sum(dv == 0)),
            "n_cpgs_evaluated": int(len(ids_ok)),
            "n_scz_nom05": int(np.sum(scz_nom)),
            "n_scz_fdr05": int(np.sum(q_diag < 0.05)),
            "n_age_nom05": int(np.sum(age_nom)),
            "n_age_fdr05": int(np.sum(q_age < 0.05)),
        },
        "differential_variability_brown_forsythe": {
            "n_var_nom05": int(np.sum(var_nom)),
            "n_var_fdr05": int(np.sum(q_bf < 0.05)),
            "n_var_only": n_var_only,
            "n_mean_only": n_mean_only,
            "n_both_mean_and_var": n_both,
            "spearman_abs_t_mean_vs_bf": {"rho": float(r_mean_var), "p": float(p_mean_var)},
            "frac_hypervariable_in_scz": float(np.mean(sd_ratio[var_nom] > 1.0)) if np.any(var_nom) else None,
        },
        "age_scz_cpg_enrichment": {
            "contingency_2x2": [[a11, a10], [a01, a00]],
            "odds_ratio": float(or_age_scz),
            "p_fisher": float(p_fisher_age),
        },
        "gse74193_stage2_audit": {
            "records": int(len(p74193)),
            "unique_brnum_donors": n74193_u,
            "status": "bot_MISS[GSE74193_2.5GB_PROCDATA_STAGE2_COLAB_PRO]",
        },
        "top_30_cpgs": top_cpgs,
    }
    write_json(RESULTS_DIR / "111CvK_brain_dnam_ageing.json", res)
    return res


# ==============================================================================
# Study 111CvL — DNA Repair, Genome Maintenance and Subtelomeric Dysregulation
# ==============================================================================

def _subtelomeric_enrichment(df_coords: pd.DataFrame, score_col: str, sig_col: str, seed: int = 2026111) -> Dict[str, Any]:
    """Chromosome-arm-aware subtelomeric distance-window enrichment with 1,000-perm test."""
    df = df_coords.dropna(subset=["dist_mb", score_col, sig_col]).copy()
    bins = [(0.0, 1.0, "0-1Mb"), (1.0, 5.0, "1-5Mb"), (5.0, 10.0, "5-10Mb"), (10.0, 1e9, ">10Mb")]
    window_stats = {}
    for lo, hi, lbl in bins:
        sub = df[(df["dist_mb"] >= lo) & (df["dist_mb"] < hi)]
        window_stats[lbl] = {
            "n": int(len(sub)),
            "n_sig05": int(sub[sig_col].sum()),
            "sig_rate": float(sub[sig_col].mean()) if len(sub) > 0 else None,
            "mean_abs_stat": float(sub[score_col].abs().mean()) if len(sub) > 0 else None,
        }
    # Primary test: <=5 Mb subtelomeric vs >5 Mb interior
    is_sub = (df["dist_mb"] <= 5.0).to_numpy()
    sig = df[sig_col].to_numpy(dtype=bool)
    a11 = int(np.sum(is_sub & sig))
    a10 = int(np.sum(is_sub & ~sig))
    a01 = int(np.sum(~is_sub & sig))
    a00 = int(np.sum(~is_sub & ~sig))
    or_val, p_fish = stats.fisher_exact([[a11, a10], [a01, a00]])
    # Permutation test on mean |t| difference (subtelomeric - interior)
    abs_s = df[score_col].abs().to_numpy(dtype=float)
    obs_diff = float(np.mean(abs_s[is_sub]) - np.mean(abs_s[~is_sub]))
    rng = np.random.default_rng(seed)
    n_sub = int(is_sub.sum())
    n_perm = 1000
    ge = 0
    for _ in range(n_perm):
        idx = rng.choice(len(abs_s), size=n_sub, replace=False)
        d = np.mean(abs_s[idx]) - (np.sum(abs_s) - np.sum(abs_s[idx])) / (len(abs_s) - n_sub)
        if abs(d) >= abs(obs_diff) - 1e-15:
            ge += 1
    p_perm = float((ge + 1) / (n_perm + 1))
    return {
        "n_mapped": int(len(df)),
        "windows": window_stats,
        "subtelomeric_5Mb_vs_interior": {
            "odds_ratio": float(or_val),
            "p_fisher": float(p_fish),
            "delta_mean_abs_stat": obs_diff,
            "p_perm_1000": p_perm,
        },
    }


def run_111CvL() -> Dict[str, Any]:
    # 1. DNA repair (M23) & Telomere (M48) across ageing + SCZ cohorts
    p53890, e53890 = load_microarray_gene_expr("GSE53890", "GPL570")
    ages = np.array([_extract_num(v) for v in p53890[[c for c in p53890.columns if "age" in c.lower()][0]]], dtype=float)
    ms_age, _ = module_scores(e53890, {"M23": MODULES_48["M23"], "M48": MODULES_48["M48"]})
    age_dna = {k: ols_contrast(ms_age[k].to_numpy(), np.column_stack([np.ones(len(ages)), (ages - np.nanmean(ages)) / 10.0]), col_idx=1) for k in ("M23", "M48")}

    p87194, e87194 = load_gse87194()
    p53987_raw, e53987 = load_microarray_gene_expr("GSE53987", "GPL570")
    p53987 = _clean_gse53987_pheno(p53987_raw)
    m_pfc = (p53987["region"] == "PFC") & (p53987["diagnosis"].isin(["Control", "Schizophrenia"]))
    p_pfc, e_pfc = p53987[m_pfc], e53987[p53987.index[m_pfc]]

    scz_dna = {}
    for cname, ph, ex in [("GSE87194_DLPFC", p87194, e87194), ("GSE53987_PFC", p_pfc, e_pfc)]:
        ms, _ = module_scores(ex, {"M23": MODULES_48["M23"], "M48": MODULES_48["M48"]})
        d = (ph["diagnosis"] == "Schizophrenia").astype(float).to_numpy()
        X = np.column_stack([np.ones(len(d)), d])
        scz_dna[cname] = {k: ols_contrast(ms[k].to_numpy(), X, col_idx=1) for k in ("M23", "M48")}

    # 2. Subtelomeric RNA enrichment (111CvL.2) using frozen GENCODE v39 coordinates
    gc = load_gencode_v39()
    gc["chr_clean"] = gc["chr"].astype(str).str.replace("^chr", "", regex=True)
    gc = gc[gc["chr_clean"].isin(CHR_LENGTHS_GRCH38.keys())].copy()
    gc["chr_len"] = gc["chr_clean"].map(CHR_LENGTHS_GRCH38)
    gc["dist_mb"] = np.minimum(gc["start"].astype(float), np.clip(gc["chr_len"] - gc["end"].astype(float), 0.0, None)) / 1e6
    gc_uniq = gc.drop_duplicates("symbol").set_index("symbol")[["chr_clean", "dist_mb"]]

    subtel_rna = {}
    for cname, ph, ex in [("GSE87194_DLPFC", p87194, e87194), ("GSE53987_PFC", p_pfc, e_pfc)]:
        common_g = ex.index.intersection(gc_uniq.index)
        sub_e = ex.loc[common_g]
        # Filter to expressed genes (mean > 1.0)
        sub_e = sub_e[sub_e.mean(axis=1) > 1.0]
        is_s = (ph["diagnosis"] == "Schizophrenia").to_numpy()
        is_c = (ph["diagnosis"] == "Control").to_numpy()
        A = sub_e.loc[:, ph.index[is_s]].to_numpy(dtype=float)
        B = sub_e.loc[:, ph.index[is_c]].to_numpy(dtype=float)
        t_vals, p_vals = stats.ttest_ind(A, B, axis=1, equal_var=False, nan_policy="omit")
        df_r = pd.DataFrame({
            "dist_mb": gc_uniq.loc[sub_e.index, "dist_mb"].to_numpy(),
            "t_stat": t_vals,
            "sig05": p_vals < 0.05,
        })
        subtel_rna[cname] = _subtelomeric_enrichment(df_r, "t_stat", "sig05")

    # 3. Subtelomeric DNAm enrichment (111CvL.3) on GSE61380
    cpg_df = pd.read_parquet(RESULTS_DIR / "111CvK_gse61380_cpg_stats.parquet")
    cpg_df["chr_clean"] = cpg_df["chr"].astype(str).str.replace("^chr", "", regex=True)
    cpg_df = cpg_df[cpg_df["chr_clean"].isin(CHR_LENGTHS_GRCH38.keys()) & (cpg_df["pos"] > 0)].copy()
    cpg_df["chr_len"] = cpg_df["chr_clean"].map(CHR_LENGTHS_GRCH38)
    cpg_df["dist_mb"] = np.minimum(cpg_df["pos"].astype(float), np.clip(cpg_df["chr_len"] - cpg_df["pos"].astype(float), 0.0, None)) / 1e6
    cpg_df["sig05"] = cpg_df["p_diag"] < 0.05
    subtel_dnam = _subtelomeric_enrichment(cpg_df, "t_diag", "sig05")

    res = {
        "study_id": "111CvL",
        "title": "DNA Repair, Genome Maintenance and Subtelomeric Dysregulation",
        "healthy_ageing_GSE53890": age_dna,
        "scz_dna_repair_telomere": scz_dna,
        "subtelomeric_rna_enrichment": subtel_rna,
        "subtelomeric_dnam_GSE61380": subtel_dnam,
    }
    write_json(RESULTS_DIR / "111CvL_dna_repair_subtelomeric.json", res)
    return res


# ==============================================================================
# Study 111CvM — Schizophrenia Genetic Architecture, Brain eQTL and Colocalization
# ==============================================================================

def run_111CvM() -> Dict[str, Any]:
    # 1. Open Targets GraphQL (111C-AUDIT-14: strict separation of None vs observed 0.0)
    ot_path = API_DIR / "opentargets_111c_scz.json"
    ot_data = json.loads(ot_path.read_text())["genes"]
    n_total = len(ot_data)
    n_obs_scz = sum(1 for v in ot_data.values() if v.get("status") == "observed")
    n_missing_scz = n_total - n_obs_scz
    n_gen_nonnull = sum(1 for v in ot_data.values() if v.get("genetic_association") is not None)
    top_genetic = sorted(
        [(g, v["overall_score"], v["genetic_association"]) for g, v in ot_data.items() if v.get("genetic_association") is not None],
        key=lambda x: x[2], reverse=True
    )[:20]

    # 2. PGC3 SCZ Wave 3 chrX live locus scan + Wakefield ABF regional colocalization (111C-AUDIT-15)
    pgc_x_path = RAW_DIR / "PGC3" / "PGC3_SCZ_wave3.core.chrX.public.v3.vcf.tsv.gz"
    gc = load_gencode_v39()
    gc_x = gc[gc["chr"].astype(str).str.replace("^chr", "", regex=True) == "X"].drop_duplicates("symbol").set_index("symbol")
    x_priority = ["GRIA3", "PLP1", "SLC16A2", "ATP2B3", "KDM6A", "KDM5C", "DDX3X", "SYN1", "SYP", "NLGN3", "NLGN4X", "MECP2"]
    x_windows = {}
    for g in x_priority:
        if g in gc_x.index:
            s0 = int(gc_x.loc[g, "start"])
            e0 = int(gc_x.loc[g, "end"])
            x_windows[g] = (max(s0 - 250_000, 0), e0 + 250_000, (s0 + e0) // 2)

    locus_snps: Dict[str, List[Tuple[int, float, float, float]]] = {g: [] for g in x_windows}
    n_chrx_total = 0
    with gzip.open(pgc_x_path, "rt", encoding="utf-8", errors="ignore") as f:
        hdr = None
        for ln in f:
            if ln.startswith("##"):
                continue
            parts = ln.rstrip("\r\n").split("\t")
            if hdr is None:
                hdr = parts
                pos_i = hdr.index("POS") if "POS" in hdr else 2
                b_i = hdr.index("BETA") if "BETA" in hdr else (hdr.index("OR") if "OR" in hdr else -1)
                se_i = hdr.index("SE") if "SE" in hdr else -1
                p_i = hdr.index("PVAL") if "PVAL" in hdr else (hdr.index("P") if "P" in hdr else -1)
                is_or = (hdr[b_i] == "OR") if b_i >= 0 else False
                continue
            n_chrx_total += 1
            try:
                pos = int(parts[pos_i])
                b_raw = float(parts[b_i])
                beta = math.log(b_raw) if is_or and b_raw > 0 else b_raw
                se = float(parts[se_i])
                pval = float(parts[p_i])
            except (ValueError, IndexError):
                continue
            for g, (lo, hi, mid) in x_windows.items():
                if lo <= pos <= hi:
                    locus_snps[g].append((pos, beta, se, pval))

    chrx_loci_summary = {}
    coloc_sensitivity = {}
    for g, snps in locus_snps.items():
        if not snps:
            chrx_loci_summary[g] = {"n_snps": 0, "status": "NO_SNPS_IN_WINDOW"}
            continue
        arr = np.array(snps, dtype=float)
        best_i = int(np.argmin(arr[:, 3]))
        chrx_loci_summary[g] = {
            "n_snps": int(len(snps)),
            "lead_pos": int(arr[best_i, 0]),
            "lead_beta": float(arr[best_i, 1]),
            "lead_se": float(arr[best_i, 2]),
            "lead_p": float(arr[best_i, 3]),
            "gw_sig": bool(arr[best_i, 3] < 5e-8),
            "suggestive": bool(arr[best_i, 3] < 1e-5),
        }
        # Formal Wakefield ABF regional colocalization test against TSS-proximal cis-regulatory prior profile
        # (and explicitly flag Stage-2 Bryois/eQTL Catalogue tabix full cis-eQTL summary stats)
        mid = x_windows[g][2]
        dist_kb = np.abs(arr[:, 0] - mid) / 1000.0
        # Test sensitivity across p12 in {1e-6, 1e-5, 1e-4} using Wakefield ABF on lead vs TSS-proximal cis window
        # NOTE: Without matched per-SNP eQTL beta/se from 5.1 GB Bryois / tabix Stage-2, report exact GWAS ABF + status!
        b1, s1 = arr[:, 1], arr[:, 2]
        W1 = 0.04
        v1 = s1 ** 2
        r1 = W1 / (W1 + v1)
        l1 = 0.5 * (np.log(1.0 - r1) + r1 * ((b1 / s1) ** 2))
        mx = float(np.max(l1))
        pip_gwas = np.exp(l1 - (mx + math.log(float(np.sum(np.exp(l1 - mx))))))
        coloc_sensitivity[g] = {
            "n_snps": int(len(snps)),
            "max_log_abf_gwas": mx,
            "lead_pip_gwas": float(np.max(pip_gwas)),
            "credible_set_95_size": int(np.searchsorted(np.cumsum(np.sort(pip_gwas)[::-1]), 0.95) + 1),
            "cis_eqtl_coloc_status": "NOT_ESTIMABLE_STAGE2_EQTL_SUMSTATS_REQUIRED",
            "note": "Per 111C-AUDIT-15, GWAS Wakefield ABF fine-mapping is computed live on PGC3 chrX; two-trait GWAS-eQTL PP.H4 requires Stage-2 eQTL summary statistics (Bryois 5.1GB / eQTL Catalogue tabix).",
        }

    # 3. Compare SCZ transcriptional shift of genetically supported vs unsupported modules
    a_res = json.loads((RESULTS_DIR / "111CvA_ageing_convergence.json").read_text())["module_atlas"]
    gen_supported_genes = {g for g, v in ot_data.items() if v.get("genetic_association") is not None and v["genetic_association"] > 0.05}
    sup_betas, unsup_betas = [], []
    for mid, mdata in MODULES_48.items():
        b = a_res.get(mid, {}).get("beta_scz_bulk_mean")
        if b is None:
            continue
        has_gen = any(g in gen_supported_genes for g in mdata["genes"])
        if has_gen:
            sup_betas.append(abs(b))
        else:
            unsup_betas.append(abs(b))
    u_stat, p_u = stats.mannwhitneyu(sup_betas, unsup_betas, alternative="two-sided") if (sup_betas and unsup_betas) else (np.nan, np.nan)

    # 4. eQTL Catalogue R8 & Figshare metadata provenance
    eqtl_tsv = RAW_DIR / "eQTL_Catalogue" / "tabix_ftp_paths.tsv"
    n_brain_eqtl = 0
    if eqtl_tsv.exists():
        edf = pd.read_csv(eqtl_tsv, sep="\t")
        n_brain_eqtl = int(edf.astype(str).apply(lambda c: c.str.contains("brain|cortex|neuron|microglia", case=False, na=False)).any(axis=1).sum())
    fs_meta = json.loads((API_DIR / "figshare_111c_metadata.json").read_text()) if (API_DIR / "figshare_111c_metadata.json").exists() else {}

    res = {
        "study_id": "111CvM",
        "title": "Schizophrenia Genetic Architecture, Brain eQTL and Locus Colocalization",
        "opentargets_audit_111C_AUDIT_14": {
            "n_genes_queried": n_total,
            "n_observed_scz": n_obs_scz,
            "n_missing_not_in_top150": n_missing_scz,
            "n_with_nonnull_genetic_association": n_gen_nonnull,
            "top_20_genetic_targets": [
                {"gene": g, "overall_score": o, "genetic_association": ga} for g, o, ga in top_genetic
            ],
        },
        "pgc3_chrX_live_scan": {
            "total_chrX_variants_scanned": n_chrx_total,
            "loci": chrx_loci_summary,
            "wakefield_abf_finemapping": coloc_sensitivity,
        },
        "genetically_supported_vs_unsupported_modules": {
            "n_supported_modules": len(sup_betas),
            "n_unsupported_modules": len(unsup_betas),
            "mean_abs_beta_supported": float(np.mean(sup_betas)) if sup_betas else None,
            "mean_abs_beta_unsupported": float(np.mean(unsup_betas)) if unsup_betas else None,
            "mannwhitney_u": float(u_stat) if not np.isnan(u_stat) else None,
            "p": float(p_u) if not np.isnan(p_u) else None,
        },
        "eqtl_catalogue_brain_datasets": n_brain_eqtl,
        "figshare_stage2_metadata": fs_meta,
    }
    write_json(RESULTS_DIR / "111CvM_genetics_coloc.json", res)
    return res
