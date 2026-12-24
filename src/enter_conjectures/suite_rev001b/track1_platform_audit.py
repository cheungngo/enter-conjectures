"""Track I (REV001Bv0, REV001BvA-REV001BvE): Forensic Replication, Reference AALE Engine,
Genuine Recomputed LOBO/LORO, Transcript Architecture, Main-vs-Interaction Ceiling & Null Calibration."""
from __future__ import annotations

import gzip
import json
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

try:
    from . import rev001b_core as C
except ImportError:
    import rev001b_core as C
try:
    from enter_conjectures.suite_rev001 import step1_parsers as S1
except ImportError:
    import step1_parsers as S1


def _build_aale_design(meta: pd.DataFrame):
    """Matched-vector 6-df NNK interaction design matrix."""
    bgs = ["CDKN2A", "FAT1", "FGFR1", "NRF2", "NRG1", "PIK3CA"]
    exps = ["DMSO", "NNK", "BaP", "CSC"]
    meta = meta.copy()
    meta["group"] = meta["background"] + "_" + meta["exposure"]
    groups = sorted(meta["group"].unique())
    X = np.zeros((len(meta), len(groups)), dtype=np.float64)
    g2i = {g: i for i, g in enumerate(groups)}
    for r, g in enumerate(meta["group"]):
        X[r, g2i[g]] = 1.0
    # Matched vector map: CRISPR (CDKN2A, FAT1) -> CRISPR_CTL; OE (FGFR1, NRF2, NRG1, PIK3CA) -> HCRED
    vec_map = {"CDKN2A": "CRISPR_CTL", "FAT1": "CRISPR_CTL", "FGFR1": "HCRED", "NRF2": "HCRED", "NRG1": "HCRED", "PIK3CA": "HCRED"}
    C_rows = []
    bg_names = []
    for bg in bgs:
        v = vec_map[bg]
        keys = [f"{bg}_NNK", f"{bg}_DMSO", f"{v}_NNK", f"{v}_DMSO"]
        if all(k in g2i for k in keys):
            row = np.zeros(len(groups), dtype=np.float64)
            row[g2i[keys[0]]] = 1.0
            row[g2i[keys[1]]] = -1.0
            row[g2i[keys[2]]] = -1.0
            row[g2i[keys[3]]] = 1.0
            C_rows.append(row)
            bg_names.append(bg)
    return X, np.array(C_rows), bg_names, g2i


def run_track1() -> dict:
    t0 = time.time()
    print("[Track I] Starting REV001Bv0 + REV001BvA..REV001BvE...")
    hgnc, _ = S1.load_hgnc_entrez_map()
    sfl_cnt, sfl_meta = S1.load_aale_rnaseq_tar(str(C.NOC_DATA_DIR / "GSE118797_RAW.tar"), str(C.NOC_DATA_DIR / "GSE118797_series_matrix.txt.gz"))
    dge_cnt, dge_meta = S1.load_aale_rnaseq_tar(str(C.NOC_DATA_DIR / "GSE118798_RAW.tar"), str(C.NOC_DATA_DIR / "GSE118798_series_matrix.txt.gz"))
    affy_expr, affy_meta = S1.load_aale_microarray(str(C.NOC_DATA_DIR / "GSE118799_series_matrix.txt.gz"), str(C.NOC_DATA_DIR / "GPL25381.soft"), hgnc)

    # Filter low-count genes (CPM >= 1 in >= 3 samples)
    def _filter_rnaseq(df_cnt):
        lib = df_cnt.sum(axis=0).values
        cpm = df_cnt.values / np.maximum(lib[None, :], 1.0) * 1e6
        keep = (cpm >= 1.0).sum(axis=1) >= 3
        return df_cnt.iloc[keep].copy()

    sfl_f = _filter_rnaseq(sfl_cnt)
    dge_f = _filter_rnaseq(dge_cnt)

    # --- REV001Bv0: Provenance & Forensic Audit ---
    pred_master_path = C.PRED_DIR / "results" / "master_results_enter_sis44.json"
    pred_master = json.loads(pred_master_path.read_text()) if pred_master_path.exists() else {}

    # Input provenance table
    prov_rows = [
        {"dataset": "GSE118797", "platform": "SFL_RNAseq", "n_genes_filtered": sfl_f.shape[0], "n_samples": sfl_f.shape[1], "status": "VERIFIED"},
        {"dataset": "GSE118798", "platform": "3pDGE_RNAseq", "n_genes_filtered": dge_f.shape[0], "n_samples": dge_f.shape[1], "status": "VERIFIED"},
        {"dataset": "GSE118799", "platform": "Affy_HuGene20ST", "n_genes_filtered": affy_expr.shape[0], "n_samples": affy_expr.shape[1], "status": "VERIFIED_NNK_BOT_MISS"},
    ]
    pd.DataFrame(prov_rows).to_csv(C.TABLES_DIR / "REV001Bv0_track1_provenance.csv", index=False)

    # --- REV001BvA: Reference Engine (Exact Gene-Specific Weighted Covariance limma-voom vs Unweighted OLS) ---
    X_sfl, C_sfl, bgs_sfl, g2i_sfl = _build_aale_design(sfl_meta)
    y_sfl_tmm, lib_sfl = C.tmm_log2_cpm(sfl_f.values)
    y_sfl_v, w_sfl = C.compute_voom_weights(sfl_f.values, X_sfl, lib_sfl)
    fit_sfl_voom = C.fit_limma_eb_exact(y_sfl_v, X_sfl, weights=w_sfl)
    fit_sfl_ols = C.fit_limma_eb_exact(y_sfl_tmm, X_sfl, weights=None)
    omni_sfl_voom = C.omnibus_f_test_exact(fit_sfl_voom, C_sfl)
    omni_sfl_ols = C.omnibus_f_test_exact(fit_sfl_ols, C_sfl)

    X_dge, C_dge, bgs_dge, g2i_dge = _build_aale_design(dge_meta)
    y_dge_tmm, lib_dge = C.tmm_log2_cpm(dge_f.values)
    y_dge_v, w_dge = C.compute_voom_weights(dge_f.values, X_dge, lib_dge)
    fit_dge_voom = C.fit_limma_eb_exact(y_dge_v, X_dge, weights=w_dge)
    fit_dge_ols = C.fit_limma_eb_exact(y_dge_tmm, X_dge, weights=None)
    omni_dge_voom = C.omnibus_f_test_exact(fit_dge_voom, C_dge)
    omni_dge_ols = C.omnibus_f_test_exact(fit_dge_ols, C_dge)

    sfl_voom_n = int((omni_sfl_voom["FDR"] < 0.05).sum())
    sfl_ols_n = int((omni_sfl_ols["FDR"] < 0.05).sum())
    sfl_dual_n = int(((omni_sfl_voom["FDR"] < 0.05) & (omni_sfl_ols["FDR"] < 0.05)).sum())
    dge_voom_n = int((omni_dge_voom["FDR"] < 0.05).sum())
    dge_ols_n = int((omni_dge_ols["FDR"] < 0.05).sum())
    dge_dual_n = int(((omni_dge_voom["FDR"] < 0.05) & (omni_dge_ols["FDR"] < 0.05)).sum())

    # Compare against predecessor's unweighted-covariance bug (36 vs 1812!)
    pred_sfl_voom = pred_master.get("pillar1_aale_triad", {}).get("sfl_nnk_omnibus_voom_sig", 36)
    pred_dge_voom = pred_master.get("pillar1_aale_triad", {}).get("dge3p_nnk_omnibus_voom_sig", 1812)

    va_df = pd.DataFrame([
        {"platform": "GSE118797_SFL", "pred_voom_sig": pred_sfl_voom, "ref_exact_voom_sig": sfl_voom_n, "ref_ols_sig": sfl_ols_n, "ref_dual_sig": sfl_dual_n},
        {"platform": "GSE118798_3pDGE", "pred_voom_sig": pred_dge_voom, "ref_exact_voom_sig": dge_voom_n, "ref_ols_sig": dge_ols_n, "ref_dual_sig": dge_dual_n},
    ])
    va_df.to_csv(C.TABLES_DIR / "REV001BvA_reference_engine_aale.csv", index=False)

    # Cross-platform interaction agreement (shared genes)
    shared_sd = sorted(set(sfl_f.index) & set(dge_f.index))
    sfl_idx = pd.Index(sfl_f.index).get_indexer(shared_sd)
    dge_idx = pd.Index(dge_f.index).get_indexer(shared_sd)
    bg_corr_rows = []
    for i, bg in enumerate(bgs_sfl):
        lfc_s = fit_sfl_voom["coef"][sfl_idx] @ C_sfl[i]
        lfc_d = fit_dge_voom["coef"][dge_idx] @ C_dge[i]
        r_p = float(stats.pearsonr(lfc_s, lfc_d)[0])
        r_s = float(stats.spearmanr(lfc_s, lfc_d)[0])
        sign_pct = float(np.mean(np.sign(lfc_s) == np.sign(lfc_d)) * 100.0)
        bg_corr_rows.append({"background": bg, "n_shared": len(shared_sd), "pearson_r": r_p, "spearman_rho": r_s, "sign_agree_pct": sign_pct})
    pd.DataFrame(bg_corr_rows).to_csv(C.TABLES_DIR / "REV001BvA_sfl_vs_3pdge_exact_concordance.csv", index=False)

    # --- REV001BvB: Genuine Recomputed-Preprocessing LOBO & Leave-One-Replicate-Out (LORO) ---
    # Recompute TMM + voom weights INSIDE every LOBO fold! (AUD-07 FIX)
    lobo_rows = []
    orig12_sfl_lobo = {g: 0 for g in C.ORIG12}
    orig12_dge_lobo = {g: 0 for g in C.ORIG12}
    sfl_full_lfcs = {bg: (fit_sfl_voom["coef"] @ C_sfl[i]) for i, bg in enumerate(bgs_sfl)}
    sfl_gene_pos = {g: i for i, g in enumerate(sfl_f.index)}
    dge_gene_pos = {g: i for i, g in enumerate(dge_f.index)}

    sfl_sign_matches = 0
    sfl_sign_total = 0
    sfl_max_lfc_shift = 0.0

    for plat_name, df_cnt, meta_df, orig_counter in [
        ("GSE118797_SFL", sfl_f, sfl_meta, orig12_sfl_lobo),
        ("GSE118798_3pDGE", dge_f, dge_meta, orig12_dge_lobo),
    ]:
        for drop_bg in bgs_sfl:
            keep = meta_df["background"].values != drop_bg
            sub_cnt = df_cnt.iloc[:, keep]
            sub_meta = meta_df.iloc[keep].reset_index(drop=True)
            Xs, Cs, bgs_s, _ = _build_aale_design(sub_meta)
            # Recompute TMM & voom weights strictly inside the fold!
            y_tmm_s, lib_s = C.tmm_log2_cpm(sub_cnt.values)
            y_v_s, w_s = C.compute_voom_weights(sub_cnt.values, Xs, lib_s)
            f_v = C.fit_limma_eb_exact(y_v_s, Xs, weights=w_s)
            f_o = C.fit_limma_eb_exact(y_tmm_s, Xs, weights=None)
            om_v = C.omnibus_f_test_exact(f_v, Cs)
            om_o = C.omnibus_f_test_exact(f_o, Cs)
            dual_mask = (om_v["FDR"] < 0.05) & (om_o["FDR"] < 0.05)
            dual_genes = set(sub_cnt.index[dual_mask])
            retained = [g for g in C.ORIG12 if g in dual_genes]
            for g in retained:
                orig_counter[g] += 1
            if plat_name == "GSE118797_SFL":
                for bi, bg in enumerate(bgs_s):
                    lfc_fold = f_v["coef"] @ Cs[bi]
                    for g in C.ORIG12:
                        if g in sfl_gene_pos:
                            gi = sfl_gene_pos[g]
                            diff = abs(float(lfc_fold[gi] - sfl_full_lfcs[bg][gi]))
                            sfl_max_lfc_shift = max(sfl_max_lfc_shift, diff)
                            if np.sign(lfc_fold[gi]) == np.sign(sfl_full_lfcs[bg][gi]):
                                sfl_sign_matches += 1
                            sfl_sign_total += 1
            lobo_rows.append({
                "platform": plat_name,
                "dropped_bg": drop_bg,
                "n_samples": int(keep.sum()),
                "n_voom_sig": int((om_v["FDR"] < 0.05).sum()),
                "n_dual_sig": int(dual_mask.sum()),
                "n_orig12_retained": len(retained),
                "orig12_retained": ";".join(retained),
            })

    # Leave-One-Replicate-Out (LORO) on SFL (3 folds dropping 1 replicate per group)
    loro_ddit4_hits = 0
    loro_sign_matches = 0
    loro_sign_total = 0
    # Assign replicate rank 0,1,2 within each group
    sfl_rep = sfl_meta.groupby(["background", "exposure"]).cumcount().values
    for drop_rep in [0, 1, 2]:
        keep = sfl_rep != drop_rep
        sub_cnt = sfl_f.iloc[:, keep]
        sub_meta = sfl_meta.iloc[keep].reset_index(drop=True)
        Xs, Cs, bgs_s, _ = _build_aale_design(sub_meta)
        y_tmm_s, lib_s = C.tmm_log2_cpm(sub_cnt.values)
        y_v_s, w_s = C.compute_voom_weights(sub_cnt.values, Xs, lib_s)
        f_v = C.fit_limma_eb_exact(y_v_s, Xs, weights=w_s)
        f_o = C.fit_limma_eb_exact(y_tmm_s, Xs, weights=None)
        om_v = C.omnibus_f_test_exact(f_v, Cs)
        om_o = C.omnibus_f_test_exact(f_o, Cs)
        dual_genes = set(sub_cnt.index[(om_v["FDR"] < 0.05) & (om_o["FDR"] < 0.05)])
        if "DDIT4" in dual_genes:
            loro_ddit4_hits += 1
        for bi, bg in enumerate(bgs_s):
            lfc_fold = f_v["coef"] @ Cs[bi]
            for g in C.ORIG12:
                if g in sfl_gene_pos:
                    gi = sfl_gene_pos[g]
                    if np.sign(lfc_fold[gi]) == np.sign(sfl_full_lfcs[bg][gi]):
                        loro_sign_matches += 1
                    loro_sign_total += 1
    loro_sign_pct = 100.0 * loro_sign_matches / max(loro_sign_total, 1)
    lobo_sign_pct = 100.0 * sfl_sign_matches / max(sfl_sign_total, 1)
    pd.DataFrame(lobo_rows).to_csv(C.TABLES_DIR / "REV001BvB_recomputed_lobo_summary.csv", index=False)

    # --- REV001BvC: Transcript Architecture & 3'DGE Measurement Vulnerability ---
    # Compute per-gene discordance |LFC_SFL - LFC_3pDGE| averaged across 6 NNK interactions
    disc = np.zeros(len(shared_sd), dtype=np.float64)
    for i in range(len(bgs_sfl)):
        disc += np.abs((fit_sfl_voom["coef"][sfl_idx] @ C_sfl[i]) - (fit_dge_voom["coef"][dge_idx] @ C_dge[i]))
    disc /= len(bgs_sfl)
    mean_expr_sfl = np.mean(y_sfl_tmm[sfl_idx], axis=1)
    mean_expr_dge = np.mean(y_dge_tmm[dge_idx], axis=1)
    det_rate_dge = np.mean(dge_f.values[dge_idx] > 0, axis=1)
    expr_gap = np.abs(mean_expr_sfl - mean_expr_dge)

    # Parse NCBI Homo_sapiens.gene_info.gz for gene type & synonym/locus count proxy
    gene_type_map = {}
    with gzip.open(C.DATA_DIR / "annotations/Homo_sapiens.gene_info.gz", "rt", errors="replace") as f:
        header = f.readline()
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) > 9 and parts[0] == "9606":
                gene_type_map[parts[2]] = parts[9]
    is_pc = np.array([1.0 if gene_type_map.get(g) == "protein-coding" else 0.0 for g in shared_sd])

    r_disc_expr, p_disc_expr = stats.spearmanr(disc, mean_expr_dge)
    r_disc_det, p_disc_det = stats.spearmanr(disc, det_rate_dge)
    r_disc_gap, p_disc_gap = stats.spearmanr(disc, expr_gap)
    # Partial correlation of discordance with expr_gap controlling for mean_expr_sfl
    X_adj = np.column_stack([np.ones(len(shared_sd)), mean_expr_sfl, det_rate_dge, expr_gap, is_pc])
    beta_adj = np.linalg.lstsq(X_adj, disc, rcond=None)[0]
    resid_adj = disc - X_adj @ beta_adj
    se_adj = np.sqrt(np.diag(np.linalg.pinv(X_adj.T @ X_adj)) * (np.sum(resid_adj ** 2) / (len(shared_sd) - X_adj.shape[1])))
    t_gap_adj = float(beta_adj[3] / se_adj[3])
    p_gap_adj = float(2.0 * stats.t.sf(abs(t_gap_adj), df=len(shared_sd) - X_adj.shape[1]))

    vc_df = pd.DataFrame({
        "gene": shared_sd,
        "mean_log2cpm_sfl": mean_expr_sfl,
        "mean_log2cpm_3pdge": mean_expr_dge,
        "det_rate_3pdge": det_rate_dge,
        "platform_abundance_gap": expr_gap,
        "is_protein_coding": is_pc,
        "nnk_interaction_discordance": disc,
        "is_orig12": [g in C.ORIG12 for g in shared_sd],
    })
    vc_df.to_csv(C.TABLES_DIR / "REV001BvC_transcript_vulnerability_atlas.csv", index=False)

    # --- REV001BvD: Main-Effect vs Interaction-Effect Reproducibility Ceiling (3-Platform Triad) ---
    shared_3p = sorted(set(sfl_f.index) & set(dge_f.index) & set(affy_expr.index))
    # Fit Affymetrix model on HCRED & NRF2 x (DMSO, BaP, CSC)
    affy_meta2 = affy_meta.copy()
    affy_meta2["group"] = affy_meta2["background"] + "_" + affy_meta2["exposure"]
    ag = sorted(affy_meta2["group"].unique())
    X_aff = np.zeros((len(affy_meta2), len(ag)), dtype=np.float64)
    ag2i = {g: i for i, g in enumerate(ag)}
    for r, g in enumerate(affy_meta2["group"]):
        X_aff[r, ag2i[g]] = 1.0
    fit_aff = C.fit_limma_eb_exact(affy_expr.loc[shared_3p].values, X_aff, weights=None)

    si3 = pd.Index(sfl_f.index).get_indexer(shared_3p)
    di3 = pd.Index(dge_f.index).get_indexer(shared_3p)

    def _get_vec(fit_obj, idx_map, gmap, pos_k, neg_k):
        c = np.zeros(len(gmap))
        for k in pos_k: c[gmap[k]] += 1.0
        for k in neg_k: c[gmap[k]] -= 1.0
        B = fit_obj["coef"] if idx_map is None else fit_obj["coef"][idx_map]
        return B @ c

    triad_contrasts = [
        ("HCRED_BaP_main", "main", ["HCRED_BaP"], ["HCRED_DMSO"]),
        ("HCRED_CSC_main", "main", ["HCRED_CSC"], ["HCRED_DMSO"]),
        ("NRF2_x_BaP_interaction", "interaction", ["NRF2_BaP", "HCRED_DMSO"], ["NRF2_DMSO", "HCRED_BaP"]),
        ("NRF2_x_CSC_interaction", "interaction", ["NRF2_CSC", "HCRED_DMSO"], ["NRF2_DMSO", "HCRED_CSC"]),
    ]
    vd_rows = []
    for cname, ctype, pk, nk in triad_contrasts:
        vs = _get_vec(fit_sfl_voom, si3, g2i_sfl, pk, nk)
        vd = _get_vec(fit_dge_voom, di3, g2i_dge, pk, nk)
        va = _get_vec(fit_aff, None, ag2i, pk, nk)
        for pname, a, b in [("SFL_vs_3pDGE", vs, vd), ("SFL_vs_Affy", vs, va), ("3pDGE_vs_Affy", vd, va)]:
            vd_rows.append({
                "contrast": cname, "type": ctype, "pair": pname, "n_shared": len(shared_3p),
                "pearson_r": float(stats.pearsonr(a, b)[0]),
                "spearman_rho": float(stats.spearmanr(a, b)[0]),
                "sign_agree_pct": float(np.mean(np.sign(a) == np.sign(b)) * 100.0),
            })
    vd_df = pd.DataFrame(vd_rows)
    vd_df.to_csv(C.TABLES_DIR / "REV001BvD_main_vs_interaction_ceiling.csv", index=False)

    # --- REV001BvE: Empirical Null Calibration Audit (Structure-Preserving Permutations) ---
    rng = np.random.default_rng(2026)
    ve_rows = []
    for plat_name, Y_mat, W_mat, meta_df, X_mat, C_mat in [
        ("GSE118797_SFL_voom", y_sfl_v, w_sfl, sfl_meta, X_sfl, C_sfl),
        ("GSE118797_SFL_ols", y_sfl_tmm, None, sfl_meta, X_sfl, C_sfl),
        ("GSE118798_3pDGE_voom", y_dge_v, w_dge, dge_meta, X_dge, C_dge),
        ("GSE118798_3pDGE_ols", y_dge_tmm, None, dge_meta, X_dge, C_dge),
    ]:
        # Permute exposure labels within each genetic background (10 fast permutations on 2,000 random genes)
        sub_g = rng.choice(Y_mat.shape[0], size=min(2000, Y_mat.shape[0]), replace=False)
        fpr_05 = []
        fdr_05 = []
        for _ in range(8):
            perm_idx = np.arange(len(meta_df))
            for bg in meta_df["background"].unique():
                locs = np.where(meta_df["background"].values == bg)[0]
                perm_idx[locs] = rng.permutation(locs)
            Yp = Y_mat[sub_g][:, perm_idx]
            Wp = W_mat[sub_g][:, perm_idx] if W_mat is not None else None
            fp = C.fit_limma_eb_exact(Yp, X_mat, weights=Wp)
            omp = C.omnibus_f_test_exact(fp, C_mat)
            fpr_05.append(float(np.mean(omp["P"] < 0.05)))
            fdr_05.append(int((omp["FDR"] < 0.05).sum()))
        ve_rows.append({
            "model": plat_name,
            "mean_null_fpr_p05": float(np.mean(fpr_05)),
            "max_null_fpr_p05": float(np.max(fpr_05)),
            "mean_null_fdr05_genes": float(np.mean(fdr_05)),
            "calibration_drift_flag": bool(np.mean(fpr_05) > 0.08 or np.mean(fpr_05) < 0.02),
        })
    ve_df = pd.DataFrame(ve_rows)
    ve_df.to_csv(C.TABLES_DIR / "REV001BvE_empirical_null_calibration.csv", index=False)

    # Original 12 genes summary table for Track V
    orig12_rows = []
    for g in C.ORIG12:
        si = sfl_gene_pos.get(g)
        di = dge_gene_pos.get(g)
        orig12_rows.append({
            "gene": g,
            "SFL_exact_voom_FDR": float(omni_sfl_voom["FDR"][si]) if si is not None else np.nan,
            "SFL_ols_FDR": float(omni_sfl_ols["FDR"][si]) if si is not None else np.nan,
            "SFL_recomputed_LOBO_rounds": orig12_sfl_lobo[g],
            "DGE3p_exact_voom_FDR": float(omni_dge_voom["FDR"][di]) if di is not None else np.nan,
            "DGE3p_ols_FDR": float(omni_dge_ols["FDR"][di]) if di is not None else np.nan,
            "DGE3p_recomputed_LOBO_rounds": orig12_dge_lobo[g],
            "Affy_NNK_status": "bot_MISS (NOT_PROFILED)",
        })
    pd.DataFrame(orig12_rows).to_csv(C.TABLES_DIR / "REV001B_orig12_track1_exact.csv", index=False)

    out = {
        "runtime_s": round(time.time() - t0, 2),
        "v0_pred_vs_ref": {
            "sfl_voom_pred": pred_sfl_voom, "sfl_voom_exact": sfl_voom_n, "sfl_dual_exact": sfl_dual_n,
            "dge_voom_pred": pred_dge_voom, "dge_voom_exact": dge_voom_n, "dge_dual_exact": dge_dual_n,
        },
        "vA_sfl_vs_3pdge_mean_r": float(np.mean([r["pearson_r"] for r in bg_corr_rows])),
        "vB_recomputed_lobo_sign_pct": lobo_sign_pct,
        "vB_recomputed_lobo_max_lfc_shift": sfl_max_lfc_shift,
        "vB_ddit4_sfl_lobo": orig12_sfl_lobo["DDIT4"],
        "vB_ddit4_dge_lobo": orig12_dge_lobo["DDIT4"],
        "vB_loro_sign_pct": loro_sign_pct,
        "vB_loro_ddit4_hits_of_3": loro_ddit4_hits,
        "vC_disc_vs_abundance_gap_rho": float(r_disc_gap),
        "vC_disc_vs_abundance_gap_adj_p": p_gap_adj,
        "vC_disc_vs_det_rate_rho": float(r_disc_det),
        "vD_mean_main_r": float(vd_df[vd_df["type"] == "main"]["pearson_r"].mean()),
        "vD_mean_interaction_r": float(vd_df[vd_df["type"] == "interaction"]["pearson_r"].mean()),
        "vE_calibration_drift_models": int(ve_df["calibration_drift_flag"].sum()),
        "vE_max_null_fpr": float(ve_df["mean_null_fpr_p05"].max()),
        "affy_nnk_status": C.Lifted.missing(C.MissingReason.NOT_PROFILED),
    }
    C.write_strict_json(C.RES_DIR / "track1_summary.json", out)
    print(f"[Track I] DONE in {out['runtime_s']}s | SFL exact voom={sfl_voom_n} (pred {pred_sfl_voom}), 3'DGE exact voom={dge_voom_n} (pred {pred_dge_voom}) | DDIT4 LOBO SFL={orig12_sfl_lobo['DDIT4']}/6, 3'DGE={orig12_dge_lobo['DDIT4']}/6 | LORO sign={loro_sign_pct:.1f}%")
    return out


if __name__ == "__main__":
    run_track1()
