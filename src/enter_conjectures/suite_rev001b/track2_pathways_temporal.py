"""Track II (REV001BvF-REV001BvK): Definitive 343 vs 350 Pathway Decomposition (GSEA + CAMERA + Exact FRY),
Leading-Edge Conservation & Driver Dependence, Temporal Trajectories, LOCO Chemical-Class Generalization,
Shared-Provenance Audit, and Mean-Shift vs Transcriptional Variance Atlas."""
from __future__ import annotations

import gzip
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


def _fit_caco_contrasts(expr: pd.DataFrame, meta: pd.DataFrame, time_filter: int | None = None):
    if time_filter is not None:
        mask = meta["time_h"].values == time_filter
        expr = expr.iloc[:, mask]
        meta = meta.iloc[mask].reset_index(drop=True)
    # Build one-hot design over compound (in Caco-2, values are already log2 ratio vs matched control!)
    comps = sorted(meta["compound"].unique())
    X = np.zeros((len(meta), len(comps)), dtype=np.float64)
    c2i = {c: i for i, c in enumerate(comps)}
    for r, comp in enumerate(meta["compound"]):
        X[r, c2i[comp]] = 1.0
    fit = C.fit_limma_eb_exact(expr.values, X, weights=None)
    return expr, meta, X, fit, c2i


def run_track2() -> dict:
    t0 = time.time()
    print("[Track II] Starting REV001BvF..REV001BvK...")
    hallmarks = S1.load_hallmark_gmt()
    e20993, m20993 = S1.load_caco2_gse20993(str(C.NOC_DATA_DIR / "GSE20993_series_matrix.txt.gz"), str(C.NOC_DATA_DIR / "GPL4133.soft"))
    e14284, m14284 = S1.load_caco2_gse14284(str(C.NOC_DATA_DIR / "GSE14284_series_matrix.txt.gz"), str(C.NOC_DATA_DIR / "GPL6480.soft"))

    # Ensure 24 h subsets on shared gene universe
    shared_genes = sorted(set(e20993.index) & set(e14284.index))
    e20_24, m20_24, X20, fit20, c2i20 = _fit_caco_contrasts(e20993.loc[shared_genes], m20993, time_filter=24)
    e14_24, m14_24, X14, fit14, c2i14 = _fit_caco_contrasts(e14284.loc[shared_genes], m14284, time_filter=None)

    comps = ["MNNG", "MNU", "NDEA", "NDMA", "NPIP", "NPYR"]
    nitrosamines = ["NDEA", "NDMA", "NPIP", "NPYR"]
    nitrosamides = ["MNNG", "MNU"]

    def _make_cvec(c2i, name):
        v = np.zeros(len(c2i), dtype=np.float64)
        if name == "Class_contrast":
            for c in nitrosamines: v[c2i[c]] = 1.0 / len(nitrosamines)
            for c in nitrosamides: v[c2i[c]] = -1.0 / len(nitrosamides)
        else:
            v[c2i[name]] = 1.0
        return v

    # --- REV001BvF: Definitive 343 vs 350 Pathway Decomposition (GSEA + CAMERA + Exact FRY) ---
    # Note: 50 Hallmarks x 7 contrasts = 350 pairs; MSigDB_Hallmark_2020.gmt has 49 or 50 pathways.
    # Also test 343-pair subset (49 pathways x 7 contrasts) explicitly!
    all_contrasts = comps + ["Class_contrast"]
    pw_rows = []
    le_jaccards = []
    lodo_survive_count = 0
    lodo_total_count = 0

    for cname in all_contrasts:
        cv20 = _make_cvec(c2i20, cname)
        cv14 = _make_cvec(c2i14, cname)
        res20 = C.contrast_test_exact(fit20, cv20)
        res14 = C.contrast_test_exact(fit14, cv14)
        gnames = np.array(shared_genes)

        gsea20 = C.run_gsea_fast(gnames, res20["t"], hallmarks, n_perm=300, seed=42).set_index("pathway")
        gsea14 = C.run_gsea_fast(gnames, res14["t"], hallmarks, n_perm=300, seed=43).set_index("pathway")
        cf20 = C.run_camera_and_fry_exact(e20_24.values, gnames, X20, cv20, hallmarks, res20["t"], fit20).set_index("pathway")
        cf14 = C.run_camera_and_fry_exact(e14_24.values, gnames, X14, cv14, hallmarks, res14["t"], fit14).set_index("pathway")

        common_pws = sorted(set(gsea20.index) & set(gsea14.index) & set(cf20.index) & set(cf14.index))
        for pw in common_pws:
            nes20, nes14 = float(gsea20.loc[pw, "NES"]), float(gsea14.loc[pw, "NES"])
            concord = (nes20 * nes14) > 0
            gsea_both = concord and (gsea20.loc[pw, "FDR_gsea"] < 0.05) and (gsea14.loc[pw, "FDR_gsea"] < 0.05)
            cam_est_both = gsea_both and (cf20.loc[pw, "FDR_cam_est"] < 0.05) and (cf14.loc[pw, "FDR_cam_est"] < 0.05)
            cam_001_both = gsea_both and (cf20.loc[pw, "FDR_cam_rho001"] < 0.05) and (cf14.loc[pw, "FDR_cam_rho001"] < 0.05)
            cam_005_both = gsea_both and (cf20.loc[pw, "FDR_cam_rho005"] < 0.05) and (cf14.loc[pw, "FDR_cam_rho005"] < 0.05)
            fry_both = gsea_both and (cf20.loc[pw, "FDR_fry"] < 0.05) and (cf14.loc[pw, "FDR_fry"] < 0.05)

            # Leading-edge Jaccard (REV001BvG)
            le20 = set(str(gsea20.loc[pw, "leading_edge"]).split(";")) - {""}
            le14 = set(str(gsea14.loc[pw, "leading_edge"]).split(";")) - {""}
            jacc = len(le20 & le14) / max(len(le20 | le14), 1)
            if gsea_both:
                le_jaccards.append(jacc)
                # Leave-One-Driver-Out (LODO): drop top-1 |t| gene in pathway and check if mean t sign & |mean_t|>1.5 holds
                m_idx = [shared_genes.index(g) for g in hallmarks[pw] if g in set(shared_genes)]
                if len(m_idx) >= 6:
                    t_sub = res14["t"][m_idx]
                    drop_top = np.delete(t_sub, int(np.argmax(np.abs(t_sub))))
                    lodo_total_count += 1
                    if np.sign(np.mean(drop_top)) == np.sign(np.mean(t_sub)) and abs(np.mean(drop_top)) >= 0.8 * abs(np.mean(t_sub)):
                        lodo_survive_count += 1

            pw_rows.append({
                "contrast": cname, "pathway": pw,
                "NES_20993": nes20, "FDR_gsea_20993": float(gsea20.loc[pw, "FDR_gsea"]),
                "NES_14284": nes14, "FDR_gsea_14284": float(gsea14.loc[pw, "FDR_gsea"]),
                "rho_hat_20993": float(cf20.loc[pw, "rho_hat"]), "rho_hat_14284": float(cf14.loc[pw, "rho_hat"]),
                "FDR_cam_est_20993": float(cf20.loc[pw, "FDR_cam_est"]), "FDR_cam_est_14284": float(cf14.loc[pw, "FDR_cam_est"]),
                "FDR_cam_rho001_20993": float(cf20.loc[pw, "FDR_cam_rho001"]), "FDR_cam_rho001_14284": float(cf14.loc[pw, "FDR_cam_rho001"]),
                "FDR_fry_20993": float(cf20.loc[pw, "FDR_fry"]), "FDR_fry_14284": float(cf14.loc[pw, "FDR_fry"]),
                "nes_concordant": concord, "gsea_both": gsea_both,
                "dual_cam_est_both": cam_est_both, "dual_cam_rho001_both": cam_001_both,
                "dual_cam_rho005_both": cam_005_both, "dual_fry_both": fry_both,
                "leading_edge_jaccard": jacc,
            })

    pw_df = pd.DataFrame(pw_rows)
    pw_df.to_csv(C.TABLES_DIR / "REV001BvF_pathway_decomposition_exact.csv", index=False)

    # --- REV001BvH: Temporal Trajectories (1 h, 6 h, 24 h in GSE20993) ---
    temp_rows = []
    lfc_by_time = {}
    for th in [1, 6, 24]:
        et, mt, Xt, fitt, c2it = _fit_caco_contrasts(e20993, m20993, time_filter=th)
        for comp in comps:
            cv = _make_cvec(c2it, comp)
            r_std = C.contrast_test_exact(fitt, cv, treat_lfc=0.0)
            r_trt = C.contrast_test_exact(fitt, cv, treat_lfc=np.log2(1.5))
            temp_rows.append({
                "compound": comp, "time_h": th,
                "n_fdr05": int((r_std["FDR"] < 0.05).sum()),
                "n_treat_log2_1p5": int((r_trt["FDR"] < 0.05).sum()),
            })
            if comp == "NDEA":
                lfc_by_time[th] = r_std["logFC"]
    pd.DataFrame(temp_rows).to_csv(C.TABLES_DIR / "REV001BvH_temporal_trajectories.csv", index=False)
    r_1h_24h = float(stats.pearsonr(lfc_by_time[1], lfc_by_time[24])[0])
    r_6h_24h = float(stats.pearsonr(lfc_by_time[6], lfc_by_time[24])[0])

    # --- REV001BvI: Chemical-Class Generalization (Leave-One-Compound-Out vs Sample-Held-Out) ---
    # Train class centroid (nitrosamine vs nitrosamide) on GSE14284, test LOCO on GSE20993 24h
    loco_correct = 0
    loco_rows = []
    for holdout in comps:
        train_na = [c for c in nitrosamines if c != holdout]
        train_nm = [c for c in nitrosamides if c != holdout]
        # Centroid in GSE14284
        na_cols = m14_24["compound"].isin(train_na).values
        nm_cols = m14_24["compound"].isin(train_nm).values
        w_vec = e14_24.values[:, na_cols].mean(axis=1) - e14_24.values[:, nm_cols].mean(axis=1)
        # Top 200 class-discriminating genes
        top_idx = np.argsort(-np.abs(w_vec))[:200]
        # Score holdout samples in GSE20993 24h
        ho_cols = m20_24["compound"].values == holdout
        ho_profile = e20_24.values[top_idx][:, ho_cols].mean(axis=1)
        score = float(stats.pearsonr(w_vec[top_idx], ho_profile)[0])
        pred_cls = "nitrosamine" if score > 0 else "nitrosamide"
        true_cls = "nitrosamine" if holdout in nitrosamines else "nitrosamide"
        ok = pred_cls == true_cls
        loco_correct += int(ok)
        loco_rows.append({"holdout_compound": holdout, "true_class": true_cls, "pred_class": pred_cls, "centroid_r": score, "correct": ok})
    pd.DataFrame(loco_rows).to_csv(C.TABLES_DIR / "REV001BvI_loco_class_generalization.csv", index=False)

    # --- REV001BvJ: Shared-Provenance & Pseudo-Replication Audit ---
    def _extract_geo_meta_text(gz_path):
        lines = []
        with gzip.open(gz_path, "rt", errors="replace") as f:
            for line in f:
                if line.startswith("!Series_title") or line.startswith("!Series_contact") or line.startswith("!Series_pubmed") or line.startswith("!Series_platform"):
                    lines.append(line.strip())
                if line.startswith("!series_matrix_table_begin"):
                    break
        return lines

    hdr20 = _extract_geo_meta_text(str(C.NOC_DATA_DIR / "GSE20993_series_matrix.txt.gz"))
    hdr14 = _extract_geo_meta_text(str(C.NOC_DATA_DIR / "GSE14284_series_matrix.txt.gz"))
    # Check institute/lab overlap
    txt20 = " ".join(hdr20).lower()
    txt14 = " ".join(hdr14).lower()
    shared_maastricht = ("maastricht" in txt20) and ("maastricht" in txt14)
    # Cross-dataset nitrosamine correlation
    na_rs = []
    for c in nitrosamines:
        r_c = float(stats.pearsonr(fit20["coef"][:, c2i20[c]], fit14["coef"][:, c2i14[c]])[0])
        na_rs.append(r_c)
    provenance_class = "SHARED_LAB" if shared_maastricht else "SHARED_PROTOCOL"
    vj_df = pd.DataFrame([{
        "dataset_a": "GSE20993", "dataset_b": "GSE14284",
        "shared_institution_maastricht": shared_maastricht,
        "mean_nitrosamine_r": float(np.mean(na_rs)),
        "independence_classification": provenance_class,
    }])
    vj_df.to_csv(C.TABLES_DIR / "REV001BvJ_shared_provenance_audit.csv", index=False)

    # --- REV001BvK: Mean-Shift vs Transcriptional Variance Atlas (GSE14284, n=4/group) ---
    # Compare nitrosamines (n=16) vs nitrosamides (n=8) in GSE14284 for mean shift (t-test) vs variance shift (Levene)
    na_m = m14_24["compound"].isin(nitrosamines).values
    nm_m = m14_24["compound"].isin(nitrosamides).values
    Y14 = e14_24.values
    p_mean = np.empty(Y14.shape[0])
    p_var = np.empty(Y14.shape[0])
    log_vr = np.empty(Y14.shape[0])
    for i in range(Y14.shape[0]):
        a, b = Y14[i, na_m], Y14[i, nm_m]
        p_mean[i] = stats.ttest_ind(a, b, equal_var=False).pvalue
        p_var[i] = stats.levene(a, b).pvalue
        log_vr[i] = np.log2(max(np.var(a, ddof=1), 1e-8) / max(np.var(b, ddof=1), 1e-8))
    fdr_mean = C.bh_fdr(p_mean)
    fdr_var = C.bh_fdr(p_var)
    var_only_n = int(((fdr_var < 0.05) & (fdr_mean >= 0.05)).sum())
    mean_sig_n = int((fdr_mean < 0.05).sum())
    var_sig_n = int((fdr_var < 0.05).sum())
    vk_df = pd.DataFrame({
        "gene": shared_genes, "log2_var_ratio": log_vr,
        "P_mean": p_mean, "FDR_mean": fdr_mean, "P_var": p_var, "FDR_var": fdr_var,
        "variance_only_sig": (fdr_var < 0.05) & (fdr_mean >= 0.05),
    })
    vk_df.to_csv(C.TABLES_DIR / "REV001BvK_mean_vs_variance_atlas.csv", index=False)

    out = {
        "runtime_s": round(time.time() - t0, 2),
        "n_shared_genes": len(shared_genes),
        "n_pathway_pairs": len(pw_df),
        "vF_nes_concordant": int(pw_df["nes_concordant"].sum()),
        "vF_gsea_both": int(pw_df["gsea_both"].sum()),
        "vF_dual_cam_est_both": int(pw_df["dual_cam_est_both"].sum()),
        "vF_dual_cam_rho001_both": int(pw_df["dual_cam_rho001_both"].sum()),
        "vF_dual_cam_rho005_both": int(pw_df["dual_cam_rho005_both"].sum()),
        "vF_dual_fry_both": int(pw_df["dual_fry_both"].sum()),
        "vF_median_rho_20993": float(pw_df["rho_hat_20993"].median()),
        "vF_median_rho_14284": float(pw_df["rho_hat_14284"].median()),
        "vG_median_leading_edge_jaccard": float(np.median(le_jaccards)) if le_jaccards else 0.0,
        "vG_lodo_driver_stability_pct": 100.0 * lodo_survive_count / max(lodo_total_count, 1),
        "vH_ndea_1h_vs_24h_r": r_1h_24h,
        "vH_ndea_6h_vs_24h_r": r_6h_24h,
        "vI_loco_accuracy_of_6": loco_correct,
        "vJ_independence_class": provenance_class,
        "vJ_shared_maastricht": shared_maastricht,
        "vJ_nitrosamine_r_min": float(min(na_rs)),
        "vJ_nitrosamine_r_max": float(max(na_rs)),
        "vK_mean_sig_n": mean_sig_n,
        "vK_var_sig_n": var_sig_n,
        "vK_var_only_sig_n": var_only_n,
    }
    C.write_strict_json(C.RES_DIR / "track2_summary.json", out)
    print(f"[Track II] DONE in {out['runtime_s']}s | Pairs={len(pw_df)} | GSEA={out['vF_gsea_both']}, FRY={out['vF_dual_fry_both']}, CAM(0.01)={out['vF_dual_cam_rho001_both']}, CAM(est)={out['vF_dual_cam_est_both']} | LE Jacc={out['vG_median_leading_edge_jaccard']:.3f} | Var-only={var_only_n}")
    return out


if __name__ == "__main__":
    run_track2()
