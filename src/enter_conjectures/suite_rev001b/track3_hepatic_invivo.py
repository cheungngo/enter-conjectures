"""Track III (REV001BvL-REV001BvS): Recovered Open TG-GATEs Rat Liver Single & Repeat NDEA (True RMA),
Independent GSE304540 Rat Liver vs Bone Marrow RNA-seq Replication, Multicompound Hepatic Generalization (6 cohorts),
Generic Stress Mimic Challenge (APAP & Tunicamycin), Viability Decomposition, Factorial tPOD Uncertainty,
and Orthogonal Pathology/Biochemistry/Organ-Weight Concordance."""
from __future__ import annotations

import gzip
import sys
import time
import zipfile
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


def _de_high_vs_ctl(expr: pd.DataFrame, meta: pd.DataFrame, time_str: str | None = None):
    m = meta.copy()
    if time_str is not None:
        mask = m["SACRI_PERIOD"].astype(str).str.strip().values == time_str
        expr = expr.iloc[:, mask]
        m = m.iloc[mask].reset_index(drop=True)
    doses = pd.to_numeric(m["DOSE"], errors="coerce").fillna(0.0).values
    max_d = float(np.max(doses))
    keep = (doses == 0.0) | (doses == max_d)
    sub_e = expr.iloc[:, keep]
    sub_d = doses[keep]
    X = np.column_stack([np.ones(len(sub_d)), (sub_d == max_d).astype(np.float64)])
    fit = C.fit_limma_eb_exact(sub_e.values, X, weights=None)
    res_std = C.contrast_test_exact(fit, np.array([0.0, 1.0]), treat_lfc=0.0)
    res_trt = C.contrast_test_exact(fit, np.array([0.0, 1.0]), treat_lfc=np.log2(1.5))
    df = pd.DataFrame({
        "gene": sub_e.index,
        "logFC": res_std["logFC"],
        "t": res_std["t"],
        "P": res_std["P"],
        "FDR": res_std["FDR"],
        "FDR_treat": res_trt["FDR"],
    }).set_index("gene")
    return df, expr, m


def _pair_stats(df_a: pd.DataFrame, df_b: pd.DataFrame, hallmarks: dict, label: str):
    shared = sorted(set(df_a.index) & set(df_b.index))
    a = df_a.loc[shared]
    b = df_b.loc[shared]
    r_g = float(stats.pearsonr(a["logFC"].values, b["logFC"].values)[0])
    rho_g = float(stats.spearmanr(a["logFC"].values, b["logFC"].values)[0])
    sign_g = float(np.mean(np.sign(a["logFC"].values) == np.sign(b["logFC"].values)) * 100.0)
    gnames = np.array(shared)
    ga = C.run_gsea_fast(gnames, a["t"].values, hallmarks, n_perm=250, seed=101).set_index("pathway")
    gb = C.run_gsea_fast(gnames, b["t"].values, hallmarks, n_perm=250, seed=102).set_index("pathway")
    spw = sorted(set(ga.index) & set(gb.index))
    r_pw = float(stats.pearsonr(ga.loc[spw, "NES"].values, gb.loc[spw, "NES"].values)[0])
    sign_pw = float(np.mean(np.sign(ga.loc[spw, "NES"].values) == np.sign(gb.loc[spw, "NES"].values)) * 100.0)
    return {
        "comparison": label, "n_shared_genes": len(shared),
        "gene_pearson_r": r_g, "gene_spearman_rho": rho_g, "gene_sign_pct": sign_g,
        "n_shared_pw": len(spw), "pw_nes_r": r_pw, "pw_sign_pct": sign_pw,
    }


def run_track3() -> dict:
    t0 = time.time()
    print("[Track III] Starting REV001BvL..REV001BvS (True RMA on 10 Open TG-GATEs cohorts + GSE304540)...")
    hgnc, _ = S1.load_hgnc_entrez_map()
    r2h_ent = S1.load_rat_to_human_orthologs()
    r2h_sym = C.load_rat_symbol_to_human_orthologs()
    hallmarks = S1.load_hallmark_gmt()

    h_probe = (C.NOC_DATA_DIR / "hgu133plus2probe.tar.gz")
    r_probe = (C.NOC_DATA_DIR / "rat2302probe.tar.gz")
    gpl_h = (C.NOC_DATA_DIR / "GPL570.soft")
    gpl_r = (C.NOC_DATA_DIR / "GPL1355.soft")

    # Load Human PHH (NDEA, MNU, NMOR, APAP, Tunicamycin) via true Tukey median-polish RMA
    phh_ndea_e, phh_ndea_m = C.load_tggates_rma_exact((C.NOC_DATA_DIR / "tggates/ndea_phh.zip"), h_probe, gpl_h, hgnc)
    phh_mnu_e, phh_mnu_m = C.load_tggates_rma_exact((C.NOC_DATA_DIR / "tggates/mnu_phh.zip"), h_probe, gpl_h, hgnc)
    phh_nmor_e, phh_nmor_m = C.load_tggates_rma_exact(C.DATA_DIR / "tggates/nmor_phh.zip", h_probe, gpl_h, hgnc)
    phh_apap_e, phh_apap_m = C.load_tggates_rma_exact(C.DATA_DIR / "tggates/apap_phh.zip", h_probe, gpl_h, hgnc)
    phh_tun_e, phh_tun_m = C.load_tggates_rma_exact(C.DATA_DIR / "tggates/tunicamycin_phh.zip", h_probe, gpl_h, hgnc)

    # Load Rat PRH NDEA + Rat Liver In Vivo (Single NDEA, Repeat NDEA, Single MNU, Single NMOR) via 1:1 orthologs
    prh_ndea_e, prh_ndea_m = C.load_tggates_rma_exact((C.NOC_DATA_DIR / "tggates/ndea_prh.zip"), r_probe, gpl_r, hgnc, r2h_ent)
    rlv_s_ndea_e, rlv_s_ndea_m = C.load_tggates_rma_exact(C.DATA_DIR / "tggates/ndea_rat_single.zip", r_probe, gpl_r, hgnc, r2h_ent)
    rlv_r_ndea_e, rlv_r_ndea_m = C.load_tggates_rma_exact(C.DATA_DIR / "tggates/ndea_rat_repeat.zip", r_probe, gpl_r, hgnc, r2h_ent)
    rlv_s_mnu_e, rlv_s_mnu_m = C.load_tggates_rma_exact(C.DATA_DIR / "tggates/mnu_rat_single.zip", r_probe, gpl_r, hgnc, r2h_ent)
    rlv_s_nmor_e, rlv_s_nmor_m = C.load_tggates_rma_exact(C.DATA_DIR / "tggates/nmor_rat_single.zip", r_probe, gpl_r, hgnc, r2h_ent)

    print(f"  Loaded 10 TG-GATEs RMA cohorts in {time.time()-t0:.1f}s: RLV Single NDEA={rlv_s_ndea_e.shape}, RLV Repeat NDEA={rlv_r_ndea_e.shape}")

    # DE at 24 hr (or latest repeat period, e.g., 29 day)
    de_phh_ndea, e_phh_ndea24, m_phh_ndea24 = _de_high_vs_ctl(phh_ndea_e, phh_ndea_m, "24 hr")
    de_phh_mnu, e_phh_mnu24, m_phh_mnu24 = _de_high_vs_ctl(phh_mnu_e, phh_mnu_m, "24 hr")
    de_phh_nmor, e_phh_nmor24, m_phh_nmor24 = _de_high_vs_ctl(phh_nmor_e, phh_nmor_m, "24 hr")
    de_phh_apap, _, _ = _de_high_vs_ctl(phh_apap_e, phh_apap_m, "24 hr")
    de_phh_tun, _, _ = _de_high_vs_ctl(phh_tun_e, phh_tun_m, "24 hr")
    de_prh_ndea, e_prh_ndea24, m_prh_ndea24 = _de_high_vs_ctl(prh_ndea_e, prh_ndea_m, "24 hr")
    de_rlv_s_ndea, e_rlv_s_ndea24, m_rlv_s_ndea24 = _de_high_vs_ctl(rlv_s_ndea_e, rlv_s_ndea_m, "24 hr")
    # Latest repeat period in rlv_r_ndea_m
    rep_periods = sorted(rlv_r_ndea_m["SACRI_PERIOD"].astype(str).str.strip().unique())
    rep_target = "29 day" if "29 day" in rep_periods else rep_periods[-1]
    de_rlv_r_ndea, e_rlv_r_ndea, m_rlv_r_ndea = _de_high_vs_ctl(rlv_r_ndea_e, rlv_r_ndea_m, rep_target)
    de_rlv_s_mnu, _, _ = _de_high_vs_ctl(rlv_s_mnu_e, rlv_s_mnu_m, "24 hr")
    de_rlv_s_nmor, _, _ = _de_high_vs_ctl(rlv_s_nmor_e, rlv_s_nmor_m, "24 hr")

    # --- REV001BvN: Independent External Replication in GSE304540 (Rat Liver vs Bone Marrow RNA-seq) ---
    gse30_raw = pd.read_csv(C.DATA_DIR / "geo/GSE304540_raw_counts_All_Samples.txt.gz", sep="\t")
    sample_cols = [c for c in gse30_raw.columns if c.startswith("Sample ")]
    # Map rat gene Name -> strict 1:1 Human HGNC
    gse30_raw["hgnc"] = gse30_raw["Name"].astype(str).map(lambda s: r2h_sym.get(s) or r2h_sym.get(s.upper()))
    gse30_m = gse30_raw.dropna(subset=["hgnc"]).copy()
    gse30_m["_tot"] = gse30_m[sample_cols].sum(axis=1)
    gse30_m = gse30_m.sort_values("_tot", ascending=False).drop_duplicates("hgnc").set_index("hgnc")[sample_cols]
    # Filter CPM >= 1 in >= 3 samples
    lib30 = gse30_m.sum(axis=0).values
    keep30 = ((gse30_m.values / np.maximum(lib30[None, :], 1.0) * 1e6) >= 1.0).sum(axis=1) >= 3
    gse30_f = gse30_m.iloc[keep30].copy()

    # Sample order verified from series matrix: 1-4 Liver_Ctl, 5-8 Liver_NDEA, 9-12 BM_Ctl, 13-16 BM_NDEA
    groups30 = ["Liver_Ctl"] * 4 + ["Liver_NDEA"] * 4 + ["BM_Ctl"] * 4 + ["BM_NDEA"] * 4
    X30 = np.zeros((16, 4), dtype=np.float64)
    for i, g in enumerate(groups30):
        X30[i, ["Liver_Ctl", "Liver_NDEA", "BM_Ctl", "BM_NDEA"].index(g)] = 1.0
    _, lib30_f = C.tmm_log2_cpm(gse30_f.values)
    y30, w30 = C.compute_voom_weights(gse30_f.values, X30, lib30_f)
    fit30 = C.fit_limma_eb_exact(y30, X30, weights=w30)
    res30_liv = C.contrast_test_exact(fit30, np.array([-1.0, 1.0, 0.0, 0.0]))
    res30_bm = C.contrast_test_exact(fit30, np.array([0.0, 0.0, -1.0, 1.0]))
    res30_int = C.contrast_test_exact(fit30, np.array([-1.0, 1.0, 1.0, -1.0]))

    de_304540_liv = pd.DataFrame({"gene": gse30_f.index, "logFC": res30_liv["logFC"], "t": res30_liv["t"], "P": res30_liv["P"], "FDR": res30_liv["FDR"]}).set_index("gene")
    de_304540_bm = pd.DataFrame({"gene": gse30_f.index, "logFC": res30_bm["logFC"], "t": res30_bm["t"], "P": res30_bm["P"], "FDR": res30_bm["FDR"]}).set_index("gene")
    de_304540_liv.to_csv(C.TABLES_DIR / "REV001BvN_GSE304540_liver_de.csv")
    de_304540_bm.to_csv(C.TABLES_DIR / "REV001BvN_GSE304540_bonemarrow_de.csv")

    # --- Pairwise Concordances for vL, vM, vN, vO, vP ---
    conc_rows = [
        _pair_stats(de_prh_ndea, de_rlv_s_ndea, hallmarks, "vL_PRH_NDEA_vs_RLV_Single_NDEA"),
        _pair_stats(de_phh_ndea, de_rlv_s_ndea, hallmarks, "vL_PHH_NDEA_vs_RLV_Single_NDEA"),
        _pair_stats(de_rlv_s_ndea, de_rlv_r_ndea, hallmarks, f"vM_RLV_Single_24h_vs_Repeat_{rep_target}"),
        _pair_stats(de_rlv_s_ndea, de_304540_liv, hallmarks, "vN_TG_RLV_Single_vs_GSE304540_Liver"),
        _pair_stats(de_rlv_r_ndea, de_304540_liv, hallmarks, "vN_TG_RLV_Repeat_vs_GSE304540_Liver"),
        _pair_stats(de_rlv_s_ndea, de_304540_bm, hallmarks, "vN_TG_RLV_Single_vs_GSE304540_BoneMarrow"),
        _pair_stats(de_phh_ndea, de_phh_nmor, hallmarks, "vO_PHH_NDEA_vs_PHH_NMOR"),
        _pair_stats(de_phh_mnu, de_phh_nmor, hallmarks, "vO_PHH_MNU_vs_PHH_NMOR"),
        _pair_stats(de_rlv_s_ndea, de_rlv_s_nmor, hallmarks, "vO_RLV_NDEA_vs_RLV_NMOR"),
        _pair_stats(de_rlv_s_ndea, de_rlv_s_mnu, hallmarks, "vO_RLV_NDEA_vs_RLV_MNU"),
        _pair_stats(de_phh_ndea, de_phh_apap, hallmarks, "vP_Mimic_PHH_NDEA_vs_APAP"),
        _pair_stats(de_phh_ndea, de_phh_tun, hallmarks, "vP_Mimic_PHH_NDEA_vs_Tunicamycin"),
        _pair_stats(de_phh_mnu, de_phh_apap, hallmarks, "vP_Mimic_PHH_MNU_vs_APAP"),
        _pair_stats(de_phh_mnu, de_phh_tun, hallmarks, "vP_Mimic_PHH_MNU_vs_Tunicamycin"),
    ]
    conc_df = pd.DataFrame(conc_rows)
    conc_df.to_csv(C.TABLES_DIR / "REV001B_track3_hepatic_concordances.csv", index=False)

    # --- REV001BvP: Specificity Drop Under Active Comparators ---
    # Check fraction of top 200 PHH MNU / NDEA genes that are ALSO significantly perturbed in the SAME direction by APAP or Tunicamycin
    top200_mnu = de_phh_mnu.reindex(de_phh_mnu["t"].abs().sort_values(ascending=False).index).head(200)
    shared_mim = sorted(set(top200_mnu.index) & set(de_phh_apap.index) & set(de_phh_tun.index))
    mimic_overlap_apap = float(np.mean((de_phh_apap.loc[shared_mim, "FDR"] < 0.05) & (np.sign(de_phh_apap.loc[shared_mim, "logFC"]) == np.sign(top200_mnu.loc[shared_mim, "logFC"]))) * 100.0)
    mimic_overlap_tun = float(np.mean((de_phh_tun.loc[shared_mim, "FDR"] < 0.05) & (np.sign(de_phh_tun.loc[shared_mim, "logFC"]) == np.sign(top200_mnu.loc[shared_mim, "logFC"]))) * 100.0)
    mimic_either = float(np.mean(((de_phh_apap.loc[shared_mim, "FDR"] < 0.05) & (np.sign(de_phh_apap.loc[shared_mim, "logFC"]) == np.sign(top200_mnu.loc[shared_mim, "logFC"]))) | ((de_phh_tun.loc[shared_mim, "FDR"] < 0.05) & (np.sign(de_phh_tun.loc[shared_mim, "logFC"]) == np.sign(top200_mnu.loc[shared_mim, "logFC"])))) * 100.0)

    # --- REV001BvQ: Cell Viability vs Transcriptional Burden Decomposition ---
    with zipfile.ZipFile(C.DATA_DIR / "tggates/open_tggates_cell_viability.zip") as zf:
        viab_df = pd.read_csv(zf.open(zf.namelist()[0]), encoding="latin1")
    viab_df["COMPOUND_LOWER"] = viab_df["COMPOUND_NAME"].astype(str).str.lower().str.strip()
    vq_rows = []
    for cname_tg, sp, de_obj in [
        ("nitrosodiethylamine", "Human", de_phh_ndea),
        ("n-methyl-n-nitrosourea", "Human", de_phh_mnu),
        ("n-nitrosomorpholine", "Human", de_phh_nmor),
        ("acetaminophen", "Human", de_phh_apap),
        ("tunicamycin", "Human", de_phh_tun),
        ("nitrosodiethylamine", "Rat", de_prh_ndea),
    ]:
        sub_v = viab_df[(viab_df["COMPOUND_LOWER"] == cname_tg) & (viab_df["SPECIES"].astype(str).str.strip() == sp) & (viab_df["SACRIFICE_PERIOD"].astype(str).str.strip() == "24 hr") & (viab_df["DOSE_LEVEL"].astype(str).str.strip() == "High")]
        dna_pct = float(pd.to_numeric(sub_v["DNA(%)"], errors="coerce").mean()) if len(sub_v) else np.nan
        ldh_pct = float(pd.to_numeric(sub_v["LDH(%)"], errors="coerce").mean()) if len(sub_v) else np.nan
        vq_rows.append({
            "compound": cname_tg, "species": sp,
            "high_24h_DNA_pct": dna_pct, "high_24h_LDH_pct": ldh_pct,
            "n_de_fdr05": int((de_obj["FDR"] < 0.05).sum()),
            "n_de_treat": int((de_obj["FDR_treat"] < 0.05).sum()),
        })
    vq_df = pd.DataFrame(vq_rows)
    vq_df.to_csv(C.TABLES_DIR / "REV001BvQ_viability_vs_burden.csv", index=False)
    valid_vq = vq_df.dropna(subset=["high_24h_DNA_pct"])
    r_viab_de = float(stats.spearmanr(valid_vq["high_24h_DNA_pct"], valid_vq["n_de_fdr05"])[0]) if len(valid_vq) >= 3 else np.nan

    # --- REV001BvR: Factorial tPOD Uncertainty Audit ---
    tpod_series = [
        ("PHH_NDEA_24h", e_phh_ndea24, m_phh_ndea24),
        ("PHH_MNU_24h", e_phh_mnu24, m_phh_mnu24),
        ("PHH_NMOR_24h", e_phh_nmor24, m_phh_nmor24),
        ("PRH_NDEA_24h", e_prh_ndea24, m_prh_ndea24),
        ("RLV_Single_NDEA_24h", e_rlv_s_ndea24, m_rlv_s_ndea24),
        (f"RLV_Repeat_NDEA_{rep_target}", e_rlv_r_ndea, m_rlv_r_ndea),
    ]
    vr_rows = []
    bmd_tables = {}
    for sname, expr_s, meta_s in tpod_series:
        doses_s = pd.to_numeric(meta_s["DOSE"], errors="coerce").fillna(0.0).values
        bdf = C.fit_factorial_bmd1sd(expr_s.values, doses_s, expr_s.index.values)
        bmd_tables[sname] = bdf.set_index("gene")
        # Factorial breakdown: (FDR<0.05 vs P<0.05) x (|LFC|>=0 vs |LFC|>=0.5) restricted to ESTIMABLE
        est_mask = bdf["bmd_status"].isin(["ESTIMABLE", "INSUFFICIENT_DOSES"])
        fdr_only = bdf[est_mask & (bdf["FDR_trend"] < 0.05)]["BMD1SD"].dropna()
        fdr_lfc = bdf[est_mask & (bdf["FDR_trend"] < 0.05) & (bdf["lfc_high"].abs() >= 0.5)]["BMD1SD"].dropna()
        p05_lfc = bdf[est_mask & (bdf["P_trend"] < 0.05) & (bdf["lfc_high"].abs() >= 0.5)]["BMD1SD"].dropna()
        vr_rows.append({
            "series": sname,
            "n_pos_doses": int(len(np.unique(doses_s[doses_s > 0]))),
            "n_estimable": int((bdf["bmd_status"] == "ESTIMABLE").sum()),
            "n_below_range": int((bdf["bmd_status"] == "BELOW_OBSERVED_RANGE").sum()),
            "n_insufficient_doses": int((bdf["bmd_status"] == "INSUFFICIENT_DOSES").sum()),
            "n_fdr05": len(fdr_only),
            "p10_fdr05": float(np.percentile(fdr_only, 10)) if len(fdr_only) >= 5 else np.nan,
            "n_fdr05_lfc05": len(fdr_lfc),
            "p10_fdr05_lfc05": float(np.percentile(fdr_lfc, 10)) if len(fdr_lfc) >= 5 else np.nan,
            "n_p05_lfc05": len(p05_lfc),
            "p10_p05_lfc05": float(np.percentile(p05_lfc, 10)) if len(p05_lfc) >= 5 else np.nan,
        })
    vr_df = pd.DataFrame(vr_rows)
    vr_df.to_csv(C.TABLES_DIR / "REV001BvR_factorial_tpod_uncertainty.csv", index=False)

    # --- REV001BvS: Transcriptome-to-Pathology & Clinical Chemistry Concordance ---
    with zipfile.ZipFile(C.DATA_DIR / "tggates/open_tggates_pathology.zip") as zf:
        path_df = pd.read_csv(zf.open(zf.namelist()[0]), encoding="latin1")
    with zipfile.ZipFile(C.DATA_DIR / "tggates/open_tggates_biochemistry.zip") as zf:
        bio_df = pd.read_csv(zf.open(zf.namelist()[0]), encoding="latin1")
    with zipfile.ZipFile(C.DATA_DIR / "tggates/open_tggates_organ_weight.zip") as zf:
        org_df = pd.read_csv(zf.open(zf.namelist()[0]), encoding="latin1")

    ndea_path = path_df[path_df["COMPOUND_NAME"].astype(str).str.lower().str.contains("nitrosodiethylamine") & (path_df["ORGAN"].astype(str).str.strip() == "Liver")]
    ndea_bio = bio_df[bio_df["COMPOUND_NAME"].astype(str).str.lower().str.contains("nitrosodiethylamine")]
    ndea_org = org_df[org_df["COMPOUND_NAME"].astype(str).str.lower().str.contains("nitrosodiethylamine")]

    # Summarize ALT/AST/TBIL & liver-to-body-weight ratio in Single 24h vs Repeat 29d High vs Control
    vs_rows = []
    for sched, per in [("Single", "24 hr"), ("Repeat", rep_target)]:
        b_ctl = ndea_bio[(ndea_bio["SINGLE_REPEAT_TYPE"] == sched) & (ndea_bio["SACRIFICE_PERIOD"] == per) & (ndea_bio["DOSE_LEVEL"] == "Control")]
        b_hi = ndea_bio[(ndea_bio["SINGLE_REPEAT_TYPE"] == sched) & (ndea_bio["SACRIFICE_PERIOD"] == per) & (ndea_bio["DOSE_LEVEL"] == "High")]
        p_hi = ndea_path[(ndea_path["SACRIFICE_PERIOD"] == per) & (ndea_path["DOSE_LEVEL"] == "High")]
        o_ctl = ndea_org[(ndea_org["SINGLE_REPEAT_TYPE"] == sched) & (ndea_org["SACRIFICE_PERIOD"] == per) & (ndea_org["DOSE_LEVEL"] == "Control")]
        o_hi = ndea_org[(ndea_org["SINGLE_REPEAT_TYPE"] == sched) & (ndea_org["SACRIFICE_PERIOD"] == per) & (ndea_org["DOSE_LEVEL"] == "High")]
        alt_fc = float(b_hi["ALT(IU/L)"].mean() / max(b_ctl["ALT(IU/L)"].mean(), 1e-6)) if len(b_hi) and len(b_ctl) else np.nan
        ast_fc = float(b_hi["AST(IU/L)"].mean() / max(b_ctl["AST(IU/L)"].mean(), 1e-6)) if len(b_hi) and len(b_ctl) else np.nan
        tbil_fc = float(b_hi["TBIL(mg/dL)"].mean() / max(b_ctl["TBIL(mg/dL)"].mean(), 1e-6)) if len(b_hi) and len(b_ctl) else np.nan
        rel_liv_ctl = float((o_ctl["LIVER(g)"] / o_ctl["TERMINAL_BW(g)"]).mean()) if len(o_ctl) else np.nan
        rel_liv_hi = float((o_hi["LIVER(g)"] / o_hi["TERMINAL_BW(g)"]).mean()) if len(o_hi) else np.nan
        vs_rows.append({
            "schedule": sched, "period": per,
            "n_liver_pathology_findings_high": int(len(p_hi)),
            "top_findings": "; ".join(p_hi["FINDING_TYPE"].value_counts().head(3).index.tolist()),
            "ALT_fold_change": alt_fc, "AST_fold_change": ast_fc, "TBIL_fold_change": tbil_fc,
            "rel_liver_wt_ctl": rel_liv_ctl, "rel_liver_wt_high": rel_liv_hi,
            "n_de_genes_fdr05": int((de_rlv_s_ndea["FDR"] < 0.05).sum()) if sched == "Single" else int((de_rlv_r_ndea["FDR"] < 0.05).sum()),
        })
    vs_df = pd.DataFrame(vs_rows)
    vs_df.to_csv(C.TABLES_DIR / "REV001BvS_pathology_biochemistry_concordance.csv", index=False)

    # Save Orig12 Track III summary for Track V
    o12_t3 = []
    for g in C.ORIG12:
        row = {"gene": g}
        for tag, df_de in [
            ("PHH_NDEA", de_phh_ndea), ("PHH_MNU", de_phh_mnu), ("PHH_NMOR", de_phh_nmor),
            ("PRH_NDEA", de_prh_ndea), ("RLV_Single_NDEA", de_rlv_s_ndea), ("RLV_Repeat_NDEA", de_rlv_r_ndea),
            ("GSE304540_Liver", de_304540_liv), ("GSE304540_BM", de_304540_bm),
        ]:
            row[f"{tag}_lfc"] = float(df_de.loc[g, "logFC"]) if g in df_de.index else np.nan
            row[f"{tag}_fdr"] = float(df_de.loc[g, "FDR"]) if g in df_de.index else np.nan
        for stag in ["PHH_MNU_24h", "PRH_NDEA_24h", "RLV_Single_NDEA_24h", f"RLV_Repeat_NDEA_{rep_target}"]:
            bt = bmd_tables[stag]
            if g in bt.index:
                row[f"{stag}_bmd_status"] = str(bt.loc[g, "bmd_status"])
                row[f"{stag}_bmd1sd"] = float(bt.loc[g, "BMD1SD"]) if pd.notna(bt.loc[g, "BMD1SD"]) else np.nan
            else:
                row[f"{stag}_bmd_status"] = "NOT_PROFILED"
                row[f"{stag}_bmd1sd"] = np.nan
        o12_t3.append(row)
    pd.DataFrame(o12_t3).to_csv(C.TABLES_DIR / "REV001B_orig12_track3_hepatic.csv", index=False)

    # Save NOC-PUBLIC24 module mean logFC across Track III cohorts
    mod_t3 = []
    for mname, minfo in C.NOC_PUBLIC24.items():
        gs = minfo["genes"]
        row = {"module": mname}
        for tag, df_de in [
            ("PHH_NDEA", de_phh_ndea), ("PHH_MNU", de_phh_mnu), ("PHH_NMOR", de_phh_nmor),
            ("PRH_NDEA", de_prh_ndea), ("RLV_Single_NDEA", de_rlv_s_ndea), ("RLV_Repeat_NDEA", de_rlv_r_ndea),
            ("GSE304540_Liver", de_304540_liv), ("GSE304540_BM", de_304540_bm),
            ("PHH_APAP", de_phh_apap), ("PHH_Tunicamycin", de_phh_tun),
        ]:
            ov = [g for g in gs if g in df_de.index]
            row[tag] = float(df_de.loc[ov, "logFC"].mean()) if ov else np.nan
        mod_t3.append(row)
    pd.DataFrame(mod_t3).to_csv(C.TABLES_DIR / "REV001B_modules_track3_hepatic.csv", index=False)

    c_map = {r["comparison"]: r for r in conc_rows}
    out = {
        "runtime_s": round(time.time() - t0, 2),
        "vL_prh_vs_rlv_single_r": c_map["vL_PRH_NDEA_vs_RLV_Single_NDEA"]["gene_pearson_r"],
        "vL_prh_vs_rlv_single_pw_r": c_map["vL_PRH_NDEA_vs_RLV_Single_NDEA"]["pw_nes_r"],
        "vM_rlv_single_vs_repeat_r": c_map[f"vM_RLV_Single_24h_vs_Repeat_{rep_target}"]["gene_pearson_r"],
        "vM_rlv_single_vs_repeat_pw_r": c_map[f"vM_RLV_Single_24h_vs_Repeat_{rep_target}"]["pw_nes_r"],
        "vN_gse304540_liver_de_fdr05": int((de_304540_liv["FDR"] < 0.05).sum()),
        "vN_gse304540_bm_de_fdr05": int((de_304540_bm["FDR"] < 0.05).sum()),
        "vN_gse304540_tissue_int_fdr05": int((res30_int["FDR"] < 0.05).sum()),
        "vN_tg_rlv_single_vs_gse304540_liver_r": c_map["vN_TG_RLV_Single_vs_GSE304540_Liver"]["gene_pearson_r"],
        "vN_tg_rlv_repeat_vs_gse304540_liver_r": c_map["vN_TG_RLV_Repeat_vs_GSE304540_Liver"]["gene_pearson_r"],
        "vN_tg_rlv_single_vs_gse304540_bm_r": c_map["vN_TG_RLV_Single_vs_GSE304540_BoneMarrow"]["gene_pearson_r"],
        "vN_tg_rlv_single_vs_gse304540_liver_pw_r": c_map["vN_TG_RLV_Single_vs_GSE304540_Liver"]["pw_nes_r"],
        "vO_phh_ndea_vs_nmor_r": c_map["vO_PHH_NDEA_vs_PHH_NMOR"]["gene_pearson_r"],
        "vO_rlv_ndea_vs_nmor_r": c_map["vO_RLV_NDEA_vs_RLV_NMOR"]["gene_pearson_r"],
        "vP_mnu_top200_mimic_overlap_either_pct": mimic_either,
        "vP_mnu_top200_mimic_apap_pct": mimic_overlap_apap,
        "vP_mnu_top200_mimic_tun_pct": mimic_overlap_tun,
        "vQ_viability_vs_de_spearman_rho": r_viab_de,
        "vR_phh_mnu_p10_fdr05": float(vr_df.loc[vr_df["series"] == "PHH_MNU_24h", "p10_fdr05"].iloc[0]),
        "vR_phh_mnu_p10_fdr05_lfc05": float(vr_df.loc[vr_df["series"] == "PHH_MNU_24h", "p10_fdr05_lfc05"].iloc[0]),
        "vR_rlv_single_ndea_estimable": int(vr_df.loc[vr_df["series"] == "RLV_Single_NDEA_24h", "n_estimable"].iloc[0]),
        "vS_single24h_path_findings": int(vs_df.loc[vs_df["schedule"] == "Single", "n_liver_pathology_findings_high"].iloc[0]),
        "vS_repeat29d_path_findings": int(vs_df.loc[vs_df["schedule"] == "Repeat", "n_liver_pathology_findings_high"].iloc[0]),
        "vS_repeat29d_ALT_fc": float(vs_df.loc[vs_df["schedule"] == "Repeat", "ALT_fold_change"].iloc[0]),
        "vS_single24h_ALT_fc": float(vs_df.loc[vs_df["schedule"] == "Single", "ALT_fold_change"].iloc[0]),
    }
    C.write_strict_json(C.RES_DIR / "track3_summary.json", out)
    print(f"[Track III] DONE in {out['runtime_s']}s | RLV Single vs GSE304540 Liver r={out['vN_tg_rlv_single_vs_gse304540_liver_r']:.3f} (pw r={out['vN_tg_rlv_single_vs_gse304540_liver_pw_r']:.3f}) vs BM r={out['vN_tg_rlv_single_vs_gse304540_bm_r']:.3f} | Repeat vs Liver r={out['vN_tg_rlv_repeat_vs_gse304540_liver_r']:.3f} | Mimic overlap={mimic_either:.1f}%")
    return out


if __name__ == "__main__":
    run_track3()
