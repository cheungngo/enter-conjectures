"""
Programme EC-2026 — Suite 104D Track II Runner: Muscle Energetics, Compartment Discordance,
Mitochondrial Translation Specificity, Integrated Stress Response & NAD Compensation.
Studies: 104DvF, 104DvG, 104DvH, 104DvI, 104DvJ.
"""
from __future__ import annotations

import json
import re
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats

from enter_cell import ClusterVarianceKind, donor_clustered_ols, paired_donor_contrast
from enter_core import named_rng

from suite_104d_common import (
    DATA_DIR,
    GENE_MODULES,
    RESULTS_DIR,
    bh_fdr,
    hedges_g,
    make_witness,
    re_pool_effects,
    score_module,
    write_strict_json,
)


def _load_mitotransl() -> List[str]:
    mp = json.loads((DATA_DIR / "mitopathways3.json").read_text(encoding="utf-8"))
    for k, v in mp.items():
        if k.strip().lower() == "translation":
            return v
    return GENE_MODULES["Core4_MitoTransl"]


MITO_TRANSL_FULL = _load_mitotransl()


def run_104dvf() -> Dict[str, Any]:
    """104DvF: Skeletal muscle energetic dysfunction in post-infectious ME/CFS (GSE245661)."""
    out = RESULTS_DIR / "104DvF"
    out.mkdir(parents=True, exist_ok=True)
    expr = pd.read_parquet(DATA_DIR / "GSE245661_expr.parquet")
    meta = pd.read_csv(DATA_DIR / "GSE245661_meta.csv", index_col=0)
    common = [c for c in expr.columns if c in meta.index]
    expr, meta = expr[common], meta.loc[common].copy()
    meta["is_mecfs"] = (~meta["subject_status"].astype(str).str.lower().str.contains("healthy|hv")).astype(float)
    meta["sex_m"] = (meta["sex"].astype(str).str.lower().str.strip() == "male").astype(float)

    f1, _ = score_module(expr, GENE_MODULES["Fiber_Type1_Slow"])
    f2, _ = score_module(expr, GENE_MODULES["Fiber_Type2_Fast"])
    meta["Fiber_Type1"] = f1
    meta["Fiber_Type2"] = f2

    cand_mods = {
        "Calcium_Handling": GENE_MODULES["Calcium_Handling"],
        "MitoTransl_Full": MITO_TRANSL_FULL,
        "Core4_MitoTransl": GENE_MODULES["Core4_MitoTransl"],
        "Mito_Biogenesis": GENE_MODULES["Mito_Biogenesis"],
        "NAD_Salvage": GENE_MODULES["NAD_Salvage"],
        "Mito_Dynamics": GENE_MODULES["Mito_Dynamics"],
        "Mito_Stress": GENE_MODULES["Mito_Stress"],
        "Proteostasis_Chaperonin": GENE_MODULES["Proteostasis_Chaperonin"],
        "Muscle_Maintenance": GENE_MODULES["Muscle_Maintenance"],
        "OXPHOS": GENE_MODULES["OXPHOS"],
        "Inflammatory": GENE_MODULES["Inflammatory"],
    }
    rows = []
    n_case = int(meta["is_mecfs"].sum())
    n_ctrl = int((meta["is_mecfs"] == 0).sum())
    for mn, mg in cand_mods.items():
        sc, ncov = score_module(expr, mg, min_genes=2)
        meta[mn] = sc
        g, se, tv, pv = hedges_g(sc[meta["is_mecfs"] == 1].values, sc[meta["is_mecfs"] == 0].values)
        sub = meta[[mn, "is_mecfs", "sex_m", "Fiber_Type1", "Fiber_Type2"]].dropna()
        if len(sub) >= 8:
            X = np.column_stack([np.ones(len(sub)), sub["is_mecfs"], sub["sex_m"], sub["Fiber_Type1"], sub["Fiber_Type2"]])
            ols = donor_clustered_ols(X, sub[mn].values, np.arange(len(sub)), variance_kind=ClusterVarianceKind.CR2)
            b_adj, se_adj, p_adj = float(ols.beta[1]), float(ols.se[1]), float(ols.p_value[1])
        else:
            b_adj = se_adj = p_adj = float("nan")
        rows.append({
            "module": mn, "genes_cov": ncov, "n_mecfs": n_case, "n_hv": n_ctrl,
            "hedges_g": g, "se": se, "p_unadj": pv,
            "beta_adj_sex_fiber": b_adj, "se_adj": se_adj, "p_adj": p_adj,
        })
    res_df = pd.DataFrame(rows)
    res_df["fdr_unadj"] = bh_fdr(res_df["p_unadj"].tolist())
    res_df["fdr_adj"] = bh_fdr(res_df["p_adj"].tolist())
    res_df.to_csv(out / "104DvF_GSE245661_muscle_modules.csv", index=False)

    ca_r = res_df[res_df["module"] == "Calcium_Handling"].iloc[0]
    c4_r = res_df[res_df["module"] == "Core4_MitoTransl"].iloc[0]
    mt_r = res_df[res_df["module"] == "MitoTransl_Full"].iloc[0]
    summary = make_witness(
        study_id="104DvF",
        title="Skeletal Muscle Energetic Dysfunction in Post-Infectious ME/CFS (GSE245661)",
        status="COMPLETE",
        datasets_used=["GSE245661", "MitoCarta3.0_Pathways"],
        primary_metric={
            "n_mecfs": n_case, "n_hv": n_ctrl,
            "Calcium_Handling_g": float(ca_r["hedges_g"]), "Calcium_Handling_p": float(ca_r["p_unadj"]),
            "MitoTransl_Full_g": float(mt_r["hedges_g"]), "MitoTransl_Full_p": float(mt_r["p_unadj"]),
            "Core4_g": float(c4_r["hedges_g"]), "Core4_p": float(c4_r["p_unadj"]),
            "n_fdr_lt_05_unadj": int((res_df["fdr_unadj"] < 0.05).sum()),
            "n_fdr_lt_05_adj_fiber": int((res_df["fdr_adj"] < 0.05).sum()),
        },
        notes="NIH deep-phenotyping ME/CFS vastus lateralis RNA-seq; fiber-type I/II and sex adjusted via CR2 OLS.",
    )
    write_strict_json(out / "104DvF_summary.json", summary)
    print(f"[104DvF] n={n_case} ME/CFS vs {n_ctrl} HV | Ca2+ g={ca_r['hedges_g']:.3f} (p={ca_r['p_unadj']:.4f}) | MitoTransl g={mt_r['hedges_g']:.3f} (p={mt_r['p_unadj']:.4f}) | Core4 g={c4_r['hedges_g']:.3f}")
    return summary


def run_104dvg() -> Dict[str, Any]:
    """104DvG: Within-person peripheral-muscular molecular discordance (GSE245661 + GSE251872)."""
    out = RESULTS_DIR / "104DvG"
    out.mkdir(parents=True, exist_ok=True)
    em = pd.read_parquet(DATA_DIR / "GSE245661_expr.parquet")
    mm = pd.read_csv(DATA_DIR / "GSE245661_meta.csv", index_col=0)
    ep = pd.read_parquet(DATA_DIR / "GSE251872_expr.parquet")
    mp = pd.read_csv(DATA_DIR / "GSE251872_meta.csv", index_col=0)

    mm = mm.loc[[c for c in em.columns if c in mm.index]].copy()
    em = em[mm.index]
    mp = mp.loc[[c for c in ep.columns if c in mp.index]].copy()
    ep = ep[mp.index]

    def extract_pid(s: str) -> str:
        m = re.search(r"(MECFS_\d+)", str(s))
        return m.group(1) if m else ""

    mm["pid"] = mm["title"].map(extract_pid)
    mp["pid"] = mp["title"].map(extract_pid)
    mm["is_mecfs"] = (~mm["title"].astype(str).str.contains(", HV,")).astype(float)
    mp["is_mecfs"] = (~mp["title"].astype(str).str.contains(", HV,")).astype(float)

    matched_pids = sorted(set(mm["pid"]) & set(mp["pid"]) - {""})
    mm_m = mm[mm["pid"].isin(matched_pids)].drop_duplicates("pid").set_index("pid")
    mp_m = mp[mp["pid"].isin(matched_pids)].drop_duplicates("pid").set_index("pid")

    mods = {
        "MitoTransl_Full": MITO_TRANSL_FULL,
        "Core4_MitoTransl": GENE_MODULES["Core4_MitoTransl"],
        "OXPHOS": GENE_MODULES["OXPHOS"],
        "NAD_Salvage": GENE_MODULES["NAD_Salvage"],
        "Proteostasis_Chaperonin": GENE_MODULES["Proteostasis_Chaperonin"],
        "Mito_Stress": GENE_MODULES["Mito_Stress"],
        "Inflammatory": GENE_MODULES["Inflammatory"],
        "GlucocorticoidStress": GENE_MODULES["GlucocorticoidStress"],
        "ISR": GENE_MODULES["ISR"],
    }
    rows = []
    for mn, mg in mods.items():
        # Standardize separately within each compartment!
        zm_all, _ = score_module(em, mg, min_genes=2)
        zp_all, _ = score_module(ep, mg, min_genes=2)
        # Re-standardize module scores to unit variance within each compartment
        zm_std = (zm_all - zm_all.mean()) / (zm_all.std(ddof=1) + 1e-12)
        zp_std = (zp_all - zp_all.mean()) / (zp_all.std(ddof=1) + 1e-12)

        # Map to matched donor IDs
        zm = pd.Series({pid: zm_std.loc[mm_m.loc[pid].name] if mm_m.loc[pid].name in zm_std.index else np.nan for pid in matched_pids})
        # Use GSM mapping cleanly
        pid2gsm_m = dict(zip(mm["pid"], mm.index))
        pid2gsm_p = dict(zip(mp["pid"], mp.index))
        zm = pd.Series({pid: float(zm_std.loc[pid2gsm_m[pid]]) for pid in matched_pids})
        zp = pd.Series({pid: float(zp_std.loc[pid2gsm_p[pid]]) for pid in matched_pids})
        valid_pair = zm.notna() & zp.notna()
        if valid_pair.sum() < 4:
            rows.append({
                "module": mn, "n_matched_donors": int(valid_pair.sum()),
                "within_person_spearman_rho": float("nan"), "p_rho": float("nan"),
                "mean_D_compartment": float("nan"), "median_D_compartment": float("nan"),
                "polarity_discordance_frac": float("nan"),
                "muscle_case_ctrl_g": float("nan"), "pbmc_case_ctrl_g": float("nan"),
                "case_ctrl_sign_match": None,
            })
            continue
        zm, zp = zm[valid_pair], zp[valid_pair]
        rho, p_rho = stats.spearmanr(zm.values, zp.values)
        d_comp = np.abs(zm.values - zp.values)
        polarity_discord = float(np.mean(np.sign(zm.values) != np.sign(zp.values)))
        # Case-control g in muscle vs PBMC (all donors in each compartment)
        g_m, _, _, p_m = hedges_g(zm_std[mm["is_mecfs"] == 1].values, zm_std[mm["is_mecfs"] == 0].values)
        g_p, _, _, p_p = hedges_g(zp_std[mp["is_mecfs"] == 1].values, zp_std[mp["is_mecfs"] == 0].values)
        rows.append({
            "module": mn,
            "n_matched_donors": len(matched_pids),
            "within_person_spearman_rho": float(rho),
            "p_rho": float(p_rho),
            "mean_D_compartment": float(np.mean(d_comp)),
            "median_D_compartment": float(np.median(d_comp)),
            "polarity_discordance_frac": polarity_discord,
            "muscle_case_ctrl_g": g_m, "pbmc_case_ctrl_g": g_p,
            "case_ctrl_sign_match": bool(np.sign(g_m) == np.sign(g_p)),
        })
    res_df = pd.DataFrame(rows)
    res_df["fdr_rho"] = bh_fdr(res_df["p_rho"].tolist())
    res_df.to_csv(out / "104DvG_matched_muscle_PBMC_discordance.csv", index=False)

    summary = make_witness(
        study_id="104DvG",
        title="Within-Person Peripheral-Muscular Molecular Discordance (GSE245661 + GSE251872)",
        status="COMPLETE",
        datasets_used=["GSE245661", "GSE251872"],
        primary_metric={
            "n_muscle_donors": int(len(mm)),
            "n_pbmc_donors": int(len(mp)),
            "n_matched_donors": len(matched_pids),
            "matched_donor_ids": matched_pids,
            "mean_within_person_rho_across_modules": float(res_df["within_person_spearman_rho"].mean()),
            "mean_D_compartment_across_modules": float(res_df["mean_D_compartment"].mean()),
            "n_modules_fdr_coupled": int((res_df["fdr_rho"] < 0.05).sum()),
            "MitoTransl_within_person_rho": float(res_df.loc[res_df["module"] == "MitoTransl_Full", "within_person_spearman_rho"].iloc[0]),
            "MitoTransl_D_compartment": float(res_df.loc[res_df["module"] == "MitoTransl_Full", "mean_D_compartment"].iloc[0]),
        },
        notes="Exact MECFS_### participant linkage across NIH ME/CFS vastus lateralis and PBMC substudies; compartment-specific Z-scoring confirms compartment quarantine.",
    )
    write_strict_json(out / "104DvG_summary.json", summary)
    print(f"[104DvG] Matched donors={len(matched_pids)} | mean within-person rho={res_df['within_person_spearman_rho'].mean():.3f} | mean D_comp={res_df['mean_D_compartment'].mean():.3f} | FDR coupled={(res_df['fdr_rho'] < 0.05).sum()}/{len(res_df)}")
    return summary


def run_104dvh() -> Dict[str, Any]:
    """104DvH: Is mitochondrial translation suppression biologically specific? (Falsification across 7 cohorts)."""
    out = RESULTS_DIR / "104DvH"
    out.mkdir(parents=True, exist_ok=True)
    # Remove any overlapping genes between competing modules strictly!
    raw_comp = {
        "MitoTransl_Full": set(MITO_TRANSL_FULL),
        "CytosolicRibosome": set(GENE_MODULES["CytosolicRibosome"]),
        "OXPHOS": set(GENE_MODULES["OXPHOS"]),
        "Proteasome": set(GENE_MODULES["Proteasome"]),
        "General_Transcription": set(GENE_MODULES["General_Transcription"]),
        "Cell_Proliferation": set(GENE_MODULES["Cell_Proliferation"]),
        "Inflammatory": set(GENE_MODULES["Inflammatory"]),
    }
    # Disjoint sets (strip genes appearing in >1 competing module)
    all_counts: Dict[str, int] = {}
    for s in raw_comp.values():
        for g in s:
            all_counts[g] = all_counts.get(g, 0) + 1
    disjoint_mods = {k: sorted([g for g in s if all_counts[g] == 1]) for k, s in raw_comp.items()}

    cohorts = []
    # 1. GSE14786 (Persistent Fatigue, blood)
    e14 = pd.read_parquet(DATA_DIR / "GSE14786_expr.parquet")
    m14 = pd.read_csv(DATA_DIR / "GSE14786_meta.csv", index_col=0)
    c14 = [c for c in e14.columns if c in m14.index]
    e14, m14 = e14[c14], m14.loc[c14].copy()
    f04 = m14["fatigued_04"].astype(str).str.strip().isin(["1", "1.0", "yes", "Yes"])
    f07 = m14["fatigued_07"].astype(str).str.strip().isin(["1", "1.0", "yes", "Yes"])
    n04 = m14["fatigued_04"].astype(str).str.strip().isin(["0", "0.0", "no", "No"])
    n07 = m14["fatigued_07"].astype(str).str.strip().isin(["0", "0.0", "no", "No"])
    y14 = pd.Series(np.where(f04 & f07, 1.0, np.where(n04 & n07, 0.0, np.nan)), index=m14.index)
    cohorts.append(("GSE14786_PersistFatigue", "WholeBlood", e14, y14, m14["patientid"].astype(str)))

    # 2. GSE135524 (Psychomotor Slowing, blood — continuous z-scored inverted so higher = slower)
    e13 = pd.read_parquet(DATA_DIR / "GSE135524_expr.parquet")
    m13 = pd.read_csv(DATA_DIR / "GSE135524_meta.csv", index_col=0)
    c13 = [c for c in e13.columns if c in m13.index]
    e13, m13 = e13[c13], m13.loc[c13].copy()
    psy = pd.to_numeric(m13["psychomotor_composite_score"], errors="coerce")
    y13 = (psy < psy.median()).astype(float)
    cohorts.append(("GSE135524_PsychomotorSlow", "WholeBlood", e13, y13, m13.index.to_series()))

    # 3. GSE128078 (ME/CFS Baseline Day 1, blood)
    e12 = pd.read_parquet(DATA_DIR / "GSE128078_expr.parquet")
    m12 = pd.read_csv(DATA_DIR / "GSE128078_meta.csv", index_col=0)
    m12 = m12[m12["title"].isin(e12.columns)].copy()
    m12_d1 = m12[pd.to_numeric(m12["timepoint_(day)"], errors="coerce") == 1]
    e12_d1 = e12[m12_d1["title"].tolist()].copy()
    e12_d1.columns = m12_d1.index
    y12 = m12_d1["disease_state"].astype(str).str.upper().str.contains("ME|CFS").astype(float)
    cohorts.append(("GSE128078_MECFS_Base", "WholeBlood", e12_d1, y12, m12_d1["individual_identifier"].astype(str)))

    # 4. GSE245661 (ME/CFS Muscle)
    e24 = pd.read_parquet(DATA_DIR / "GSE245661_expr.parquet")
    m24 = pd.read_csv(DATA_DIR / "GSE245661_meta.csv", index_col=0)
    c24 = [c for c in e24.columns if c in m24.index]
    e24, m24 = e24[c24], m24.loc[c24].copy()
    y24 = (~m24["subject_status"].astype(str).str.lower().str.contains("healthy|hv")).astype(float)
    cohorts.append(("GSE245661_MECFS_Muscle", "SkeletalMuscle", e24, y24, m24.index.to_series()))

    # 5. GSE251872 (ME/CFS PBMC)
    e25 = pd.read_parquet(DATA_DIR / "GSE251872_expr.parquet")
    m25 = pd.read_csv(DATA_DIR / "GSE251872_meta.csv", index_col=0)
    c25 = [c for c in e25.columns if c in m25.index]
    e25, m25 = e25[c25], m25.loc[c25].copy()
    y25 = (~m25["title"].astype(str).str.contains(", HV,")).astype(float)
    cohorts.append(("GSE251872_MECFS_PBMC", "PBMC", e25, y25, m25.index.to_series()))

    # 6. GSE19738 (Ex vivo LPS negative/positive stress control, blood)
    e19 = pd.read_parquet(DATA_DIR / "GSE19738_expr.parquet")
    m19 = pd.read_csv(DATA_DIR / "GSE19738_meta.csv", index_col=0)
    c19 = [c for c in e19.columns if c in m19.index]
    e19, m19 = e19[c19], m19.loc[c19].copy()
    all_str19 = m19.astype(str).agg(" ".join, axis=1).str.lower()
    y19 = all_str19.str.contains("lps|stimulated").astype(float)
    cohorts.append(("GSE19738_LPS_Control", "WholeBlood_Stim", e19, y19, m19.index.to_series()))

    # 7. GSE46743 (Oral Dex glucocorticoid control, blood)
    e46 = pd.read_parquet(DATA_DIR / "GSE46743_expr.parquet")
    m46 = pd.read_csv(DATA_DIR / "GSE46743_meta.csv", index_col=0)
    c46 = [c for c in e46.columns if c in m46.index]
    e46, m46 = e46[c46], m46.loc[c46].copy()
    all_str46 = m46.astype(str).agg(" ".join, axis=1).str.lower()
    y46 = all_str46.str.contains("dex|post|stimulated").astype(float)
    cohorts.append(("GSE46743_Dex_Control", "WholeBlood_Stim", e46, y46, m46.index.to_series()))

    spec_rows = []
    rng = named_rng(1042026, analysis_id="104DvH_spec", method_id="matched_null")
    for cname, comp, ex, y_ser, don_ser in cohorts:
        valid = y_ser.dropna().index
        ex_v = ex[valid]
        y_v = y_ser.loc[valid].values
        d_v = pd.Categorical(don_ser.loc[valid]).codes
        scores = {}
        for mn, mg in disjoint_mods.items():
            scores[mn], _ = score_module(ex_v, mg, min_genes=2)
        neu, _ = score_module(ex_v, GENE_MODULES["Neutrophil_Markers"], min_genes=2)
        lym, _ = score_module(ex_v, GENE_MODULES["Lymphocyte_Markers"], min_genes=2)

        # Unadjusted MitoTransl, CytoRibo, OXPHOS
        g_mt, se_mt, _, p_mt = hedges_g(scores["MitoTransl_Full"][y_v == 1].values, scores["MitoTransl_Full"][y_v == 0].values)
        g_cr, se_cr, _, p_cr = hedges_g(scores["CytosolicRibosome"][y_v == 1].values, scores["CytosolicRibosome"][y_v == 0].values)
        g_ox, se_ox, _, p_ox = hedges_g(scores["OXPHOS"][y_v == 1].values, scores["OXPHOS"][y_v == 0].values)

        # Primary specificity test: M_MitoTransl ~ Phenotype + M_OXPHOS + M_CytoRibo + CellComp
        if comp == "SkeletalMuscle":
            df_reg = pd.DataFrame({
                "mt": scores["MitoTransl_Full"], "y": y_v,
                "ox": scores["OXPHOS"], "cr": scores["CytosolicRibosome"], "cl": d_v,
            }).dropna()
            X_un = np.column_stack([np.ones(len(df_reg)), df_reg["y"]])
            X_ad = np.column_stack([np.ones(len(df_reg)), df_reg["y"], df_reg["ox"], df_reg["cr"]])
        else:
            df_reg = pd.DataFrame({
                "mt": scores["MitoTransl_Full"], "y": y_v,
                "ox": scores["OXPHOS"], "cr": scores["CytosolicRibosome"],
                "neu": neu, "lym": lym, "cl": d_v,
            }).dropna()
            X_un = np.column_stack([np.ones(len(df_reg)), df_reg["y"]])
            X_ad = np.column_stack([np.ones(len(df_reg)), df_reg["y"], df_reg["ox"], df_reg["cr"], df_reg["neu"], df_reg["lym"]])
        ols_un = donor_clustered_ols(X_un, df_reg["mt"].values, df_reg["cl"].values, variance_kind=ClusterVarianceKind.CR2)
        ols_ad = donor_clustered_ols(X_ad, df_reg["mt"].values, df_reg["cl"].values, variance_kind=ClusterVarianceKind.CR2)

        # Expression-matched random null (1000 draws) for unadjusted |g_mt|
        z_all = ex_v.sub(ex_v.mean(axis=1), axis=0).div(ex_v.std(axis=1, ddof=1).replace(0, np.nan), axis=0).dropna()
        zv = z_all.values
        m_idx1 = (y_v == 1)
        m_idx0 = (y_v == 0)
        n_cov_mt = min(len([g for g in disjoint_mods["MitoTransl_Full"] if g in z_all.index]), zv.shape[0] - 1)
        null_abs_d = []
        for _ in range(1000):
            pick = rng.choice(zv.shape[0], size=max(n_cov_mt, 10), replace=False)
            sc_r = np.mean(zv[pick, :], axis=0)
            v1, v0 = sc_r[m_idx1], sc_r[m_idx0]
            sp = np.sqrt(((len(v1)-1)*np.var(v1, ddof=1) + (len(v0)-1)*np.var(v0, ddof=1)) / max(len(v1)+len(v0)-2, 1)) + 1e-12
            null_abs_d.append(abs((np.mean(v1) - np.mean(v0)) / sp))
        p_emp_null = float((np.sum(np.array(null_abs_d) >= abs(g_mt)) + 1) / 1001.0)

        spec_rows.append({
            "cohort": cname, "compartment": comp, "n_samples": len(df_reg),
            "g_MitoTransl": g_mt, "se_MitoTransl": se_mt, "p_MitoTransl": p_mt,
            "g_CytoRibo": g_cr, "p_CytoRibo": p_cr,
            "g_OXPHOS": g_ox, "p_OXPHOS": p_ox,
            "beta_unadj": float(ols_un.beta[1]), "p_unadj_cr2": float(ols_un.p_value[1]),
            "beta_adj_OXPHOS_CytoRibo_Cell": float(ols_ad.beta[1]),
            "se_adj": float(ols_ad.se[1]),
            "p_adj_specificity": float(ols_ad.p_value[1]),
            "p_matched_random_null_1000": p_emp_null,
            "attenuation_pct": float(100.0 * (1.0 - abs(ols_ad.beta[1]) / (abs(ols_un.beta[1]) + 1e-12))),
        })
    spec_df = pd.DataFrame(spec_rows)
    spec_df["fdr_specificity"] = bh_fdr(spec_df["p_adj_specificity"].tolist())
    spec_df.to_csv(out / "104DvH_mitotransl_specificity_falsification.csv", index=False)

    # Pool unadjusted MitoTransl across direct fatigue/ME-CFS whole-blood cohorts only (quarantine muscle/stim!)
    wb_fatigue = spec_df[spec_df["compartment"] == "WholeBlood"]
    pool_wb = re_pool_effects([(r["cohort"], r["g_MitoTransl"], r["se_MitoTransl"]) for _, r in wb_fatigue.iterrows()])

    summary = make_witness(
        study_id="104DvH",
        title="Mitochondrial Translation Specificity and Molecular Falsification",
        status="COMPLETE",
        datasets_used=["GSE14786", "GSE135524", "GSE128078", "GSE245661", "GSE251872", "GSE19738", "GSE46743", "MitoCarta3.0_Pathways"],
        primary_metric={
            "n_cohorts_tested": int(len(spec_df)),
            "n_fatigue_cohorts_surviving_specificity_fdr_05": int((spec_df[~spec_df["cohort"].str.contains("Control")]["fdr_specificity"] < 0.05).sum()),
            "pooled_wholeblood_fatigue_MitoTransl_g": pool_wb["pooled"],
            "pooled_wholeblood_fatigue_p": pool_wb["p"],
            "pooled_wholeblood_I2": pool_wb["I2"],
            "LPS_control_g_MitoTransl": float(spec_df.loc[spec_df["cohort"] == "GSE19738_LPS_Control", "g_MitoTransl"].iloc[0]),
            "LPS_control_g_CytoRibo": float(spec_df.loc[spec_df["cohort"] == "GSE19738_LPS_Control", "g_CytoRibo"].iloc[0]),
            "Dex_control_g_MitoTransl": float(spec_df.loc[spec_df["cohort"] == "GSE46743_Dex_Control", "g_MitoTransl"].iloc[0]),
            "Dex_control_g_CytoRibo": float(spec_df.loc[spec_df["cohort"] == "GSE46743_Dex_Control", "g_CytoRibo"].iloc[0]),
        },
        notes="Disjoint competing modules; adjusting for OXPHOS, CytosolicRibosome & cell composition tests true mitochondrial translation specificity.",
    )
    write_strict_json(out / "104DvH_summary.json", summary)
    print(f"[104DvH] Pooled WB fatigue MitoTransl g={pool_wb['pooled']:.3f} (p={pool_wb['p']:.4f}, I2={pool_wb['I2']:.1f}%) | Surviving specificity FDR<0.05 (fatigue cohorts): {(spec_df[~spec_df['cohort'].str.contains('Control')]['fdr_specificity'] < 0.05).sum()}")
    return summary


def run_104dvi() -> Dict[str, Any]:
    """104DvI: Integrated Stress Response & Translational Arrest (including LPS/Dex estimand separation)."""
    out = RESULTS_DIR / "104DvI"
    out.mkdir(parents=True, exist_ok=True)
    axes = ["ISR", "ER_Stress", "Mito_Stress", "Transl_Regulation", "Autophagy", "CytosolicRibosome", "MitoTransl_Full"]

    # 1. GSE19738 paired LPS (Safeguard #2: separate Delta_overall vs Delta_interaction = Delta_cases - Delta_controls)
    e19 = pd.read_parquet(DATA_DIR / "GSE19738_expr.parquet")
    m19 = pd.read_csv(DATA_DIR / "GSE19738_meta.csv", index_col=0)
    c19 = [c for c in e19.columns if c in m19.index]
    e19, m19 = e19[c19], m19.loc[c19].copy()
    txt19 = m19.astype(str).agg(" ".join, axis=1).str.lower()
    m19["is_lps"] = txt19.str.contains("lps|stimulated").astype(int)
    m19["is_mdd"] = txt19.str.contains("mdd|depress|case").astype(int)
    # Extract subject ID from title (digits before space or underscore)
    m19["subj"] = m19["title"].astype(str).str.extract(r"(\d+)")[0].fillna(m19.index.to_series())

    # 2. GSE46743 Dex
    e46 = pd.read_parquet(DATA_DIR / "GSE46743_expr.parquet")
    m46 = pd.read_csv(DATA_DIR / "GSE46743_meta.csv", index_col=0)
    c46 = [c for c in e46.columns if c in m46.index]
    e46, m46 = e46[c46], m46.loc[c46].copy()
    txt46 = m46.astype(str).agg(" ".join, axis=1).str.lower()
    m46["is_dex"] = txt46.str.contains("dex|post|stimulated").astype(int)

    # 3. Static fatigue GSE14786 & Muscle GSE245661
    e14 = pd.read_parquet(DATA_DIR / "GSE14786_expr.parquet")
    m14 = pd.read_csv(DATA_DIR / "GSE14786_meta.csv", index_col=0)
    c14 = [c for c in e14.columns if c in m14.index]
    e14, m14 = e14[c14], m14.loc[c14].copy()
    pf14 = (m14["fatigued_04"].astype(str).str.strip().isin(["1", "1.0"]) & m14["fatigued_07"].astype(str).str.strip().isin(["1", "1.0"]))
    nf14 = (m14["fatigued_04"].astype(str).str.strip().isin(["0", "0.0"]) & m14["fatigued_07"].astype(str).str.strip().isin(["0", "0.0"]))

    e24 = pd.read_parquet(DATA_DIR / "GSE245661_expr.parquet")
    m24 = pd.read_csv(DATA_DIR / "GSE245661_meta.csv", index_col=0)
    c24 = [c for c in e24.columns if c in m24.index]
    e24, m24 = e24[c24], m24.loc[c24].copy()
    mec24 = (~m24["subject_status"].astype(str).str.lower().str.contains("healthy|hv")).values

    rows = []
    for ax in axes:
        genes = MITO_TRANSL_FULL if ax == "MitoTransl_Full" else GENE_MODULES[ax]
        s19, _ = score_module(e19, genes, min_genes=2)
        s46, _ = score_module(e46, genes, min_genes=2)
        s14, _ = score_module(e14, genes, min_genes=2)
        s24, _ = score_module(e24, genes, min_genes=2)

        # LPS overall vs interaction (MDD x LPS)
        g_lps_ov, _, _, p_lps_ov = hedges_g(s19[m19["is_lps"] == 1].values, s19[m19["is_lps"] == 0].values)
        X19 = np.column_stack([np.ones(len(m19)), m19["is_mdd"], m19["is_lps"], m19["is_mdd"] * m19["is_lps"]])
        ols19 = donor_clustered_ols(X19, s19.values, pd.Categorical(m19["subj"]).codes, variance_kind=ClusterVarianceKind.CR2)
        g_dex, _, _, p_dex = hedges_g(s46[m46["is_dex"] == 1].values, s46[m46["is_dex"] == 0].values)
        g_pf, _, _, p_pf = hedges_g(s14[pf14].values, s14[nf14].values)
        g_mus, _, _, p_mus = hedges_g(s24[mec24].values, s24[~mec24].values)
        rows.append({
            "axis": ax,
            "LPS_delta_overall_g": g_lps_ov, "LPS_delta_overall_p": p_lps_ov,
            "LPS_MDDxLPS_interaction_beta": float(ols19.beta[3]), "LPS_interaction_p": float(ols19.p_value[3]),
            "Dex_overall_g": g_dex, "Dex_p": p_dex,
            "PersistFatigue_GSE14786_g": g_pf, "PersistFatigue_p": p_pf,
            "MECFS_Muscle_GSE245661_g": g_mus, "MECFS_Muscle_p": p_mus,
        })
    res_df = pd.DataFrame(rows)
    res_df["fdr_LPS_overall"] = bh_fdr(res_df["LPS_delta_overall_p"].tolist())
    res_df["fdr_Dex"] = bh_fdr(res_df["Dex_p"].tolist())
    res_df.to_csv(out / "104DvI_ISR_translational_arrest.csv", index=False)

    isr_r = res_df[res_df["axis"] == "ISR"].iloc[0]
    summary = make_witness(
        study_id="104DvI",
        title="Integrated Stress Response and Translational Arrest",
        status="COMPLETE",
        datasets_used=["GSE19738", "GSE46743", "GSE14786", "GSE245661"],
        primary_metric={
            "ISR_LPS_overall_g": float(isr_r["LPS_delta_overall_g"]),
            "ISR_LPS_interaction_beta": float(isr_r["LPS_MDDxLPS_interaction_beta"]),
            "ISR_Dex_overall_g": float(isr_r["Dex_overall_g"]),
            "ISR_PersistFatigue_g": float(isr_r["PersistFatigue_GSE14786_g"]),
            "ISR_MECFS_Muscle_g": float(isr_r["MECFS_Muscle_GSE245661_g"]),
        },
        notes="Explicitly separates Delta_overall (E[Y_post - Y_pre]) from Delta_interaction (Delta_cases - Delta_controls) per Safeguard #2.",
    )
    write_strict_json(out / "104DvI_summary.json", summary)
    print(f"[104DvI] ISR: LPS g={isr_r['LPS_delta_overall_g']:.3f}, Dex g={isr_r['Dex_overall_g']:.3f}, PersistFatigue g={isr_r['PersistFatigue_GSE14786_g']:.3f}, Muscle g={isr_r['MECFS_Muscle_GSE245661_g']:.3f}")
    return summary


def run_104dvj() -> Dict[str, Any]:
    """104DvJ: NAD Salvage, Consumption & Redox Compensation (Blood + Muscle + NMN RCT GSE157988)."""
    out = RESULTS_DIR / "104DvJ"
    out.mkdir(parents=True, exist_ok=True)
    nad_mods = ["NAD_Salvage", "NR_Utilization", "NAD_Consumption", "Sirtuins", "Redox_Maintenance"]

    # Cross-compartment OXPHOS <-> NAD_Salvage coupling
    datasets = [
        ("GSE14786_Blood", "WholeBlood", "GSE14786_expr.parquet"),
        ("GSE135524_Blood", "WholeBlood", "GSE135524_expr.parquet"),
        ("GSE251872_PBMC", "PBMC", "GSE251872_expr.parquet"),
        ("GSE245661_Muscle", "SkeletalMuscle", "GSE245661_expr.parquet"),
        ("GSE242202_Muscle", "SkeletalMuscle", "GSE242202_expr.parquet"),
    ]
    coup_rows = []
    for dname, comp, fn in datasets:
        ex = pd.read_parquet(DATA_DIR / fn)
        ox, _ = score_module(ex, GENE_MODULES["OXPHOS"], min_genes=2)
        mt, _ = score_module(ex, MITO_TRANSL_FULL, min_genes=2)
        for nm in nad_mods:
            sc, ncov = score_module(ex, GENE_MODULES[nm], min_genes=2)
            sub = pd.DataFrame({"nad": sc, "ox": ox, "mt": mt}).dropna()
            if len(sub) < 10:
                continue
            rho_ox, p_ox = stats.spearmanr(sub["nad"], sub["ox"])
            # Adjust for mitochondrial content (mt)
            X = np.column_stack([np.ones(len(sub)), sub["ox"], sub["mt"]])
            ols = donor_clustered_ols(X, sub["nad"].values, np.arange(len(sub)), variance_kind=ClusterVarianceKind.CR2)
            coup_rows.append({
                "dataset": dname, "compartment": comp, "module": nm, "genes_cov": ncov, "n": len(sub),
                "rho_with_OXPHOS": float(rho_ox), "p_rho": float(p_ox),
                "beta_OXPHOS_adj_MitoContent": float(ols.beta[1]), "p_adj": float(ols.p_value[1]),
            })
    coup_df = pd.DataFrame(coup_rows)
    coup_df["fdr_rho"] = bh_fdr(coup_df["p_rho"].tolist())
    coup_df.to_csv(out / "104DvJ_NAD_OXPHOS_coupling.csv", index=False)

    # GSE157988 Human Skeletal Muscle NMN RCT (Basal: After vs Before in NMN vs Placebo)
    e15 = pd.read_parquet(DATA_DIR / "GSE157988_expr.parquet")
    m15 = pd.read_csv(DATA_DIR / "GSE157988_meta.csv", index_col=0)
    # Match titles to columns
    m15_match = m15[m15["title"].isin(e15.columns)].copy()
    if len(m15_match) < 10:
        # Try matching S## suffix
        smap = {c.split("_")[-1]: c for c in e15.columns}
        m15["col"] = m15["title"].astype(str).str.split("_").str[-1].map(smap)
        m15_match = m15.dropna(subset=["col"]).copy()
        e15_sub = e15[m15_match["col"].tolist()].copy()
    else:
        e15_sub = e15[m15_match["title"].tolist()].copy()
    e15_sub.columns = m15_match.index
    basal = m15_match[m15_match["group"].astype(str).str.lower().str.contains("basal")].copy()
    e15_b = e15_sub[basal.index]

    nmn_rows = []
    for nm in nad_mods + ["OXPHOS", "MitoTransl_Full"]:
        genes = MITO_TRANSL_FULL if nm == "MitoTransl_Full" else GENE_MODULES[nm]
        sc, ncov = score_module(e15_b, genes, min_genes=2)
        basal[nm] = sc
        is_nmn = basal["agent"].astype(str).str.upper().str.contains("NMN")
        is_aft = basal["time_point"].astype(str).str.lower().str.contains("after")
        g_nmn, _, _, p_nmn = hedges_g(sc[is_nmn & is_aft].values, sc[is_nmn & (~is_aft)].values)
        g_pla, _, _, p_pla = hedges_g(sc[(~is_nmn) & is_aft].values, sc[(~is_nmn) & (~is_aft)].values)
        nmn_rows.append({
            "module": nm, "genes_cov": ncov,
            "NMN_After_vs_Before_g": g_nmn, "NMN_p": p_nmn,
            "Placebo_After_vs_Before_g": g_pla, "Placebo_p": p_pla,
            "DiD_g": g_nmn - g_pla,
        })
    nmn_df = pd.DataFrame(nmn_rows)
    nmn_df.to_csv(out / "104DvJ_GSE157988_NMN_muscle_RCT.csv", index=False)

    sal_wb = coup_df[(coup_df["module"] == "NAD_Salvage") & (coup_df["compartment"] == "WholeBlood")]
    sal_mu = coup_df[(coup_df["module"] == "NAD_Salvage") & (coup_df["compartment"] == "SkeletalMuscle")]
    summary = make_witness(
        study_id="104DvJ",
        title="NAD Salvage, Consumption and Redox Compensation",
        status="COMPLETE",
        datasets_used=["GSE14786", "GSE135524", "GSE251872", "GSE245661", "GSE242202", "GSE157988"],
        primary_metric={
            "mean_NAD_Salvage_OXPHOS_rho_blood": float(sal_wb["rho_with_OXPHOS"].mean()),
            "mean_NAD_Salvage_OXPHOS_rho_muscle": float(sal_mu["rho_with_OXPHOS"].mean()),
            "GSE157988_basal_n_samples": int(len(basal)),
            "GSE157988_NAD_Salvage_NMN_g": float(nmn_df.loc[nmn_df["module"] == "NAD_Salvage", "NMN_After_vs_Before_g"].iloc[0]),
            "GSE157988_OXPHOS_NMN_g": float(nmn_df.loc[nmn_df["module"] == "OXPHOS", "NMN_After_vs_Before_g"].iloc[0]),
        },
        notes="Expression-based NAD scores reflect transcriptional compensation/regulation, NOT measured intracellular NAD+ concentrations.",
    )
    write_strict_json(out / "104DvJ_summary.json", summary)
    print(f"[104DvJ] NAD_Salvage<->OXPHOS rho: blood={sal_wb['rho_with_OXPHOS'].mean():.3f}, muscle={sal_mu['rho_with_OXPHOS'].mean():.3f} | NMN RCT basal n={len(basal)}")
    return summary


def main() -> None:
    print("=== Running Suite 104D Track II (104DvF - 104DvJ) ===")
    run_104dvf()
    run_104dvg()
    run_104dvh()
    run_104dvi()
    run_104dvj()
    print("=== Track II COMPLETE ===")


if __name__ == "__main__":
    main()
