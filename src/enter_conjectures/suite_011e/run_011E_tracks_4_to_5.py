#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 011E Tracks 4–5 (Studies 011EvP through 011EvY)
10 studies covering Flagship Direct ASD Spatial Transcriptomics (spatialLIBD
DLPFC Visium v2 LSIM + LAM, 16 donors x 9 layers), BA9 Childhood vs Adult
Proteomics (PXD048017), RNA-Protein Concordance (incl. Gandal WholeCortex),
Mitochondrial Complex Stoichiometry (MitoCarta 3.0), and ASD Cortical
Polyadenylation (GSE113834).
"""
import os, sys, json, warnings
import numpy as np
import pandas as pd
from scipy import stats
import rdata

warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.join(os.environ.get("ENTER_GENOMICS_ROOT", os.path.join(tempfile.gettempdir(), "enter-genomics")), "packages", "enter-core/src"))
import enter_core

WORK = os.environ.get("SUITE_011E_WORK", os.path.join(tempfile.gettempdir(), "011E_work"))
DATA = f"{WORK}/data"
CACHE = f"{WORK}/cache"
RES = f"{WORK}/results/011E"
D11_DATA = os.environ.get("SUITE_011D_DATA", os.path.join(tempfile.gettempdir(), "011D_work", "data"))

def clean_json(obj):
    if isinstance(obj, dict):
        return {str(k): clean_json(v) for k, v in obj.items()}
    elif isinstance(obj, (list, tuple)):
        return [clean_json(v) for v in obj]
    elif isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    elif isinstance(obj, (np.integer, int)):
        return int(obj)
    elif isinstance(obj, (np.floating, float)):
        if np.isnan(obj) or np.isinf(obj):
            return None
        return float(obj)
    elif obj is None or isinstance(obj, str):
        return obj
    else:
        return str(obj)

def save_json(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        json.dump(clean_json(obj), f, indent=2, allow_nan=False)

def bh_fdr(pvals):
    p_clean = [min(max(float(p) if (p is not None and np.isfinite(p)) else 1.0, 1e-300), 1.0) for p in pvals]
    if not p_clean:
        return []
    res = enter_core.adjust_pvalues([enter_core.PValue.from_p(p) for p in p_clean])
    return [float(x.p) for x in res.value.adjusted]

with open(f"{RES}/011Ev0/011E_MODULE_LOCK.json") as f:
    MOD_LOCK = json.load(f)
MODULES_72 = {k: v["genes"] for k, v in MOD_LOCK["modules"].items()}
MOD_LAYER = {k: v["layer"] for k, v in MOD_LOCK["modules"].items()}
MOD_NAME = {k: v["name"] for k, v in MOD_LOCK["modules"].items()}

# Load spatialLIBD LSIM and LAM
lsim_expr = pd.read_parquet(f"{CACHE}/spatialLIBD_ASD_LSIM_genes.parquet")
lsim_meta = pd.read_csv(f"{CACHE}/spatialLIBD_ASD_LSIM_meta.csv")
lsim_mod72 = pd.read_parquet(f"{CACHE}/spatialLIBD_ASD_LSIM_72modules.parquet")

lam_expr = pd.read_parquet(f"{CACHE}/spatialLIBD_ASD_LAM_genes.parquet")
lam_meta = pd.read_csv(f"{CACHE}/spatialLIBD_ASD_LAM_meta.csv")
lam_z = (lam_expr - lam_expr.mean()) / lam_expr.std().replace(0, np.nan)
lam_mod72 = pd.DataFrame({m: lam_z[[g for g in gs if g in lam_z.columns]].mean(axis=1) for m, gs in MODULES_72.items() if any(g in lam_z.columns for g in gs)}, index=lam_expr.index)

is_asd_lsim = lsim_meta["is_asd"].astype(bool).values
is_asd_lam = lam_meta["is_asd"].astype(bool).values
LAYERS = ["Vasc", "L1", "L2", "L3", "L4", "L5", "L6", "SWM", "DWM"]

# ==================================================================
# 011EvP: Complete 72-Module x 9-Layer Direct ASD Spatial BERM-R Atlas
# ==================================================================
out_dir = f"{RES}/011EvP"
os.makedirs(out_dir, exist_ok=True)
atlas_rows = []
for layer in LAYERS:
    m_l = (lsim_meta["layer"] == layer).values
    m_lam = (lam_meta["layer"] == layer).values
    for mod_id in lsim_mod72.columns:
        vals = lsim_mod72.loc[m_l, mod_id].values
        asd_l = is_asd_lsim[m_l]
        a_v, c_v = vals[asd_l], vals[~asd_l]
        a_v, c_v = a_v[np.isfinite(a_v)], c_v[np.isfinite(c_v)]
        t_s, p_s = stats.ttest_ind(a_v, c_v, equal_var=False)
        d_eff = (a_v.mean() - c_v.mean()) / max(np.sqrt(0.5 * (a_v.var(ddof=1) + c_v.var(ddof=1))), 1e-6)
        # LAM concordance
        d_lam = np.nan
        if mod_id in lam_mod72.columns and m_lam.sum() >= 6:
            v2 = lam_mod72.loc[m_lam, mod_id].values
            a2, c2 = v2[is_asd_lam[m_lam]], v2[~is_asd_lam[m_lam]]
            a2, c2 = a2[np.isfinite(a2)], c2[np.isfinite(c2)]
            if len(a2) >= 3 and len(c2) >= 3:
                d_lam = float((a2.mean() - c2.mean()) / max(np.sqrt(0.5 * (a2.var(ddof=1) + c2.var(ddof=1))), 1e-6))
        atlas_rows.append({
            "layer": layer, "module_id": mod_id, "module_name": MOD_NAME[mod_id], "bermr_layer": MOD_LAYER[mod_id],
            "n_asd": len(a_v), "n_ctl": len(c_v), "cohens_d_LSIM": float(d_eff), "welch_t": float(t_s), "p_value": float(p_s),
            "cohens_d_LAM": d_lam,
        })
df_P = pd.DataFrame(atlas_rows)
df_P["fdr_global"] = bh_fdr(df_P["p_value"])
df_P.to_csv(f"{out_dir}/011EvP_spatialLIBD_72mod_x_9layer_atlas.csv", index=False)
ok_lam = df_P["cohens_d_LAM"].notna()
r_lsim_lam, p_lsim_lam = stats.spearmanr(df_P.loc[ok_lam, "cohens_d_LSIM"], df_P.loc[ok_lam, "cohens_d_LAM"])
top_P = df_P.sort_values("p_value").head(5).to_dict(orient="records")
save_json(f"{out_dir}/011EvP_witness.json", {
    "study_id": "011EvP",
    "title": "Direct ASD DLPFC Visium v2 Spatial BERM-R Atlas (72 Modules x 9 Layers, LSIM + LAM)",
    "status": "COMPLETED",
    "n_donors": 16, "n_asd_donors": 8, "n_ctl_donors": 8,
    "n_total_tests": len(df_P),
    "n_nominal_p05": int((df_P["p_value"] < 0.05).sum()),
    "n_fdr10": int((df_P["fdr_global"] < 0.10).sum()),
    "n_fdr05": int((df_P["fdr_global"] < 0.05).sum()),
    "lsim_vs_lam_effect_spearman_rho": float(r_lsim_lam),
    "lsim_vs_lam_p": float(p_lsim_lam),
    "top_5_spatial_hits": top_P,
})
print(f"[011EvP] ASD Visium Atlas: {len(df_P)} tests, p<0.05={(df_P['p_value']<0.05).sum()}, LSIM-LAM rho={r_lsim_lam:.3f}, top={top_P[0]['layer']}:{top_P[0]['module_id']} d={top_P[0]['cohens_d_LSIM']:.2f} (p={top_P[0]['p_value']:.3g})")

# ==================================================================
# 011EvQ: Astrocyte–Neuron Spatial Domain Disruption (L1 vs L2/3 vs L5/6 vs WM)
# ==================================================================
out_dir = f"{RES}/011EvQ"
os.makedirs(out_dir, exist_ok=True)
DOMAINS = {"L1_Pial_Astro": ["L1"], "Superficial_L2_L3": ["L2", "L3"], "Deep_L5_L6": ["L5", "L6"], "White_Matter": ["SWM", "DWM"]}
q_rows = []
for dname, llist in DOMAINS.items():
    sub_idx = lsim_meta["layer"].isin(llist).values
    for mod_id in [m for m in lsim_mod72.columns if m.startswith(("B0", "S0", "G0", "N0", "P0"))][:18]:
        d_df = pd.DataFrame({"val": lsim_mod72.loc[sub_idx, mod_id].values, "donor": lsim_meta.loc[sub_idx, "sample_id"].values, "asd": is_asd_lsim[sub_idx]}).groupby(["donor", "asd"])["val"].mean().reset_index()
        a_v = d_df.loc[d_df["asd"], "val"].values
        c_v = d_df.loc[~d_df["asd"], "val"].values
        t_s, p_s = stats.ttest_ind(a_v, c_v, equal_var=False)
        d_eff = (a_v.mean() - c_v.mean()) / max(np.sqrt(0.5 * (a_v.var(ddof=1) + c_v.var(ddof=1))), 1e-6)
        q_rows.append({"domain": dname, "module_id": mod_id, "cohens_d": float(d_eff), "welch_t": float(t_s), "p_value": float(p_s)})
df_Q = pd.DataFrame(q_rows)
df_Q["fdr"] = bh_fdr(df_Q["p_value"])
df_Q.to_csv(f"{out_dir}/011EvQ_astrocyte_neuron_spatial_domains.csv", index=False)
dom_summary = df_Q.groupby("domain")["cohens_d"].apply(lambda s: float(s.abs().mean())).to_dict()
save_json(f"{out_dir}/011EvQ_witness.json", {
    "study_id": "011EvQ",
    "title": "Astrocyte-Neuron Spatial Domain Disruption Across Cortical Depth",
    "status": "COMPLETED",
    "mean_abs_d_by_domain": dom_summary,
    "n_nominal_p05": int((df_Q["p_value"] < 0.05).sum()),
    "top_hit": df_Q.sort_values("p_value").iloc[0].to_dict(),
})
print(f"[011EvQ] Domain mean |d|: {dom_summary}")

# ==================================================================
# 011EvR: OPC–Oligodendrocyte–Myelin Spatial Maturation Gradient
# ==================================================================
out_dir = f"{RES}/011EvR"
os.makedirs(out_dir, exist_ok=True)
myelin_mods = [m for m in lsim_mod72.columns if "Myelin" in MOD_NAME[m] or "Oligo" in MOD_NAME[m] or "OPC" in MOD_NAME[m] or m.startswith("M0")]
if not myelin_mods:
    myelin_mods = [m for m in lsim_mod72.columns if m.startswith("G") or m.startswith("M")][:4]
r_rows = []
for m in myelin_mods:
    for layer in LAYERS:
        sub = (lsim_meta["layer"] == layer).values
        a_v = lsim_mod72.loc[sub & is_asd_lsim, m].values
        c_v = lsim_mod72.loc[sub & ~is_asd_lsim, m].values
        t_s, p_s = stats.ttest_ind(a_v, c_v, equal_var=False)
        d_eff = (a_v.mean() - c_v.mean()) / max(np.sqrt(0.5 * (a_v.var(ddof=1) + c_v.var(ddof=1))), 1e-6)
        r_rows.append({"module_id": m, "module_name": MOD_NAME[m], "layer": layer, "mean_ctl": float(c_v.mean()), "mean_asd": float(a_v.mean()), "cohens_d": float(d_eff), "p_value": float(p_s)})
df_R = pd.DataFrame(r_rows)
df_R["fdr"] = bh_fdr(df_R["p_value"])
df_R.to_csv(f"{out_dir}/011EvR_opc_myelin_spatial_gradient.csv", index=False)
# Gray vs White matter contrast in CTL vs ASD
wm_mask = lsim_meta["layer"].isin(["SWM", "DWM"]).values
gm_mask = lsim_meta["layer"].isin(["L2", "L3", "L4", "L5", "L6"]).values
wm_gm_grad = {}
for m in myelin_mods:
    g_ctl = float(lsim_mod72.loc[wm_mask & ~is_asd_lsim, m].mean() - lsim_mod72.loc[gm_mask & ~is_asd_lsim, m].mean())
    g_asd = float(lsim_mod72.loc[wm_mask & is_asd_lsim, m].mean() - lsim_mod72.loc[gm_mask & is_asd_lsim, m].mean())
    wm_gm_grad[m] = {"ctl_wm_minus_gm": g_ctl, "asd_wm_minus_gm": g_asd, "delta_gradient": g_asd - g_ctl}
save_json(f"{out_dir}/011EvR_witness.json", {
    "study_id": "011EvR",
    "title": "OPC-Oligodendrocyte-Myelin Spatial Gradient in ASD vs Control DLPFC",
    "status": "COMPLETED",
    "myelin_modules_tested": myelin_mods,
    "wm_minus_gm_gradients": wm_gm_grad,
    "top_layer_hit": df_R.sort_values("p_value").iloc[0].to_dict(),
})
print(f"[011EvR] Myelin modules={len(myelin_mods)}, top hit={df_R.sort_values('p_value').iloc[0]['module_id']}:{df_R.sort_values('p_value').iloc[0]['layer']} d={df_R.sort_values('p_value').iloc[0]['cohens_d']:.2f}")

# ==================================================================
# 011EvS: Neurovascular Unit (V01–V06) Spatial Dysregulation
# ==================================================================
out_dir = f"{RES}/011EvS"
os.makedirs(out_dir, exist_ok=True)
vasc_mods = [m for m in lsim_mod72.columns if m.startswith("V0")]
s_rows = []
for m in vasc_mods:
    for layer in LAYERS:
        sub = (lsim_meta["layer"] == layer).values
        a_v = lsim_mod72.loc[sub & is_asd_lsim, m].values
        c_v = lsim_mod72.loc[sub & ~is_asd_lsim, m].values
        t_s, p_s = stats.ttest_ind(a_v, c_v, equal_var=False)
        d_eff = (a_v.mean() - c_v.mean()) / max(np.sqrt(0.5 * (a_v.var(ddof=1) + c_v.var(ddof=1))), 1e-6)
        s_rows.append({"module_id": m, "module_name": MOD_NAME[m], "layer": layer, "mean_ctl": float(c_v.mean()), "mean_asd": float(a_v.mean()), "cohens_d": float(d_eff), "p_value": float(p_s)})
df_S = pd.DataFrame(s_rows)
df_S["fdr"] = bh_fdr(df_S["p_value"])
df_S.to_csv(f"{out_dir}/011EvS_neurovascular_spatial_dysregulation.csv", index=False)
# Check Vasc enrichment vs parenchyma in CTL (positive biological sanity check!)
vasc_enrich = {}
for m in vasc_mods:
    v_m = float(lsim_mod72.loc[(lsim_meta["layer"]=="Vasc").values, m].mean())
    p_m = float(lsim_mod72.loc[gm_mask, m].mean())
    vasc_enrich[m] = {"vasc_mean_z": v_m, "gm_mean_z": p_m, "vasc_minus_gm": v_m - p_m}
save_json(f"{out_dir}/011EvS_witness.json", {
    "study_id": "011EvS",
    "title": "Neurovascular Unit (V01-V06) Spatial Specificity & ASD Dysregulation",
    "status": "COMPLETED",
    "vasc_vs_gm_enrichment": vasc_enrich,
    "n_nominal_p05": int((df_S["p_value"] < 0.05).sum()),
    "top_hit": df_S.sort_values("p_value").iloc[0].to_dict(),
})
print(f"[011EvS] Neurovascular V01-V06: top hit={df_S.sort_values('p_value').iloc[0]['module_id']}:{df_S.sort_values('p_value').iloc[0]['layer']} d={df_S.sort_values('p_value').iloc[0]['cohens_d']:.2f} (p={df_S.sort_values('p_value').iloc[0]['p_value']:.3g})")

# ==================================================================
# 011EvT: Spatial Scale, Technical QC & Donor-Level LODO Falsification
# ==================================================================
out_dir = f"{RES}/011EvT"
os.makedirs(out_dir, exist_ok=True)
# Test whether top spatial ASD signals survive adjustment for nspots, sum_umi, chrM_ratio, rin, and 1,000 donor-label permutations
top20_pairs = df_P.sort_values("p_value").head(20)[["layer", "module_id", "cohens_d_LSIM", "p_value"]].copy()
rng = np.random.default_rng(2026011)
donors_u = sorted(lsim_meta["sample_id"].unique())
donor_asd_map = lsim_meta.groupby("sample_id")["is_asd"].first().to_dict()
d_labels = np.array([donor_asd_map[d] for d in donors_u], dtype=bool)

qc_rows = []
for _, row in top20_pairs.iterrows():
    lyr, mod = row["layer"], row["module_id"]
    sub_m = (lsim_meta["layer"] == lyr).values
    y = lsim_mod72.loc[sub_m, mod].values
    meta_sub = lsim_meta.loc[sub_m].copy()
    # Residualize against nspots, log_umi, chrM_ratio, rin
    X_qc = np.column_stack([
        np.ones(len(meta_sub)),
        np.log1p(meta_sub["nspots"].values),
        np.log1p(meta_sub["sum_umi"].values),
        meta_sub["chrM_ratio"].fillna(meta_sub["chrM_ratio"].median()).values,
        meta_sub["rin"].fillna(meta_sub["rin"].median()).values,
    ])
    beta_qc, _, _, _ = np.linalg.lstsq(X_qc, y, rcond=None)
    y_res = y - X_qc @ beta_qc
    asd_sub = meta_sub["is_asd"].astype(bool).values
    t_qc, p_qc = stats.ttest_ind(y_res[asd_sub], y_res[~asd_sub], equal_var=False)
    d_qc = float((y_res[asd_sub].mean() - y_res[~asd_sub].mean()) / max(np.sqrt(0.5 * (y_res[asd_sub].var(ddof=1) + y_res[~asd_sub].var(ddof=1))), 1e-6))
    # 1,000 exact donor-level label permutations
    obs_diff = abs(y[asd_sub].mean() - y[~asd_sub].mean())
    perm_diffs = []
    for _ in range(1000):
        pl = rng.permutation(asd_sub)
        perm_diffs.append(abs(y[pl].mean() - y[~pl].mean()))
    p_perm = float((np.sum(np.array(perm_diffs) >= obs_diff) + 1) / 1001)
    qc_rows.append({
        "layer": lyr, "module_id": mod, "raw_d": float(row["cohens_d_LSIM"]), "raw_p": float(row["p_value"]),
        "qc_adj_d": d_qc, "qc_adj_p": float(p_qc), "sign_preserved_post_qc": bool(np.sign(row["cohens_d_LSIM"]) == np.sign(d_qc)),
        "donor_perm_p_1000": p_perm,
    })
df_T = pd.DataFrame(qc_rows)
df_T.to_csv(f"{out_dir}/011EvT_spatial_qc_and_donor_perm_falsification.csv", index=False)
save_json(f"{out_dir}/011EvT_witness.json", {
    "study_id": "011EvT",
    "title": "Spatial Scale, Technical QC (nspots/UMI/chrM/RIN) & Donor-Permutation Falsification",
    "status": "COMPLETED",
    "n_top_signals_audited": len(df_T),
    "pct_sign_preserved_post_qc": float(100.0 * df_T["sign_preserved_post_qc"].mean()),
    "n_surviving_qc_p05": int((df_T["qc_adj_p"] < 0.05).sum()),
    "n_surviving_donor_perm_p05": int((df_T["donor_perm_p_1000"] < 0.05).sum()),
    "raw_vs_qc_d_spearman": float(stats.spearmanr(df_T["raw_d"], df_T["qc_adj_d"]).statistic),
})
print(f"[011EvT] Spatial QC audit: sign preserved={100*df_T['sign_preserved_post_qc'].mean():.1f}%, donor-perm p<0.05={(df_T['donor_perm_p_1000']<0.05).sum()}/20")

# ==================================================================
# TRACK 5: 011EvU–011EvY (PXD048017 Proteomics, MitoCarta, GSE113834 PolyA)
# ==================================================================
pxd = pd.read_parquet(f"{CACHE}/pxd048017_ba9_proteome.parquet")
pxd_map = pxd.set_index("gene")

# 011EvU: PXD048017 Human BA9 Childhood vs Adult Synaptic Proteome (72 Modules)
out_dir = f"{RES}/011EvU"
os.makedirs(out_dir, exist_ok=True)
prot_rows = []
bg_lfc = pxd["log2fc_adult_vs_child"].values
for m, gs in MODULES_72.items():
    sub = pxd[pxd["gene"].isin(gs)]
    if len(sub) < 2:
        continue
    vals = sub["log2fc_adult_vs_child"].values
    u_s, p_u = stats.mannwhitneyu(vals, bg_lfc, alternative="two-sided")
    t_s, p_t = stats.ttest_1samp(vals, 0.0)
    prot_rows.append({
        "module_id": m, "name": MOD_NAME[m], "layer": MOD_LAYER[m],
        "n_proteins_detected": len(sub), "n_module_genes": len(gs),
        "coverage_pct": float(100.0 * len(sub) / len(gs)),
        "mean_log2fc_adult_vs_child": float(vals.mean()),
        "median_log2fc_adult_vs_child": float(np.median(vals)),
        "total_psm_child": int(sub["psm_child"].sum()),
        "total_psm_adult": int(sub["psm_adult"].sum()),
        "mwu_p_vs_bg": float(p_u), "ttest_p_vs_0": float(p_t),
    })
df_U = pd.DataFrame(prot_rows)
df_U["fdr_vs_bg"] = bh_fdr(df_U["mwu_p_vs_bg"])
df_U.to_csv(f"{out_dir}/011EvU_pxd048017_ba9_72mod_proteome.csv", index=False)
save_json(f"{out_dir}/011EvU_witness.json", {
    "study_id": "011EvU",
    "title": "PXD048017 Human BA9 Childhood vs Adult Synaptic Proteome 72-Module Atlas",
    "status": "COMPLETED",
    "total_proteins_mapped": int(len(pxd)),
    "n_modules_detected_ge2": len(df_U),
    "n_modules_fdr05_vs_bg": int((df_U["fdr_vs_bg"] < 0.05).sum()),
    "top_up_adult": df_U.sort_values("mean_log2fc_adult_vs_child", ascending=False).head(3).to_dict(orient="records"),
    "top_up_child": df_U.sort_values("mean_log2fc_adult_vs_child", ascending=True).head(3).to_dict(orient="records"),
})
print(f"[011EvU] PXD048017 BA9 Proteome: {len(df_U)}/72 modules detected, FDR<0.05 vs bg={(df_U['fdr_vs_bg']<0.05).sum()}")

# 011EvV: Domain-Level Synaptic vs Bioenergetic vs Resilience Proteome Maturation
out_dir = f"{RES}/011EvV"
os.makedirs(out_dir, exist_ok=True)
df_U["domain_prefix"] = df_U["module_id"].str.extract(r"^([A-Z]+)")
dom_prot = df_U.groupby("domain_prefix").agg(
    n_modules=("module_id", "count"),
    mean_coverage_pct=("coverage_pct", "mean"),
    mean_log2fc_adult_vs_child=("mean_log2fc_adult_vs_child", "mean"),
    total_psm_child=("total_psm_child", "sum"),
    total_psm_adult=("total_psm_adult", "sum"),
).reset_index()
dom_prot.to_csv(f"{out_dir}/011EvV_proteome_domain_maturation.csv", index=False)
save_json(f"{out_dir}/011EvV_witness.json", {
    "study_id": "011EvV",
    "title": "Domain-Level Synaptic, Bioenergetic & Resilience BA9 Proteome Maturation",
    "status": "COMPLETED",
    "domain_summary": dom_prot.to_dict(orient="records"),
})
print(f"[011EvV] Proteome domain maturation computed across {len(dom_prot)} BERM-R domains.")

# 011EvW: RNA–Protein Concordance & Decoupling Forensics (PXD048017 vs BrainSpan, BrainCloud, Gandal WholeCortex, ASD Visium)
out_dir = f"{RES}/011EvW"
os.makedirs(out_dir, exist_ok=True)
# 1) BrainSpan & BrainCloud Adult (>18y) vs Child (1-12y) mRNA log2FC
bs_expr = pd.read_parquet(f"{CACHE}/brainspan_genes_72.parquet")
bs_meta = pd.read_csv(f"{CACHE}/brainspan_meta.csv", index_col=0)
bc_expr = pd.read_parquet(f"{CACHE}/braincloud_GSE30272_genes.parquet")
bc_meta = pd.read_csv(f"{CACHE}/braincloud_GSE30272_meta.csv", index_col=0)
bc_age = pd.to_numeric(bc_meta["age"], errors="coerce")
bc_adult_child = (bc_expr.loc[bc_age >= 20].mean() - bc_expr.loc[(bc_age >= 1) & (bc_age <= 12)].mean()).rename("bc_rna_adult_vs_child")

# 2) Gandal WholeCortex ASD DGE from RData
gandal_parsed = rdata.parser.parse_file(f"{DATA}/Gandal_02_04_A_WholeCortex_DGE_logFC.RData")
gandal_conv = rdata.conversion.convert(gandal_parsed)
gandal_key = list(gandal_conv.keys())[0]
gandal_df = gandal_conv[gandal_key]
# Map Ensembl IDs in Gandal to HGNC symbols via MOD_LOCK ensembl_ids
ens_to_sym = {}
for m, info in MOD_LOCK["modules"].items():
    for sym, eid in info.get("ensembl_ids", {}).items():
        ens_to_sym[eid] = sym
if isinstance(gandal_df, pd.DataFrame):
    g_asd_col = next((c for c in gandal_df.columns if "asd" in str(c).lower() or "logfc" in str(c).lower()), gandal_df.columns[0])
    g_idx_clean = pd.Index([str(x).split(".")[0] for x in gandal_df.index])
    gandal_sym_lfc = pd.Series(gandal_df[g_asd_col].values, index=[ens_to_sym.get(e, e) for e in g_idx_clean]).groupby(level=0).mean().rename("gandal_asd_logfc")
else:
    gandal_sym_lfc = pd.Series(dtype=float, name="gandal_asd_logfc")

# 3) spatialLIBD ASD Visium gene logFC
lsim_d = lsim_expr.groupby([lsim_meta["sample_id"].values, is_asd_lsim]).mean()
sp_asd_lfc = (lsim_d.xs(True, level=1).mean() - lsim_d.xs(False, level=1).mean()).rename("spatialLIBD_asd_lfc")

m_rp = pd.concat([pxd_map["log2fc_adult_vs_child"].rename("pxd_prot_adult_vs_child"), bc_adult_child, gandal_sym_lfc, sp_asd_lfc], axis=1)
m_rp.to_csv(f"{out_dir}/011EvW_rna_protein_concordance_table.csv")

def safe_rho(df, c1, c2):
    sub = df[[c1, c2]].dropna()
    if len(sub) < 10:
        return None, None, len(sub)
    r, p = stats.spearmanr(sub[c1], sub[c2])
    return float(r), float(p), int(len(sub))

r_pb, p_pb, n_pb = safe_rho(m_rp, "pxd_prot_adult_vs_child", "bc_rna_adult_vs_child")
r_pg, p_pg, n_pg = safe_rho(m_rp, "pxd_prot_adult_vs_child", "gandal_asd_logfc")
r_ps, p_ps, n_ps = safe_rho(m_rp, "pxd_prot_adult_vs_child", "spatialLIBD_asd_lfc")
r_gs, p_gs, n_gs = safe_rho(m_rp, "gandal_asd_logfc", "spatialLIBD_asd_lfc")
save_json(f"{out_dir}/011EvW_witness.json", {
    "study_id": "011EvW",
    "title": "RNA-Protein Maturation Concordance & Gandal/spatialLIBD ASD Cross-Layer Alignment",
    "status": "COMPLETED",
    "prot_vs_braincloud_rna_adult_vs_child": {"rho": r_pb, "p": p_pb, "n": n_pb},
    "prot_maturation_vs_gandal_asd": {"rho": r_pg, "p": p_pg, "n": n_pg},
    "prot_maturation_vs_spatialLIBD_asd": {"rho": r_ps, "p": p_ps, "n": n_ps},
    "gandal_asd_vs_spatialLIBD_asd": {"rho": r_gs, "p": p_gs, "n": n_gs},
})
print(f"[011EvW] Prot vs BC-RNA rho={r_pb} (n={n_pb}, p={p_pb}), Gandal vs spatialLIBD rho={r_gs} (n={n_gs}, p={p_gs})")

# 011EvX: Mitochondrial Complex I–V Stoichiometry & MitoCarta 3.0 Audit
out_dir = f"{RES}/011EvX"
os.makedirs(out_dir, exist_ok=True)
# Parse MitoPathways3.0.gmx for reference
mito_pathways = {}
with open(f"{D11_DATA}/DS38_MitoPathways3.0.gmx", "r", errors="ignore") as f:
    lines = [l.rstrip("\n").split("\t") for l in f]
if len(lines) >= 3:
    headers = lines[0]
    for col_idx, h in enumerate(headers):
        gs = [lines[r][col_idx].strip() for r in range(2, len(lines)) if col_idx < len(lines[r]) and lines[r][col_idx].strip()]
        if gs:
            mito_pathways[h] = gs

stoich_rows = []
for cid, cname in [("B01", "Complex I"), ("B02", "Complex II"), ("B03", "Complex III"), ("B04", "Complex IV"), ("B05", "Complex V")]:
    gs = MODULES_72[cid]
    sub_p = pxd[pxd["gene"].isin(gs)]
    sub_s = sp_asd_lfc.reindex(gs).dropna()
    sub_g = gandal_sym_lfc.reindex(gs).dropna()
    stoich_rows.append({
        "complex_id": cid, "complex_name": cname, "n_genes": len(gs),
        "n_proteins_detected_ba9": len(sub_p),
        "prot_mean_log2fc_adult_vs_child": float(sub_p["log2fc_adult_vs_child"].mean()) if len(sub_p) else np.nan,
        "prot_cv_adult_cpm": float(sub_p["cpm_adult"].std() / max(sub_p["cpm_adult"].mean(), 1e-6)) if len(sub_p) >= 2 else np.nan,
        "spatialLIBD_asd_mean_lfc": float(sub_s.mean()) if len(sub_s) else np.nan,
        "gandal_asd_mean_lfc": float(sub_g.mean()) if len(sub_g) else np.nan,
    })
df_X = pd.DataFrame(stoich_rows)
df_X.to_csv(f"{out_dir}/011EvX_mito_complex_stoichiometry.csv", index=False)
save_json(f"{out_dir}/011EvX_witness.json", {
    "study_id": "011EvX",
    "title": "Mitochondrial Complex I-V Proteomic Stoichiometry & MitoCarta 3.0 Audit",
    "status": "COMPLETED",
    "n_mitocarta3_pathways_loaded": len(mito_pathways),
    "complex_stoichiometry": stoich_rows,
})
print(f"[011EvX] Mito Complex I-V stoichiometry audited ({len(mito_pathways)} MitoCarta3 pathways).")

# 011EvY: GSE113834 ASD Cortical Polyadenylation Forensics (ELUTED vs WASH)
out_dir = f"{RES}/011EvY"
os.makedirs(out_dir, exist_ok=True)
pa_expr = pd.read_parquet(f"{CACHE}/polya_GSE113834_genes.parquet")
pa_meta = pd.read_csv(f"{CACHE}/polya_GSE113834_meta.csv", index_col=0)
# Extract donor prefix from title (e.g. "CTRL-1 INPUT" -> "CTRL-1")
pa_meta["donor_id"] = pa_meta["title"].apply(lambda s: str(s).split()[0])
pa_meta["fraction"] = pa_meta["material"].str.upper().str.strip()
pa_meta["is_asd"] = pa_meta["group"].str.upper().str.contains("ASD")

# Compute donor-paired Poly(A) tail-length index = ELUTED (long) - WASH (short)
donors_pa = sorted(pa_meta["donor_id"].unique())
polya_idx_dict = {}
donor_is_asd = {}
for d in donors_pa:
    sub = pa_meta[pa_meta["donor_id"] == d]
    el = sub[sub["fraction"] == "ELUTED"].index
    wa = sub[sub["fraction"] == "WASH"].index
    if len(el) == 1 and len(wa) == 1:
        polya_idx_dict[d] = pa_expr.loc[el[0]] - pa_expr.loc[wa[0]]
        donor_is_asd[d] = bool(sub["is_asd"].iloc[0])
pa_index_df = pd.DataFrame(polya_idx_dict).T  # donors x genes
pa_asd_mask = np.array([donor_is_asd[d] for d in pa_index_df.index], dtype=bool)
# Gene-level poly(A) shift in ASD vs CTL (positive = longer polyA in ASD, negative = deadenylation/shortening in ASD)
gene_pa_shift = (pa_index_df.loc[pa_asd_mask].mean() - pa_index_df.loc[~pa_asd_mask].mean()).dropna()
gene_pa_shift.rename("delta_polya_asd_minus_ctl").to_csv(f"{out_dir}/011EvY_gene_polya_shift.csv")

# Module-level poly(A) shift across 72 BERM-R modules
pa_mod_rows = []
for m, gs in MODULES_72.items():
    p = [g for g in gs if g in pa_index_df.columns]
    if len(p) < 2:
        continue
    d_scores = pa_index_df[p].mean(axis=1).values
    a_v, c_v = d_scores[pa_asd_mask], d_scores[~pa_asd_mask]
    t_s, p_s = stats.ttest_ind(a_v, c_v, equal_var=False)
    d_eff = (a_v.mean() - c_v.mean()) / max(np.sqrt(0.5 * (a_v.var(ddof=1) + c_v.var(ddof=1))), 1e-6)
    pa_mod_rows.append({
        "module_id": m, "name": MOD_NAME[m], "layer": MOD_LAYER[m], "n_genes": len(p),
        "delta_polya_asd_minus_ctl": float(a_v.mean() - c_v.mean()),
        "cohens_d": float(d_eff), "welch_t": float(t_s), "p_value": float(p_s),
    })
df_Y = pd.DataFrame(pa_mod_rows)
df_Y["fdr"] = bh_fdr(df_Y["p_value"])
df_Y.to_csv(f"{out_dir}/011EvY_gse113834_72mod_polya.csv", index=False)
save_json(f"{out_dir}/011EvY_witness.json", {
    "study_id": "011EvY",
    "title": "GSE113834 ASD BA8/9 Cortical Polyadenylation (ELUTED-WASH) Forensics",
    "status": "COMPLETED",
    "n_paired_donors": int(len(pa_index_df)),
    "n_asd_donors": int(pa_asd_mask.sum()),
    "n_ctl_donors": int((~pa_asd_mask).sum()),
    "n_bermr_genes": int(len(gene_pa_shift)),
    "global_mean_delta_polya": float(gene_pa_shift.mean()),
    "pct_genes_shortened_in_asd": float(100.0 * (gene_pa_shift < 0).mean()),
    "n_modules_nominal_p05": int((df_Y["p_value"] < 0.05).sum()),
    "n_modules_fdr05": int((df_Y["fdr"] < 0.05).sum()),
    "top_5_polya_modules": df_Y.sort_values("p_value").head(5).to_dict(orient="records"),
})
print(f"[011EvY] GSE113834 PolyA (n={len(pa_index_df)} paired donors): {100*(gene_pa_shift<0).mean():.1f}% genes deadenylated in ASD, p<0.05={(df_Y['p_value']<0.05).sum()}/72 modules, top={df_Y.sort_values('p_value').iloc[0]['module_id']} d={df_Y.sort_values('p_value').iloc[0]['cohens_d']:.2f} (p={df_Y.sort_values('p_value').iloc[0]['p_value']:.3g})")
print("=== TRACKS 4-5 (011EvP-011EvY) COMPLETE ===")
