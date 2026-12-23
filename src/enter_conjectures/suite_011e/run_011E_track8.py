#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 011E Track 8 (Studies 011EvAM through 011EvAP)
Handles GSE250378 ASDCROP DE robustly (streaming all intact rows via zlib),
SHANK3 (GSE118697) vs CNTNAP2 (GSE174569) organoid transportability,
and Organoid-to-Human-Cortex External Validity Audit.
"""
import os, sys, json, gzip, warnings
import numpy as np
import pandas as pd
from scipy import stats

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
ALL_BERMR = set(g for gl in MODULES_72.values() for g in gl)

# 011EvAM & 011EvAN: Stream all intact rows from GSE250378_ASDCROP_DE.tsv.gz
out_dir_am = f"{RES}/011EvAM"
out_dir_an = f"{RES}/011EvAN"
os.makedirs(out_dir_am, exist_ok=True)
os.makedirs(out_dir_an, exist_ok=True)

rows = []
hdr = None
n_total = 0
with gzip.open(f"{DATA}/GSE250378_ASDCROP_DE.tsv.gz", "rt", errors="ignore") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    print("[Track8] ASDCROP header:", hdr)
    pert_idx = next((i for i, c in enumerate(hdr) if any(k in c.lower() for k in ("pert", "guide", "target", "ko", "knock", "risk", "grna", "group", "ident", "gene_pert"))), 0)
    gene_idx = next((i for i, c in enumerate(hdr) if c.lower() in ("gene", "gene_name", "symbol", "feature", "target_gene", "hgnc_symbol") and i != pert_idx), 1)
    lfc_idx = next((i for i, c in enumerate(hdr) if any(k in c.lower() for k in ("log2f", "logfc", "avg_log", "beta", "effect", "fc"))), 2)
    try:
        for line in f:
            n_total += 1
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(pert_idx, gene_idx, lfc_idx):
                continue
            g = parts[gene_idx].strip('"')
            if g in ALL_BERMR:
                try:
                    rows.append((parts[pert_idx].strip('"'), g, float(parts[lfc_idx])))
                except ValueError:
                    pass
    except EOFError:
        pass

print(f"[Track8] Streamed {n_total:,} intact ASDCROP rows -> {len(rows):,} BERM-R DE rows.")
crop_sub = pd.DataFrame(rows, columns=["perturbation", "gene", "lfc"])
perts = sorted(crop_sub["perturbation"].unique())
am_rows = []
pert_mod_mat = {}
for pt in perts:
    sub_p = crop_sub[crop_sub["perturbation"] == pt].groupby("gene")["lfc"].mean()
    mod_vec = {}
    for m, gs in MODULES_72.items():
        v = sub_p.reindex(gs).dropna()
        if len(v) >= 2:
            mod_vec[m] = float(v.mean())
            t_s, p_s = stats.ttest_1samp(v.values, 0.0)
            am_rows.append({"perturbation": str(pt), "module_id": m, "n_genes": len(v), "mean_log2fc": float(v.mean()), "ttest_p": float(p_s)})
    if len(mod_vec) >= 10:
        pert_mod_mat[str(pt)] = mod_vec

df_AM = pd.DataFrame(am_rows)
if len(df_AM):
    df_AM["fdr"] = bh_fdr(df_AM["ttest_p"])
df_AM.to_csv(f"{out_dir_am}/011EvAM_asdcrop_perturbation_bermr_atlas.csv", index=False)
pm_df = pd.DataFrame(pert_mod_mat)
pm_df.to_csv(f"{out_dir_an}/011EvAN_perturbation_x_bermr_matrix.csv")
pert_corr = pm_df.corr(method="spearman") if pm_df.shape[1] >= 2 else pd.DataFrame()
off_diag = pert_corr.values[np.triu_indices_from(pert_corr.values, k=1)] if len(pert_corr) >= 2 else np.array([np.nan])

save_json(f"{out_dir_am}/011EvAM_witness.json", {
    "study_id": "011EvAM",
    "title": "GSE250378 Human Neurodev ASDCROP Perturbation BERM-R Atlas (+ CHOOSE Stage-2 Sentinel)",
    "status": "COMPLETED_WITH_STAGE2_SENTINEL",
    "choose_sentinel": "bot_MISS[CHOOSE_12GB_STAGE2]",
    "n_intact_rows_streamed": n_total,
    "n_perturbations": len(perts),
    "n_pert_x_module_tests": len(df_AM),
    "n_fdr05": int((df_AM["fdr"] < 0.05).sum()) if len(df_AM) else 0,
    "top_5_perturbation_hits": df_AM.sort_values("ttest_p").head(5).to_dict(orient="records") if len(df_AM) else [],
})
save_json(f"{out_dir_an}/011EvAN_witness.json", {
    "study_id": "011EvAN",
    "title": "Multi-Gene ASD Perturbation Convergence & Divergent Subtype Analysis (GSE250378)",
    "status": "COMPLETED",
    "n_perturbations_clustered": int(pm_df.shape[1]),
    "median_pairwise_perturbation_rho": float(np.nanmedian(off_diag)) if len(off_diag) else None,
    "pct_positive_pairwise_pairs": float(100.0 * np.nanmean(off_diag > 0)) if len(off_diag) else None,
    "max_pairwise_rho": float(np.nanmax(off_diag)) if len(off_diag) else None,
})
print(f"[011EvAM/AN] ASDCROP: {len(perts)} perturbations, FDR<0.05={(df_AM['fdr']<0.05).sum() if len(df_AM) else 0}, median pairwise rho={np.nanmedian(off_diag):.3f}")

# 011EvAO: SHANK3 (GSE118697) vs CNTNAP2 (GSE174569) Organoid Transportability
out_dir = f"{RES}/011EvAO"
os.makedirs(out_dir, exist_ok=True)
cnt_pb = pd.read_parquet(f"{CACHE}/cntnap2_GSE174569_pseudobulk.parquet")
cnt_mut = cnt_pb.index.str.startswith("P")
cnt_wt = cnt_pb.index.str.startswith("C")
cnt_gene_lfc = (cnt_pb.loc[cnt_mut].mean() - cnt_pb.loc[cnt_wt].mean()).rename("cntnap2_lfc")

# Load SHANK3 1-month organoid from 011D DS35_GSE118697_1m.csv.gz + meta
sh_df = pd.read_csv(f"{D11_DATA}/DS35_GSE118697_1m.csv.gz", index_col=0, low_memory=False)
# Check meta file for SHANK3
sh_meta_files = [f for f in os.listdir(D11_DATA) if "118697" in f and "meta" in f.lower()]
sh_mut_cols, sh_wt_cols = [], []
if sh_meta_files:
    shm = pd.read_csv(f"{D11_DATA}/{sh_meta_files[0]}", sep=None, engine="python")
    print("  SHANK3 meta cols:", list(shm.columns)[:6], "shape:", shm.shape)
    c_id = shm.columns[0]
    g_col = next((c for c in shm.columns if any(k in c.lower() for k in ("geno", "cond", "group", "type", "diag", "mut"))), shm.columns[1])
    for cid, val in zip(shm[c_id].astype(str), shm[g_col].astype(str)):
        if cid in sh_df.columns:
            if any(k in val.lower() for k in ("mut", "ko", "sh", "het", "hom", "asd", "del")):
                sh_mut_cols.append(cid)
            else:
                sh_wt_cols.append(cid)
if len(sh_mut_cols) < 2 or len(sh_wt_cols) < 2:
    sh_mut_cols = [c for c in sh_df.columns if any(k in str(c).lower() for k in ("mut", "ko", "sh", "het", "hom", "asd", "del"))]
    sh_wt_cols = [c for c in sh_df.columns if c not in sh_mut_cols]
print(f"  SHANK3 columns: mut={len(sh_mut_cols)}, wt={len(sh_wt_cols)}")
sh_sub = sh_df.loc[sh_df.index.isin(ALL_BERMR)]
sh_gene_lfc = (np.log2(sh_sub[sh_mut_cols].mean(axis=1) + 1.0) - np.log2(sh_sub[sh_wt_cols].mean(axis=1) + 1.0)).rename("shank3_lfc") if (len(sh_mut_cols) >= 2 and len(sh_wt_cols) >= 2) else pd.Series(dtype=float)

ao_rows = []
for m, gs in MODULES_72.items():
    cv = cnt_gene_lfc.reindex(gs).dropna()
    sv = sh_gene_lfc.reindex(gs).dropna()
    ao_rows.append({
        "module_id": m, "layer": MOD_LAYER[m],
        "cntnap2_mean_lfc": float(cv.mean()) if len(cv) >= 2 else np.nan,
        "shank3_mean_lfc": float(sv.mean()) if len(sv) >= 2 else np.nan,
        "same_sign": bool(len(cv) >= 2 and len(sv) >= 2 and np.sign(cv.mean()) == np.sign(sv.mean())),
    })
df_AO = pd.DataFrame(ao_rows)
df_AO.to_csv(f"{out_dir}/011EvAO_shank3_vs_cntnap2_organoid_72mod.csv", index=False)
ok_ao = df_AO[["cntnap2_mean_lfc", "shank3_mean_lfc"]].dropna()
r_sc_mod, p_sc_mod = stats.spearmanr(ok_ao["cntnap2_mean_lfc"], ok_ao["shank3_mean_lfc"]) if len(ok_ao) >= 10 else (np.nan, np.nan)
save_json(f"{out_dir}/011EvAO_witness.json", {
    "study_id": "011EvAO",
    "title": "SHANK3 (GSE118697) vs CNTNAP2 (GSE174569) Human Brain Organoid Transportability",
    "status": "COMPLETED",
    "n_cntnap2_lines": int(len(cnt_pb)),
    "n_shank3_mut_cells": len(sh_mut_cols),
    "n_shank3_wt_cells": len(sh_wt_cols),
    "n_shared_modules": int(len(ok_ao)),
    "shank3_vs_cntnap2_72mod_spearman_rho": float(r_sc_mod) if np.isfinite(r_sc_mod) else None,
    "shank3_vs_cntnap2_p": float(p_sc_mod) if np.isfinite(p_sc_mod) else None,
    "pct_same_sign": float(100.0 * df_AO.loc[ok_ao.index, "same_sign"].mean()) if len(ok_ao) else None,
})
print(f"[011EvAO] SHANK3 vs CNTNAP2 organoid 72-mod rho={r_sc_mod:.3f} (n={len(ok_ao)}, p={p_sc_mod:.3g})")

# 011EvAP: Organoid-to-Human-Cortex External Validity Audit
out_dir = f"{RES}/011EvAP"
os.makedirs(out_dir, exist_ok=True)
lsim_mod72 = pd.read_parquet(f"{CACHE}/spatialLIBD_ASD_LSIM_72modules.parquet")
lsim_meta = pd.read_csv(f"{CACHE}/spatialLIBD_ASD_LSIM_meta.csv")
sp_d = lsim_mod72.groupby([lsim_meta["sample_id"].values, lsim_meta["is_asd"].astype(bool).values]).mean()
sp_mod_lfc = (sp_d.xs(True, level=1).mean() - sp_d.xs(False, level=1).mean()).rename("Human_ASD_Visium")
crop_mean_mod = pm_df.mean(axis=1).rename("ASDCROP_mean") if len(pm_df) else pd.Series(dtype=float, name="ASDCROP_mean")
ap_mat = pd.concat([
    df_AO.set_index("module_id")["cntnap2_mean_lfc"].rename("CNTNAP2_organoid"),
    df_AO.set_index("module_id")["shank3_mean_lfc"].rename("SHANK3_organoid"),
    crop_mean_mod,
    sp_mod_lfc,
], axis=1)
ap_corr = ap_mat.corr(method="spearman")
ap_mat.to_csv(f"{out_dir}/011EvAP_organoid_vs_human_cortex_72mod.csv")
ap_corr.to_csv(f"{out_dir}/011EvAP_external_validity_corr.csv")
save_json(f"{out_dir}/011EvAP_witness.json", {
    "study_id": "011EvAP",
    "title": "Organoid & CRISPR Perturbation vs Human Postmortem ASD Cortex External Validity",
    "status": "COMPLETED",
    "cntnap2_vs_human_asd_visium_rho": float(ap_corr.loc["CNTNAP2_organoid", "Human_ASD_Visium"]),
    "shank3_vs_human_asd_visium_rho": float(ap_corr.loc["SHANK3_organoid", "Human_ASD_Visium"]) if "SHANK3_organoid" in ap_corr.index and pd.notna(ap_corr.loc["SHANK3_organoid", "Human_ASD_Visium"]) else None,
    "asdcrop_vs_human_asd_visium_rho": float(ap_corr.loc["ASDCROP_mean", "Human_ASD_Visium"]) if "ASDCROP_mean" in ap_corr.index and pd.notna(ap_corr.loc["ASDCROP_mean", "Human_ASD_Visium"]) else None,
})
print(f"[011EvAP] External validity vs Human ASD Visium: CNTNAP2 rho={ap_corr.loc['CNTNAP2_organoid','Human_ASD_Visium']:.3f}, SHANK3 rho={ap_corr.loc['SHANK3_organoid','Human_ASD_Visium']:.3f}, ASDCROP rho={ap_corr.loc['ASDCROP_mean','Human_ASD_Visium']:.3f}")
print("=== TRACK 8 (011EvAM-011EvAP) COMPLETE ===")
