#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 108Ev Phase 2: Single-Nucleus & Spatial Transcriptomics
Executes 3 studies on live public GEO data under ENTER-SIS 4.2 (strict donor-level inference):
  - 108EvB: Cell-type-resolved nuclear envelope ageing (GSE167186 17-donor snRNA-seq)
  - 108EvC: Spatial localization of exercise-associated nuclear remodelling (GSE270703 5 paired donors, exploratory p_min=0.0625)
  - 108EvQ: Cellular decomposition of genome-maintenance & ageing modules (GSE167186 bulk + 17-donor snRNA-seq)
"""
from __future__ import annotations

import gzip
import io
import tarfile
from pathlib import Path
from typing import Dict, List, Tuple

import h5py
import numpy as np
import pandas as pd
from scipy import io as spio
from scipy import sparse, stats

from core_108ev import (
    BASE, DATA, RES,
    MODULES_CORE,
    resolve_genes, bh_fdr, hedges_g, paired_dz, ols_fit, log2_cpm,
    score_module_z, parse_series_meta, save_json,
)

CELL_MARKERS = {
    "Type_I_Myonuclei": ["MYH7", "TNNT1", "TNNC1", "MYL2", "MYL3", "ATP2A2"],
    "Type_II_Myonuclei": ["MYH1", "MYH2", "MYH4", "TNNT3", "TNNC2", "ACTN3", "ATP2A1"],
    "Satellite_MuSC": ["PAX7", "MYF5", "MYOD1", "CDH15", "NCAM1"],
    "FAPs": ["PDGFRA", "DCN", "LUM", "COL1A1", "COL3A1", "CFD"],
    "Endothelial": ["PECAM1", "VWF", "CDH5", "KDR", "FLT1"],
    "Immune": ["PTPRC", "CD68", "CD163", "MRC1", "CD3D", "MS4A1", "LYZ"],
}


def load_10x_h5(h5_path: Path) -> Tuple[sparse.csc_matrix, np.ndarray]:
    with h5py.File(h5_path, "r") as f:
        data = f["matrix/data"][:]
        indices = f["matrix/indices"][:]
        indptr = f["matrix/indptr"][:]
        shape = tuple(f["matrix/shape"][:])
        genes = np.array([g.decode("utf-8", errors="replace") for g in f["matrix/features/name"][:]])
    mat = sparse.csc_matrix((data, indices, indptr), shape=shape)
    return mat, genes


def assign_cell_types_csc(mat: sparse.csc_matrix, genes: np.ndarray) -> np.ndarray:
    """Fast vectorized canonical marker assignment for skeletal muscle nuclei."""
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    n_cells = mat.shape[1]
    lib = np.asarray(mat.sum(axis=0)).ravel()
    lib = np.where(lib > 0, lib, 1.0)
    ctypes = list(CELL_MARKERS.keys())
    scores = np.zeros((len(ctypes), n_cells), dtype=float)
    for ci, ct in enumerate(ctypes):
        idxs = [gene_to_idx[g] for g in CELL_MARKERS[ct] if g in gene_to_idx]
        if idxs:
            sub = mat[idxs, :].sum(axis=0)
            scores[ci] = np.log1p(np.asarray(sub).ravel() / lib * 1e4)
    best = np.argmax(scores, axis=0)
    max_s = np.max(scores, axis=0)
    labels = np.array([ctypes[i] if max_s[k] > 0.1 else "Other" for k, i in enumerate(best)])
    return labels


def build_gse167186_pseudobulk() -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Stream all 17 GSE167186 snRNA .h5 donors into donor×celltype pseudobulk + cell fractions."""
    meta = parse_series_meta(DATA / "GSE167186-GPL24676_series_matrix.txt.gz")
    meta["group"] = [str(x).split(":", 1)[-1].strip() for x in meta.get("char_group", "")]
    meta["age"] = [pd.to_numeric(str(x).split(":", 1)[-1].strip(), errors="coerce") for x in meta.get("char_age", "")]
    h5_files = sorted((DATA / "gse167186_snrna").glob("*.h5"))
    pb_cols = {}
    pb_meta = []
    frac_rows = []
    genes_ref = None
    total_nuclei = 0

    for h5p in h5_files:
        gsm = h5p.name.split("_")[0]
        if gsm not in meta.index:
            continue
        mat, genes = load_10x_h5(h5p)
        if genes_ref is None:
            genes_ref = genes
        # Filter nuclei with >= 200 UMIs
        umi = np.asarray(mat.sum(axis=0)).ravel()
        keep = umi >= 200
        mat = mat[:, keep]
        n_nuc = int(mat.shape[1])
        total_nuclei += n_nuc
        labels = assign_cell_types_csc(mat, genes)
        grp = meta.loc[gsm, "group"]
        age = meta.loc[gsm, "age"]
        f_row = {"donor": gsm, "group": grp, "age": age, "total_nuclei": n_nuc}
        for ct in list(CELL_MARKERS.keys()) + ["Other"]:
            mask = labels == ct
            cnt = int(mask.sum())
            f_row[f"frac_{ct}"] = cnt / max(n_nuc, 1)
            if cnt >= 15:
                key = f"{gsm}__{ct}"
                pb_cols[key] = np.asarray(mat[:, mask].sum(axis=1)).ravel()
                pb_meta.append({"key": key, "donor": gsm, "cell_type": ct, "group": grp, "age": age, "n_nuclei": cnt})
        frac_rows.append(f_row)

    pb_df = pd.DataFrame(pb_cols, index=genes_ref).groupby(level=0).sum()
    pb_expr = log2_cpm(pb_df)
    pb_meta_df = pd.DataFrame(pb_meta).set_index("key")
    frac_df = pd.DataFrame(frac_rows)
    print(f"  GSE167186 snRNA pseudobulk: {total_nuclei} nuclei across {len(frac_df)} donors, {pb_expr.shape[1]} donor×celltype profiles")
    return pb_expr, pb_meta_df, frac_df


def run_108EvB(pb_expr: pd.DataFrame, pb_meta: pd.DataFrame, frac_df: pd.DataFrame):
    out = RES / "studies/108EvB_celltype_nuclear_ageing"
    out.mkdir(parents=True, exist_ok=True)
    mods = ["A08_Nuclear_Lamina", "Nuclear_Pore", "Nuclear_Envelope_12", "A16_OXPHOS", "A28_Cellular_Senescence"]
    rows = []
    inter_rows = []
    for mname in mods:
        z, found = score_module_z(pb_expr, MODULES_CORE[mname])
        pb_meta_m = pb_meta.copy()
        pb_meta_m["score"] = z.loc[pb_meta_m.index].values
        for ct in sorted(pb_meta_m["cell_type"].unique()):
            sub = pb_meta_m[pb_meta_m["cell_type"] == ct]
            old_v = sub.loc[sub["group"].str.contains("Old", case=False), "score"]
            yng_v = sub.loc[sub["group"].str.contains("Young", case=False), "score"]
            res = hedges_g(old_v, yng_v)
            rows.append({"module": mname, "cell_type": ct, "n_genes": len(found), **res})
        # Age × Myonuclei vs Non-Myonuclei interaction
        is_old = pb_meta_m["group"].str.contains("Old", case=False).astype(float).values
        is_myo = pb_meta_m["cell_type"].str.contains("Myonuclei").astype(float).values
        fit = ols_fit(np.column_stack([np.ones(len(pb_meta_m)), is_old, is_myo, is_old * is_myo]), pb_meta_m["score"].values, target_col=3)
        inter_rows.append({"module": mname, "Age_x_Myonuclei_beta": fit["beta"], "se": fit["se"], "p": fit["p"], "n_profiles": fit["n"]})

    df = pd.DataFrame(rows); df["fdr"] = bh_fdr(df["p"])
    df_int = pd.DataFrame(inter_rows); df_int["fdr"] = bh_fdr(df_int["p"])
    df.to_csv(out / "108EvB_celltype_nuclear_ageing.csv", index=False)
    df_int.to_csv(out / "108EvB_age_x_celltype_interaction.csv", index=False)
    frac_df.to_csv(out / "108EvB_donor_cell_fractions.csv", index=False)
    s = {
        "study_id": "108EvB",
        "cohort": "GSE167186 snRNA-seq (17 donors; reused cohort for cellular specificity, NOT independent cohort replication)",
        "interactions": df_int.to_dict("records"),
        "celltype_results": df.to_dict("records"),
    }
    save_json(s, out / "108EvB_summary.json")
    print("  108EvB done.")
    return s


def run_108EvC():
    out = RES / "studies/108EvC_spatial_nuclear_remodelling"
    out.mkdir(parents=True, exist_ok=True)
    meta = parse_series_meta(DATA / "GSE270703_series_matrix.txt.gz")
    meta["donor"] = [str(t).split(",")[0].strip() for t in meta["title"]]
    meta["condition"] = [str(t).split(",")[-1].strip() for t in meta["title"]]

    myo_genes = ["MYH7", "MYH2", "MYH1", "ACTA1", "TTN", "CKM"]
    int_genes = ["COL1A1", "COL3A1", "DCN", "PDGFRA", "PECAM1", "VWF"]
    mods = ["A08_Nuclear_Lamina", "Nuclear_Pore", "A16_OXPHOS", "SR_Calcium", "A28_Cellular_Senescence"]

    pb_cols = {}
    pb_meta = []
    spatial_qc = []

    with tarfile.open(DATA / "GSE270703_RAW.tar") as tf:
        members = {m.name: m for m in tf.getmembers()}
        for gsm, r in meta.iterrows():
            mtx_name = next((n for n in members if n.startswith(gsm + "_") and n.endswith("_matrix.mtx.gz")), None)
            feat_name = next((n for n in members if n.startswith(gsm + "_") and n.endswith("_features.tsv.gz")), None)
            if not mtx_name or not feat_name:
                continue
            with gzip.open(tf.extractfile(members[feat_name]), "rt", errors="replace") as f:
                genes = np.array([ln.strip().split("\t")[1] if "\t" in ln else ln.strip() for ln in f])
            with gzip.open(tf.extractfile(members[mtx_name]), "rb") as f:
                mat = spio.mmread(io.BytesIO(f.read())).tocsc()
            g2i = {g: i for i, g in enumerate(genes)}
            lib = np.asarray(mat.sum(axis=0)).ravel()
            keep = lib >= 200
            mat = mat[:, keep]
            lib = lib[keep]
            myo_i = [g2i[g] for g in myo_genes if g in g2i]
            int_i = [g2i[g] for g in int_genes if g in g2i]
            myo_s = np.asarray(mat[myo_i, :].sum(axis=0)).ravel() / lib
            int_s = np.asarray(mat[int_i, :].sum(axis=0)).ravel() / lib
            # Split spots into Myofiber_Rich (top 70% myo/int ratio) vs Interstitial_Rich (top 30% interstitial)
            ratio = np.log1p(int_s * 1e4) - np.log1p(myo_s * 1e4)
            thr = np.percentile(ratio, 70)
            is_int = ratio >= thr
            for comp, mask in [("Myofiber_Rich", ~is_int), ("Interstitial_Rich", is_int)]:
                key = f"{gsm}__{comp}"
                pb_cols[key] = np.asarray(mat[:, mask].sum(axis=1)).ravel()
                pb_meta.append({"key": key, "gsm": gsm, "donor": r["donor"], "condition": r["condition"], "compartment": comp, "n_spots": int(mask.sum())})
            spatial_qc.append({"gsm": gsm, "donor": r["donor"], "condition": r["condition"], "n_spots_qc": int(mat.shape[1]), "interstitial_spots": int(is_int.sum())})

    pb_df = pd.DataFrame(pb_cols, index=genes).groupby(level=0).sum()
    pb_expr = log2_cpm(pb_df)
    pb_meta_df = pd.DataFrame(pb_meta).set_index("key")

    rows = []
    for mname in mods:
        z, found = score_module_z(pb_expr, MODULES_CORE[mname])
        pb_meta_df["score"] = z.loc[pb_meta_df.index].values
        for comp in ("Myofiber_Rich", "Interstitial_Rich"):
            sub = pb_meta_df[pb_meta_df["compartment"] == comp]
            piv = sub.pivot_table(index="donor", columns="condition", values="score", aggfunc="first").dropna(subset=["Sedentary", "Exercised"])
            res = paired_dz(piv["Exercised"].values, piv["Sedentary"].values, exact_perm_max_n=12)
            rows.append({
                "module": mname, "compartment": comp, "n_genes": len(found),
                "Exercised_vs_Sedentary_dz": res["dz"], "p_parametric": res["p"],
                "p_exact_signflip": res["p_exact_signflip"], "n_donor_pairs": res["n"],
                "exploratory_boundary": "EXPLORATORY_N5_PMIN_0.0625",
            })

    df = pd.DataFrame(rows)
    df.to_csv(out / "108EvC_spatial_compartment_exercise.csv", index=False)
    pd.DataFrame(spatial_qc).to_csv(out / "108EvC_spatial_qc.csv", index=False)
    s = {
        "study_id": "108EvC",
        "cohort": "GSE270703 Visium Spatial (5 paired young donors, 10 sections)",
        "designation": "EXPLORATORY_SPATIAL_LOCALIZATION",
        "exact_signflip_p_min": 0.0625,
        "qc": spatial_qc,
        "results": df.to_dict("records"),
    }
    save_json(s, out / "108EvC_summary.json")
    print(f"  108EvC done ({len(spatial_qc)} Visium sections across 5 paired donors).")
    return s


def run_108EvQ(pb_expr: pd.DataFrame, pb_meta: pd.DataFrame, frac_df: pd.DataFrame):
    out = RES / "studies/108EvQ_genome_maintenance_decomposition"
    out.mkdir(parents=True, exist_ok=True)
    mods = ["M01_BER_DNA_Repair", "M02_Replication_Fidelity", "M03_Chromosome_Structure", "M04_HR_DSB_Repair", "A08_Nuclear_Lamina", "A16_OXPHOS", "A28_Cellular_Senescence", "A27_Cellular_Proliferation"]

    # Compute mean cell-type fractions in Old vs Young
    old_f = frac_df[frac_df["group"].str.contains("Old", case=False)]
    yng_f = frac_df[frac_df["group"].str.contains("Young", case=False)]
    ctypes = [c for c in CELL_MARKERS.keys() if f"frac_{c}" in frac_df.columns]

    rows = []
    for mname in mods:
        z, found = score_module_z(pb_expr, MODULES_CORE[mname])
        pm = pb_meta.copy()
        pm["score"] = z.loc[pm.index].values
        # Kitagawa decomposition:
        # delta_total = sum_c (p_old_c * mu_old_c - p_yng_c * mu_yng_c)
        #             = sum_c [ 0.5*(p_old_c + p_yng_c)*(mu_old_c - mu_yng_c) ] (within-cell)
        #             + sum_c [ 0.5*(mu_old_c + mu_yng_c)*(p_old_c - p_yng_c) ] (composition)
        within_sum, comp_sum = 0.0, 0.0
        myo_g = np.nan
        for ct in ctypes:
            p_old = float(old_f[f"frac_{ct}"].mean())
            p_yng = float(yng_f[f"frac_{ct}"].mean())
            sub = pm[pm["cell_type"] == ct]
            mu_old = float(sub.loc[sub["group"].str.contains("Old", case=False), "score"].mean()) if len(sub) else 0.0
            mu_yng = float(sub.loc[sub["group"].str.contains("Young", case=False), "score"].mean()) if len(sub) else 0.0
            if np.isfinite(mu_old) and np.isfinite(mu_yng):
                within_sum += 0.5 * (p_old + p_yng) * (mu_old - mu_yng)
                comp_sum += 0.5 * (mu_old + mu_yng) * (p_old - p_yng)
            if ct == "Type_II_Myonuclei":
                res_m = hedges_g(sub.loc[sub["group"].str.contains("Old", case=False), "score"], sub.loc[sub["group"].str.contains("Young", case=False), "score"])
                myo_g = res_m["g"]
        total_delta = within_sum + comp_sum
        comp_share = abs(comp_sum) / (abs(within_sum) + abs(comp_sum) + 1e-12)
        rows.append({
            "module": mname, "n_genes": len(found),
            "delta_total_reconstructed": total_delta,
            "delta_within_celltype": within_sum,
            "delta_composition": comp_sum,
            "composition_attribution_share": comp_share,
            "Type_II_Myonuclei_g": myo_g,
        })
    df = pd.DataFrame(rows)
    df.to_csv(out / "108EvQ_cellular_attribution_atlas.csv", index=False)
    # Also test cell-fraction ageing shifts
    f_rows = []
    for ct in ctypes:
        res = hedges_g(old_f[f"frac_{ct}"], yng_f[f"frac_{ct}"])
        f_rows.append({"cell_type": ct, "mean_frac_old": float(old_f[f"frac_{ct}"].mean()), "mean_frac_young": float(yng_f[f"frac_{ct}"].mean()), **res})
    df_f = pd.DataFrame(f_rows); df_f["fdr"] = bh_fdr(df_f["p"])
    df_f.to_csv(out / "108EvQ_cell_fraction_age_shifts.csv", index=False)
    s = {"study_id": "108EvQ", "decomposition": df.to_dict("records"), "cell_fractions": df_f.to_dict("records")}
    save_json(s, out / "108EvQ_summary.json")
    print("  108EvQ done.")
    return s


def main() -> None:
    print("=== Suite 108Ev Phase 2: Single-Nucleus & Spatial Transcriptomics ===")
    pb_expr, pb_meta, frac_df = build_gse167186_pseudobulk()
    sB = run_108EvB(pb_expr, pb_meta, frac_df)
    sC = run_108EvC()
    sQ = run_108EvQ(pb_expr, pb_meta, frac_df)
    save_json({"108EvB": sB, "108EvC": sC, "108EvQ": sQ}, RES / "phase2_summary.json")
    print("=== Phase 2 (3/20 studies) COMPLETE ===")


if __name__ == "__main__":
    main()
