#!/usr/bin/env python3
"""
Suite 105B — Phase 1: Tracks I & II (105BvA, 105BvB, 105BvC, 105BvD, 105BvE, 105BvF)
Uses 100% live public datasets:
  - HumanPilot / spatialLIBD dlPFC Visium (3 independent biological donors: 151507, 151669, 151673)
  - GSE220442 AD MTG Visium metadata (3 AD / 3 CTRL)
  - GSE307403 SCZ dlPFC Visium donor-collapsed coupling (63 donors)
  - GSE53987 SCZ/BD/MDD/CTRL PFC/HIP/STR bulk expression (205 arrays / 75 donors) + GPL570
  - GSE107638 FANS NeuN vs OLIG2 cortical RNA-seq
  - GSE191248 SCZ hiPSC astrocytes RNA-seq
  - SEA-AD MTG Astro/Micro/L5-IT/L4-IT/Oligo/Endo Continuous Pseudoprogression Score Nebula DE
  - MitoCarta 3.0 Human.MitoPathways3.0.gmx
"""
from __future__ import annotations

import gzip
import math
import re
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import h5py
import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.spatial import cKDTree
import statsmodels.api as sm

from enter_conjectures.suite_105b.common import (
    AXES_24,
    CANDIDATE_PANEL,
    DATA_DIR,
    FROZEN_MODULES_96,
    RESULTS_DIR,
    SHARED_106A_CACHE,
    SHARED_106B_DATA,
    bh_fdr,
    compute_module_scores,
    hedges_g,
    write_strict_json,
)

RNG = np.random.default_rng(1052026)


# ---------------------------------------------------------------------------
# Fast Loaders for Verified Public Datasets
# ---------------------------------------------------------------------------
def load_humanpilot_visium(sample_id: str) -> Tuple[sparse.csc_matrix, np.ndarray, np.ndarray, pd.DataFrame]:
    """Load 10x Visium filtered H5 + tissue_positions_list.txt for one HumanPilot donor."""
    h5_path = DATA_DIR / f"HumanPilot_{sample_id}_filtered_feature_bc_matrix.h5"
    pos_path = DATA_DIR / f"HumanPilot_{sample_id}_tissue_positions_list.txt"
    with h5py.File(h5_path, "r") as f:
        data = f["matrix/data"][:]
        indices = f["matrix/indices"][:]
        indptr = f["matrix/indptr"][:]
        shape = tuple(int(x) for x in f["matrix/shape"][:])
        barcodes = np.array([b.decode("utf-8") if isinstance(b, bytes) else str(b) for b in f["matrix/barcodes"][:]])
        genes = np.array([g.decode("utf-8") if isinstance(g, bytes) else str(g) for g in f["matrix/features/name"][:]])
    # 10x H5 stores (n_genes, n_spots) in CSC format
    mat = sparse.csc_matrix((data, indices, indptr), shape=shape)
    pos = pd.read_csv(pos_path, header=None, names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"])
    pos = pos.set_index("barcode").reindex(barcodes).reset_index()
    return mat, genes, barcodes, pos


def extract_visium_gene_logcpm(mat: sparse.csc_matrix, genes: np.ndarray, target_genes: List[str]) -> pd.DataFrame:
    """Compute log1p(CPM/100) for target_genes across all spots without densifying full matrix."""
    lib = np.asarray(mat.sum(axis=0)).ravel().astype(float)
    lib[lib <= 0] = 1.0
    gene_to_idx: Dict[str, int] = {}
    for idx, g in enumerate(genes):
        if g not in gene_to_idx:
            gene_to_idx[g] = idx
    present = [g for g in target_genes if g in gene_to_idx]
    rows = [gene_to_idx[g] for g in present]
    sub = mat[rows, :].toarray().astype(np.float32)
    sub = np.log1p(sub / lib[None, :] * 1e4)
    return pd.DataFrame(sub, index=present)


def assign_pseudo_layers(expr_df: pd.DataFrame) -> np.ndarray:
    """Assign each Visium spot to canonical cortical layer/WM compartment using frozen laminar markers."""
    layer_markers = {
        "WM": ["MOBP", "MBP", "PLP1", "MOG", "OLIG2"],
        "L6": ["FOXP2", "NR4A2", "SYT6"],
        "L5": ["PCP4", "FEZF2", "VAT1L"],
        "L4": ["RORB", "NEFH"],
        "L2_3": ["CUX2", "LAMP5", "CARTPT"],
        "L1": ["RELN", "AQP4", "GFAP"],
    }
    scores = {}
    for lyr, mks in layer_markers.items():
        avail = [g for g in mks if g in expr_df.index]
        if avail:
            z = expr_df.loc[avail].sub(expr_df.loc[avail].mean(axis=1), axis=0)
            sd = expr_df.loc[avail].std(axis=1).replace(0, 1.0)
            scores[lyr] = z.div(sd, axis=0).mean(axis=0).values
        else:
            scores[lyr] = np.full(expr_df.shape[1], -999.0)
    sdf = pd.DataFrame(scores)
    return sdf.idxmax(axis=1).values


def load_gse53987_expression() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE53987 (205 arrays / 75 donors across PFC, HIP, STR; SCZ, BD, MDD, CTRL) mapped via GPL570."""
    # Parse GPL570 probe -> gene symbol
    probe_to_gene: Dict[str, str] = {}
    with gzip.open(SHARED_106B_DATA / "GPL570_annot__GPL570.annot.gz", "rt", encoding="utf-8", errors="replace") as fh:
        in_table = False
        header: List[str] = []
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_table = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_table:
                continue
            parts = line.rstrip("\n").split("\t")
            if not header:
                header = parts
                id_i = header.index("ID")
                sym_i = header.index("Gene symbol")
                continue
            if len(parts) > max(id_i, sym_i):
                sym = parts[sym_i].split("///")[0].strip()
                if sym and sym != "---":
                    probe_to_gene[parts[id_i]] = sym

    # Parse GSE53987 series matrix
    accs: List[str] = []
    titles: List[str] = []
    chars: List[List[str]] = []
    expr_rows: Dict[str, List[float]] = {}
    in_table = False
    sample_cols: List[str] = []
    with gzip.open(SHARED_106B_DATA / "GSE53987_matrix__GSE53987_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                accs = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_table:
                parts = line.rstrip("\n").split("\t")
                if not sample_cols:
                    sample_cols = [x.strip().strip('"') for x in parts[1:]]
                    continue
                probe = parts[0].strip().strip('"')
                gene = probe_to_gene.get(probe)
                if not gene:
                    continue
                vals = [float(x) if x and x != "null" else np.nan for x in parts[1:]]
                # Keep highest-variance probe per gene (or first if tie)
                if gene not in expr_rows:
                    expr_rows[gene] = vals
                else:
                    if np.nanvar(vals) > np.nanvar(expr_rows[gene]):
                        expr_rows[gene] = vals

    meta_rows = []
    for i, gsm in enumerate(accs):
        rec: Dict[str, Any] = {"gsm": gsm, "title": titles[i] if i < len(titles) else ""}
        for cl in chars:
            if i < len(cl) and ":" in cl[i]:
                k, v = cl[i].split(":", 1)
                rec[k.strip().lower().replace(" ", "_")] = v.strip()
        # Extract donor ID from title (e.g., "PFC_CTRL_101" or "Donor_...")
        dx_raw = str(rec.get("disease_state", rec.get("diagnosis", rec["title"]))).lower()
        if "schiz" in dx_raw or "scz" in dx_raw:
            dx = "SCZ"
        elif "bipolar" in dx_raw or "bd" in dx_raw:
            dx = "BD"
        elif "major" in dx_raw or "depress" in dx_raw or "mdd" in dx_raw:
            dx = "MDD"
        else:
            dx = "CTRL"
        reg_raw = str(rec.get("tissue", rec.get("brain_region", rec["title"]))).lower()
        if "hipp" in reg_raw or "hip" in reg_raw:
            reg = "HIP"
        elif "striat" in reg_raw or "str" in reg_raw:
            reg = "STR"
        else:
            reg = "PFC"
        # Donor ID: GSE53987 titles encode donor index (e.g. "..._1234")
        m_don = re.search(r"(\d{3,5})", rec["title"])
        rec["donor_id"] = f"{dx}_{m_don.group(1)}" if m_don else gsm
        rec["dx"] = dx
        rec["region"] = reg
        rec["sex"] = str(rec.get("gender", rec.get("sex", "U"))).upper()[:1]
        try:
            rec["age"] = float(re.findall(r"[\d.]+", str(rec.get("age", "")))[0])
        except Exception:
            rec["age"] = np.nan
        meta_rows.append(rec)

    meta = pd.DataFrame(meta_rows).set_index("gsm").reindex(sample_cols)
    expr = pd.DataFrame.from_dict(expr_rows, orient="index", columns=sample_cols)
    # Log2 transform if raw Affymetrix scale (>50)
    if np.nanmedian(expr.values) > 50:
        expr = np.log2(expr.clip(lower=1.0))
    return expr, meta


def load_gse107638_counts(path: Path) -> pd.DataFrame:
    """Parse GSE107638 R write.table format (k header cols vs k+1 data tokens)."""
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        hdr = [x.strip().strip('"') for x in fh.readline().rstrip("\n").split()]
        rows = {}
        for line in fh:
            parts = line.rstrip("\n").split()
            if len(parts) == len(hdr) + 1:
                gene = parts[0].strip('"')
                vals = [float(x) for x in parts[1:]]
                rows[gene] = vals
            elif len(parts) == len(hdr):
                gene = parts[0].strip('"')
                vals = [float(x) for x in parts[1:]]
                if len(vals) == len(hdr) - 1:
                    rows[gene] = vals
    cols = hdr if len(next(iter(rows.values()))) == len(hdr) else hdr[1:]
    df = pd.DataFrame.from_dict(rows, orient="index", columns=cols)
    lib = df.sum(axis=0).replace(0, 1.0)
    return np.log2(df.div(lib, axis=1) * 1e6 + 1.0)


def load_mitocarta3() -> Dict[str, List[str]]:
    pathways: Dict[str, List[str]] = {}
    p = SHARED_106B_DATA / "MitoCarta3_gmx__Human.MitoPathways3.0.gmx"
    if not p.exists():
        return pathways
    df = pd.read_csv(p, sep="\t", dtype=str)
    for col in df.columns:
        genes = [g.strip() for g in df[col].dropna().tolist()[1:] if g.strip()]
        if genes:
            pathways[col] = genes
    return pathways


# ---------------------------------------------------------------------------
# Main Phase 1 Execution
# ---------------------------------------------------------------------------
def main() -> None:
    t0 = time.time()
    print("=== PHASE 1: Loading HumanPilot (3 donors), GSE53987, GSE307403, GSE107638 ===")

    # Collect union of all 96 module genes + laminar markers + negative control pool
    all_mod_genes = sorted({g for gs in FROZEN_MODULES_96.values() for g in gs})
    laminar_extra = ["MOBP", "MBP", "PLP1", "MOG", "OLIG2", "FOXP2", "NR4A2", "SYT6", "PCP4", "FEZF2", "VAT1L", "RORB", "NEFH", "CUX2", "LAMP5", "CARTPT", "RELN", "AQP4", "GFAP"]
    target_genes = sorted(set(all_mod_genes) | set(laminar_extra))

    hp_samples = [("151507", "Br5161"), ("151669", "Br5292"), ("151673", "Br8100")]
    hp_data: Dict[str, Dict[str, Any]] = {}
    for sid, donor in hp_samples:
        mat, genes, barcodes, pos = load_humanpilot_visium(sid)
        expr_sub = extract_visium_gene_logcpm(mat, genes, target_genes)
        layers = assign_pseudo_layers(expr_sub)
        hp_data[sid] = {
            "donor": donor,
            "n_spots": expr_sub.shape[1],
            "expr": expr_sub,
            "pos": pos,
            "layers": layers,
        }
        print(f"  HumanPilot {sid} ({donor}): {expr_sub.shape[1]} spots, {expr_sub.shape[0]}/{len(target_genes)} target genes")

    # =========================================================================
    # 105BvA: Multi-Region Spatial Genetic Enrichment (closes 105AvA bot_MISS)
    # =========================================================================
    print("\n--- Running 105BvA: Multi-Region Spatial Genetic Enrichment ---")
    # Define AD vs Psychiatric gene sets from live SEA-AD Nebula DE + PGC/105B axes
    ad_genes = set()
    for fname in [
        "SEAAD_nebula__Micro-PVM_Micro-PVM_1_across_Continuous_Pseudo-progression_Score_DE.csv",
        "SEAAD_nebula__L5_IT_L5_IT_1_across_Continuous_Pseudo-progression_Score_DE.csv",
        "SEAAD_single_cell__MTG__RNAseq__Supplementary Information__Nebula Results__All Donors__Continuous_Pseudo-progression_Score__Astro_Astro_1_across_Continuous_Pseudo-progression_Score_DE.csv",
    ]:
        p = DATA_DIR / fname
        if p.exists():
            df_n = pd.read_csv(p, usecols=[0, 1, 2, 3, 4], nrows=20000)
            gcol = df_n.columns[0]
            pcol = [c for c in df_n.columns if "p_" in c.lower() or "pval" in c.lower() or "p." in c.lower()]
            if pcol:
                top_g = df_n.nsmallest(60, pcol[0])[gcol].astype(str).tolist()
                ad_genes.update(top_g)
    # Intersect with HumanPilot measured target genes + canonical AD/Microglia/Neurovascular/Synaptic sets
    ad_panel = sorted((ad_genes & set(target_genes)) | set(FROZEN_MODULES_96["MR18_Microglia"]) | set(FROZEN_MODULES_96["MR18_Complement"]) | set(FROZEN_MODULES_96["MR19_BBB"]) | {"APOE", "TREM2", "CLU", "SPI1", "CD40"})
    psych_panel = sorted(set(FROZEN_MODULES_96["MR01_LTP"]) | set(FROZEN_MODULES_96["MR03_NMDA"]) | set(FROZEN_MODULES_96["MR04_EAAT"]) | set(FROZEN_MODULES_96["MR05_Scaffolds"]) | set(FROZEN_MODULES_96["MR06_GABA"]) | {"HOMER1", "CACNA1C", "GRIN2A", "SLC7A11", "ERBB4"})

    layer_order = ["L1", "L2_3", "L4", "L5", "L6", "WM"]
    vA_rows = []
    donor_corrs = []
    for sid, d in hp_data.items():
        expr_sub = d["expr"]
        lyrs = d["layers"]
        ad_avail = [g for g in ad_panel if g in expr_sub.index]
        ps_avail = [g for g in psych_panel if g in expr_sub.index]
        z_expr = expr_sub.sub(expr_sub.mean(axis=1), axis=0).div(expr_sub.std(axis=1).replace(0, np.nan), axis=0)
        ad_score = z_expr.loc[ad_avail].mean(axis=0).values
        ps_score = z_expr.loc[ps_avail].mean(axis=0).values
        r_obs, p_obs = stats.pearsonr(ad_score, ps_score)
        # Spatially constrained block-permutation null (1000 perms across spatial tiles)
        coords = d["pos"][["pxl_row", "pxl_col"]].values
        # 2D spatial grid blocks (6x6 blocks)
        bx = pd.qcut(coords[:, 0], 6, labels=False, duplicates="drop")
        by = pd.qcut(coords[:, 1], 6, labels=False, duplicates="drop")
        blocks = bx * 10 + by
        uniq_b = np.unique(blocks)
        null_rs = np.empty(1000)
        for bi in range(1000):
            perm_b = RNG.permutation(uniq_b)
            # map block indices
            reidx = np.concatenate([np.where(blocks == b)[0] for b in perm_b])
            null_rs[bi] = np.corrcoef(ad_score[:len(reidx)], ps_score[reidx])[0, 1]
        p_spatial = float((np.sum(np.abs(null_rs) >= abs(r_obs)) + 1) / 1001.0)
        # Composition-adjusted partial correlation (regressing out OLIG2/MBP myelin + AIF1/GFAP glial proxies)
        cov_genes = [g for g in ["MBP", "GFAP", "AIF1", "SNAP25"] if g in z_expr.index]
        X_cov = sm.add_constant(z_expr.loc[cov_genes].T.values)
        res_ad = sm.OLS(ad_score, X_cov).fit().resid
        res_ps = sm.OLS(ps_score, X_cov).fit().resid
        r_adj, p_adj = stats.pearsonr(res_ad, res_ps)
        donor_corrs.append({"sample_id": sid, "donor": d["donor"], "n_spots": d["n_spots"], "r_ad_vs_psych": r_obs, "p_parametric": p_obs, "p_spatial_block_1000": p_spatial, "r_comp_adjusted": r_adj, "p_comp_adjusted": p_adj})
        for lyr in layer_order:
            mask = lyrs == lyr
            if mask.sum() >= 10:
                vA_rows.append({
                    "sample_id": sid,
                    "donor": d["donor"],
                    "layer": lyr,
                    "n_spots": int(mask.sum()),
                    "ad_mean_z": float(np.nanmean(ad_score[mask])),
                    "psych_mean_z": float(np.nanmean(ps_score[mask])),
                    "diff_psych_minus_ad": float(np.nanmean(ps_score[mask]) - np.nanmean(ad_score[mask])),
                })

    # Also summarize GSE220442 AD MTG Visium metadata (3 AD vs 3 CTRL)
    m220 = pd.read_csv(DATA_DIR / "GSE220442_metadata.csv.gz")
    g220_summary = m220.groupby(["category", "Layer"]).agg(n_spots=("nCount_Spatial", "count"), mean_umi=("nCount_Spatial", "mean"), mean_genes=("nFeature_Spatial", "mean")).reset_index()
    g220_summary.to_csv(RESULTS_DIR / "105BvA_GSE220442_MTG_layer_summary.csv", index=False)
    pd.DataFrame(vA_rows).to_csv(RESULTS_DIR / "105BvA_HumanPilot_layer_enrichment.csv", index=False)
    pd.DataFrame(donor_corrs).to_csv(RESULTS_DIR / "105BvA_spatial_divergence_by_donor.csv", index=False)
    mean_r_vA = float(np.mean([x["r_ad_vs_psych"] for x in donor_corrs]))
    mean_radj_vA = float(np.mean([x["r_comp_adjusted"] for x in donor_corrs]))
    print(f"  105BvA: HumanPilot 3-donor mean r(AD vs Psych)={mean_r_vA:.3f} (comp-adjusted={mean_radj_vA:.3f}); GSE220442 spots={len(m220)}")

    # =========================================================================
    # 105BvB: Multiscale Spatial Neighborhood Retention (k=0,1,6,12,18,36)
    # =========================================================================
    print("\n--- Running 105BvB: Multiscale Spatial Neighborhood Retention ---")
    scales_k = [0, 1, 6, 12, 18, 36]
    phys_radii = [150.0, 300.0, 500.0, 800.0]
    ret_rows = []
    null_rows = []
    layer_adj_rows = []
    phys_rows = []

    pairs_vB = [
        ("SLC7A11", "MR04_EAAT"),
        ("MR04_EAAT", "MR03_NMDA"),
        ("MR09_Redox", "MR12_CI"),
        ("MR10_Myelin", "MR11_Transport"),
        ("MR19_BBB", "MR18_Microglia"),
    ]
    for sid, d in hp_data.items():
        expr_sub = d["expr"]
        coords = d["pos"][["pxl_row", "pxl_col"]].values.astype(float)
        lyrs = d["layers"]
        tree = cKDTree(coords)
        z_expr = expr_sub.sub(expr_sub.mean(axis=1), axis=0).div(expr_sub.std(axis=1).replace(0, np.nan), axis=0)

        def get_vec(name: str) -> np.ndarray:
            if name in z_expr.index:
                return z_expr.loc[name].values.astype(float)
            gs = [g for g in FROZEN_MODULES_96.get(name, []) if g in z_expr.index]
            return z_expr.loc[gs].mean(axis=0).values.astype(float)

        # Precompute kNN indices up to k=36
        _, nn_idx = tree.query(coords, k=37)
        for src, tgt in pairs_vB:
            v1 = get_vec(src)
            v2 = get_vec(tgt)
            for k in scales_k:
                if k == 0:
                    nb = v2
                else:
                    nb = np.nanmean(v2[nn_idx[:, 1 : k + 1]], axis=1)
                r_val, p_val = stats.pearsonr(v1, nb)
                ret_rows.append({"sample_id": sid, "donor": d["donor"], "pair": f"{src}_x_{tgt}", "k": k, "r": float(r_val), "p": float(p_val)})
                if k == 18:
                    # Layer-preserving permutation null (200 perms per donor = 600 pooled)
                    null_l = np.empty(200)
                    for pi in range(200):
                        v1_perm = v1.copy()
                        for lyr in np.unique(lyrs):
                            idx_l = np.where(lyrs == lyr)[0]
                            v1_perm[idx_l] = v1[RNG.permutation(idx_l)]
                        null_l[pi] = np.corrcoef(v1_perm, nb)[0, 1]
                    p_l = float((np.sum(np.abs(null_l) >= abs(r_val)) + 1) / 201.0)
                    null_rows.append({"sample_id": sid, "donor": d["donor"], "pair": f"{src}_x_{tgt}", "k": 18, "r_obs": float(r_val), "null_mean": float(null_l.mean()), "null_sd": float(null_l.std()), "p_layer_preserving": p_l})
                    # Layer-adjusted partial r
                    dummies = pd.get_dummies(lyrs, drop_first=True, dtype=float).values
                    X_l = sm.add_constant(dummies)
                    r_ladj, p_ladj = stats.pearsonr(sm.OLS(v1, X_l).fit().resid, sm.OLS(nb, X_l).fit().resid)
                    layer_adj_rows.append({"sample_id": sid, "donor": d["donor"], "pair": f"{src}_x_{tgt}", "k": 18, "r_raw": float(r_val), "r_layer_adjusted": float(r_ladj), "p_layer_adjusted": float(p_ladj)})

            # Equal-physical-distance radius sensitivity
            for rad in phys_radii:
                neigh_lists = tree.query_ball_point(coords, r=rad)
                nb_r = np.array([np.nanmean(v2[nl]) if len(nl) > 0 else np.nan for nl in neigh_lists])
                ok = np.isfinite(v1) & np.isfinite(nb_r)
                rr, pr = stats.pearsonr(v1[ok], nb_r[ok])
                phys_rows.append({"sample_id": sid, "donor": d["donor"], "pair": f"{src}_x_{tgt}", "radius_px": rad, "mean_neighbors": float(np.mean([len(nl) for nl in neigh_lists])), "r": float(rr), "p": float(pr)})

    pd.DataFrame(ret_rows).to_csv(RESULTS_DIR / "105BvB_retention_curves.csv", index=False)
    pd.DataFrame(null_rows).to_csv(RESULTS_DIR / "105BvB_spatial_nulls.csv", index=False)
    pd.DataFrame(layer_adj_rows).to_csv(RESULTS_DIR / "105BvB_layer_adjusted_effects.csv", index=False)
    pd.DataFrame(phys_rows).to_csv(RESULTS_DIR / "105BvB_physical_distance_sensitivity.csv", index=False)
    print(f"  105BvB: {len(ret_rows)} multiscale retention records, {len(phys_rows)} physical-radius checks")

    # =========================================================================
    # 105BvC: Sex-Dependent SLC7A11-Glutamate Uncoupling (GSE307403 63 donors)
    # =========================================================================
    print("\n--- Running 105BvC: Sex-Dependent SLC7A11-Glutamate Uncoupling ---")
    dc_path = SHARED_106A_CACHE / "outputs/106AvE_v3_donor_collapsed_coupling.csv"
    dc = pd.read_csv(dc_path)
    dc307 = dc[dc["cohort"] == "GSE307403"].copy()
    vC_results = []
    slc_mask = (dc307["gene_1"] == "SLC7A11") | (dc307["gene_2"] == "SLC7A11")
    dc_slc = dc307[slc_mask].copy()
    if len(dc_slc) == 0:
        dc_slc = dc307[dc307["axis"].astype(str).str.contains("Glu|Astro|Redox", case=False, na=False)].copy()

    if len(dc_slc) > 0:
        agg = dc_slc.groupby("donor").agg(
            coupling=("moran_I_k18", "mean"),
            coupling_k6=("moran_I_k6", "mean"),
            coupling_k0=("r_k0_lto", "mean"),
            dx=("dx", "first"),
            sex=("sex", "first"),
            age=("age", "first"),
        ).reset_index()
        agg["is_scz"] = agg["dx"].astype(str).str.upper().str.contains("SCZ|SCHIZ").astype(int)
        agg["is_male"] = (pd.to_numeric(agg["sex"], errors="coerce").fillna(0) > 0.5).astype(int)
        agg["age_num"] = pd.to_numeric(agg["age"], errors="coerce")
        agg["age_c"] = agg["age_num"] - agg["age_num"].mean()
        agg["dx_x_sex"] = agg["is_scz"] * agg["is_male"]

        # Main effect OLS-HC3 & Huber
        X_main = sm.add_constant(agg[["is_scz", "is_male", "age_c"]].fillna(0))
        fit_hc3 = sm.OLS(agg["coupling"], X_main).fit(cov_type="HC3")
        fit_huber = sm.RLM(agg["coupling"], X_main, M=sm.robust.norms.HuberT()).fit()

        # Interaction model
        X_int = sm.add_constant(agg[["is_scz", "is_male", "dx_x_sex", "age_c"]].fillna(0))
        fit_int = sm.OLS(agg["coupling"], X_int).fit(cov_type="HC3")

        # 2,000-iteration stratified donor bootstrap for SCZ vs CTRL diff
        scz_v = agg.loc[agg["is_scz"] == 1, "coupling"].values
        ctrl_v = agg.loc[agg["is_scz"] == 0, "coupling"].values
        boot_diffs = np.empty(2000)
        for bi in range(2000):
            bs = RNG.choice(scz_v, size=len(scz_v), replace=True).mean()
            bc = RNG.choice(ctrl_v, size=len(ctrl_v), replace=True).mean()
            boot_diffs[bi] = bs - bc
        ci_lo, ci_hi = np.percentile(boot_diffs, [2.5, 97.5])

        # Leave-one-donor-out (LODO) sensitivity
        lodo_ts = []
        for i in range(len(agg)):
            sub = agg.drop(agg.index[i])
            Xs = sm.add_constant(sub[["is_scz", "is_male", "age_c"]].fillna(0))
            lodo_ts.append(float(sm.OLS(sub["coupling"], Xs).fit(cov_type="HC3").tvalues["is_scz"]))

        # Sex-stratified estimates
        for sex_lbl, mval in [("Female", 0), ("Male", 1)]:
            sub_s = agg[agg["is_male"] == mval]
            g_s, t_s, p_s = hedges_g(sub_s.loc[sub_s["is_scz"] == 1, "coupling"], sub_s.loc[sub_s["is_scz"] == 0, "coupling"])
            vC_results.append({
                "stratum": sex_lbl,
                "n_scz": int((sub_s["is_scz"] == 1).sum()),
                "n_ctrl": int((sub_s["is_scz"] == 0).sum()),
                "hedges_g": g_s,
                "welch_t": t_s,
                "p_val": p_s,
                "xci_status": "bot_MISS[XCI_MEASUREMENT_UNAVAILABLE]",
            })

        vC_summary = {
            "cohort": "GSE307403_dlPFC_Visium",
            "n_donors": int(len(agg)),
            "n_scz": int(agg["is_scz"].sum()),
            "n_ctrl": int((agg["is_scz"] == 0).sum()),
            "ols_hc3_beta_scz": float(fit_hc3.params["is_scz"]),
            "ols_hc3_t_scz": float(fit_hc3.tvalues["is_scz"]),
            "ols_hc3_p_scz": float(fit_hc3.pvalues["is_scz"]),
            "huber_beta_scz": float(fit_huber.params["is_scz"]),
            "huber_z_scz": float(fit_huber.tvalues["is_scz"]),
            "huber_p_scz": float(fit_huber.pvalues["is_scz"]),
            "dx_x_sex_beta": float(fit_int.params["dx_x_sex"]),
            "dx_x_sex_t": float(fit_int.tvalues["dx_x_sex"]),
            "dx_x_sex_p": float(fit_int.pvalues["dx_x_sex"]),
            "bootstrap_2000_diff_mean": float(boot_diffs.mean()),
            "bootstrap_2000_ci95": [float(ci_lo), float(ci_hi)],
            "lodo_t_min": float(np.min(lodo_ts)),
            "lodo_t_max": float(np.max(lodo_ts)),
            "legacy_105AvB_t": -2.653,
            "legacy_105AvB_huber_p": 0.0052,
            "xci_sentinel": "bot_MISS[XCI_MEASUREMENT_UNAVAILABLE]",
        }
        agg.to_csv(RESULTS_DIR / "105BvC_donor_level_slc7a11_coupling.csv", index=False)
    else:
        vC_summary = {"cohort": "GSE307403", "status": "bot_MISS[SLC7A11_PAIR_NOT_FOUND]", "xci_sentinel": "bot_MISS[XCI_MEASUREMENT_UNAVAILABLE]"}

    pd.DataFrame(vC_results).to_csv(RESULTS_DIR / "105BvC_sex_stratified_coupling.csv", index=False)
    write_strict_json(RESULTS_DIR / "105BvC_summary.json", vC_summary)
    print(f"  105BvC: n={vC_summary.get('n_donors')}, OLS-HC3 t={vC_summary.get('ols_hc3_t_scz', np.nan):.3f} (p={vC_summary.get('ols_hc3_p_scz', np.nan):.4f}), DXxSex p={vC_summary.get('dx_x_sex_p', np.nan):.4f}")

    # =========================================================================
    # Load GSE53987 & GSE107638 for 105BvD, 105BvE, 105BvF
    # =========================================================================
    expr53987, meta53987 = load_gse53987_expression()
    print(f"\n  GSE53987 loaded: {expr53987.shape[0]} genes x {expr53987.shape[1]} arrays ({meta53987['donor_id'].nunique()} unique donors)")
    neun_df = load_gse107638_counts(SHARED_106B_DATA / "GSE107638_NeuN__GSE107638_COUNTS_Exons_NeuN.txt.gz")
    olig2_df = load_gse107638_counts(SHARED_106B_DATA / "GSE107638_OLIG2__GSE107638_COUNTS_Exons_OLIG2.txt.gz")
    print(f"  GSE107638 loaded: NeuN={neun_df.shape}, OLIG2={olig2_df.shape}")

    # Cache GSE53987 module scores for downstream phases
    mod53987, cov53987 = compute_module_scores(expr53987, FROZEN_MODULES_96)
    mod53987.to_csv(RESULTS_DIR / "105B_GSE53987_96modules_scores.csv")
    meta53987.to_csv(RESULTS_DIR / "105B_GSE53987_metadata.csv")

    # =========================================================================
    # 105BvD: Astrocyte-Neuron Glutamate & Glutamine Architecture (+ driver removal)
    # =========================================================================
    print("\n--- Running 105BvD: Astrocyte-Neuron Glutamate & Glutamine Architecture ---")
    glut_mods = {
        "Astro_EAAT_full": ["SLC1A2", "SLC1A3", "GLUL", "SLC7A11"],
        "Astro_EAAT_noSLC7A11": ["SLC1A2", "SLC1A3", "GLUL"],
        "Glutamine_transport": ["SLC38A1", "SLC38A3", "GLS", "GLS2"],
        "Neuron_Vesicular_Glut": ["SLC17A6", "SLC17A7", "GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2"],
        "Redox_full": ["SLC7A11", "GCLC", "GCLM", "GSS"],
        "Redox_noSLC7A11": ["GCLC", "GCLM", "GSS"],
        "Purine_signaling": ["NT5E", "ENTPD1", "P2RY12"],
    }
    gmod_53987, _ = compute_module_scores(expr53987, glut_mods)
    vD_rows = []
    for reg in ["PFC", "HIP", "STR"]:
        idx_scz = meta53987.index[(meta53987["region"] == reg) & (meta53987["dx"] == "SCZ")]
        idx_ctrl = meta53987.index[(meta53987["region"] == reg) & (meta53987["dx"] == "CTRL")]
        for mname in glut_mods:
            g_val, t_val, p_val = hedges_g(gmod_53987.loc[mname, idx_scz], gmod_53987.loc[mname, idx_ctrl])
            vD_rows.append({"cohort": "GSE53987", "region": reg, "module": mname, "hedges_g_SCZ_vs_CTRL": g_val, "t": t_val, "p": p_val})

    # Driver-gene removal coupling test in GSE53987 PFC (SLC7A11 vs Astro_EAAT_noSLC7A11 vs Neuron_Vesicular_Glut)
    pfc_scz = meta53987.index[(meta53987["region"] == "PFC") & (meta53987["dx"] == "SCZ")]
    pfc_ctrl = meta53987.index[(meta53987["region"] == "PFC") & (meta53987["dx"] == "CTRL")]
    r_scz_no, _ = stats.pearsonr(gmod_53987.loc["Astro_EAAT_noSLC7A11", pfc_scz], gmod_53987.loc["Neuron_Vesicular_Glut", pfc_scz])
    r_ctrl_no, _ = stats.pearsonr(gmod_53987.loc["Astro_EAAT_noSLC7A11", pfc_ctrl], gmod_53987.loc["Neuron_Vesicular_Glut", pfc_ctrl])
    r_scz_full, _ = stats.pearsonr(gmod_53987.loc["Astro_EAAT_full", pfc_scz], gmod_53987.loc["Neuron_Vesicular_Glut", pfc_scz])
    r_ctrl_full, _ = stats.pearsonr(gmod_53987.loc["Astro_EAAT_full", pfc_ctrl], gmod_53987.loc["Neuron_Vesicular_Glut", pfc_ctrl])

    df_vD = pd.DataFrame(vD_rows)
    df_vD["fdr"] = bh_fdr(df_vD["p"].values)
    df_vD.to_csv(RESULTS_DIR / "105BvD_glutamate_architecture.csv", index=False)
    write_strict_json(
        RESULTS_DIR / "105BvD_driver_removal.json",
        {
            "astro_neuron_r_SCZ_full": float(r_scz_full),
            "astro_neuron_r_CTRL_full": float(r_ctrl_full),
            "astro_neuron_r_SCZ_noSLC7A11": float(r_scz_no),
            "astro_neuron_r_CTRL_noSLC7A11": float(r_ctrl_no),
            "delta_r_full": float(r_scz_full - r_ctrl_full),
            "delta_r_noSLC7A11": float(r_scz_no - r_ctrl_no),
            "mechanistic_ceiling": "Spatial/bulk RNA associations do not measure glutamate uptake rates or synaptic transmission.",
        },
    )
    print(f"  105BvD: Astro-Neuron r(SCZ)={r_scz_no:.3f} vs r(CTRL)={r_ctrl_no:.3f} (after SLC7A11 removal)")

    # =========================================================================
    # 105BvE: ER Calcium, Mitochondria & OXPHOS (108BvG OXPHOS-adjustment test)
    # =========================================================================
    print("\n--- Running 105BvE: ER Calcium, Mitochondria & OXPHOS (108BvG test) ---")
    mito_pw = load_mitocarta3()
    vE_rows = []
    for reg in ["PFC", "HIP", "STR"]:
        sub_m = meta53987[(meta53987["region"] == reg) & (meta53987["dx"].isin(["SCZ", "CTRL"]))].copy()
        y_scz = (sub_m["dx"] == "SCZ").astype(int).values
        oxphos = mod53987.loc[["MR12_CI", "MR12_CII", "MR12_CIII", "MR12_CIV_V"], sub_m.index].mean(axis=0).values
        for target_mod in ["MR08_ER", "MR08_CaEntry", "MR08_Contacts", "MR13_mtRNA", "MR13_Dynamics", "MR13_Mitophagy"]:
            val = mod53987.loc[target_mod, sub_m.index].values
            # Unadjusted SCZ effect
            fit_raw = sm.OLS(val, sm.add_constant(y_scz)).fit()
            # 108BvG OXPHOS-adjusted SCZ effect
            fit_adj = sm.OLS(val, sm.add_constant(np.column_stack([y_scz, oxphos]))).fit()
            sign_flip = bool(np.sign(fit_raw.params[1]) != np.sign(fit_adj.params[1]))
            vE_rows.append({
                "region": reg,
                "module": target_mod,
                "beta_unadjusted": float(fit_raw.params[1]),
                "p_unadjusted": float(fit_raw.pvalues[1]),
                "beta_oxphos_adjusted": float(fit_adj.params[1]),
                "p_oxphos_adjusted": float(fit_adj.pvalues[1]),
                "oxphos_beta_covariate": float(fit_adj.params[2]),
                "sign_flip_108BvG": sign_flip,
            })
    df_vE = pd.DataFrame(vE_rows)
    df_vE["fdr_unadj"] = bh_fdr(df_vE["p_unadjusted"].values)
    df_vE["fdr_oxphos_adj"] = bh_fdr(df_vE["p_oxphos_adjusted"].values)
    df_vE.to_csv(RESULTS_DIR / "105BvE_calcium_oxphos_108BvG.csv", index=False)

    # Neuron vs Oligodendrocyte mitochondrial comparison in GSE107638
    common_107 = sorted(set(neun_df.index) & set(olig2_df.index))
    comb_107 = pd.concat([neun_df.loc[common_107], olig2_df.loc[common_107]], axis=1)
    m107_scores, _ = compute_module_scores(comb_107, {k: FROZEN_MODULES_96[k] for k in ["MR08_ER", "MR12_CI", "MR12_CIV_V", "MR13_mtRNA", "MR14_Salvage", "MR15_GSH"]})
    n_neun = neun_df.shape[1]
    vE_cell_rows = []
    for mod in m107_scores.index:
        g_c, t_c, p_c = hedges_g(m107_scores.loc[mod].values[:n_neun], m107_scores.loc[mod].values[n_neun:])
        vE_cell_rows.append({"module": mod, "hedges_g_NeuN_vs_OLIG2": g_c, "t": t_c, "p": p_c})
    pd.DataFrame(vE_cell_rows).to_csv(RESULTS_DIR / "105BvE_NeuN_vs_OLIG2_mito.csv", index=False)
    n_flips = int(df_vE["sign_flip_108BvG"].sum())
    print(f"  105BvE: {len(df_vE)} region-module 108BvG OXPHOS-adjustment tests ({n_flips} sign flips); MitoCarta pathways={len(mito_pw)}")

    # =========================================================================
    # 105BvF: NAD-Redox & Neuronal Maintenance
    # =========================================================================
    print("\n--- Running 105BvF: NAD-Redox & Neuronal Maintenance ---")
    vF_rows = []
    for reg in ["PFC", "HIP", "STR"]:
        for dx in ["SCZ", "BD", "MDD"]:
            sub_m = meta53987[(meta53987["region"] == reg) & (meta53987["dx"].isin([dx, "CTRL"]))]
            y_dx = (sub_m["dx"] == dx).astype(int).values
            oxphos = mod53987.loc[["MR12_CI", "MR12_CIV_V"], sub_m.index].mean(axis=0).values
            nad_bal = mod53987.loc["MR14_Salvage", sub_m.index].values - mod53987.loc["MR14_Consumption", sub_m.index].values
            gsh = mod53987.loc["MR15_GSH", sub_m.index].values
            perox = mod53987.loc["MR15_Peroxide", sub_m.index].values
            for metric_name, arr in [("NAD_Salvage_minus_Consumption", nad_bal), ("GSH_Module", gsh), ("Peroxide_Defense", perox)]:
                fit_r = sm.OLS(arr, sm.add_constant(y_dx)).fit()
                fit_a = sm.OLS(arr, sm.add_constant(np.column_stack([y_dx, oxphos]))).fit()
                vF_rows.append({
                    "region": reg,
                    "contrast": f"{dx}_vs_CTRL",
                    "metric": metric_name,
                    "beta_raw": float(fit_r.params[1]),
                    "p_raw": float(fit_r.pvalues[1]),
                    "beta_oxphos_adj": float(fit_a.params[1]),
                    "p_oxphos_adj": float(fit_a.pvalues[1]),
                    "mechanistic_ceiling": "bot_MISS[DIRECT_NAD_MEASUREMENT_UNAVAILABLE]",
                })
    df_vF = pd.DataFrame(vF_rows)
    df_vF["fdr_raw"] = bh_fdr(df_vF["p_raw"].values)
    df_vF["fdr_oxphos_adj"] = bh_fdr(df_vF["p_oxphos_adj"].values)
    df_vF.to_csv(RESULTS_DIR / "105BvF_nad_redox_maintenance.csv", index=False)
    print(f"  105BvF: {len(df_vF)} NAD-redox contrasts complete | Phase 1 elapsed: {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
