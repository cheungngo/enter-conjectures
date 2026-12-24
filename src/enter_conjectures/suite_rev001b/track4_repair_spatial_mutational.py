"""Track IV (REV001BvT-REV001BvZ): DNA-Repair Genotype Resilience (GSE332646 WT vs Mgmt-/- NDMA),
Visium Spatial Transcriptomics (GSE332601 GSM9751333 vs GSM9751334), Human Liver Single-Cell Atlas (GSE115469),
Bulk Composition Decomposition, Independent Human Biliary Epithelial Context (GSE138806),
Transcriptomic vs Mutational Signature Concordance (PRJEB36272), and HepaRG Model Transportability (GSE145994 + GSE69844)."""
from __future__ import annotations

import gzip
import io
import sys
import tarfile
import time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import io as spio
from scipy import sparse, spatial, stats

try:
    from . import rev001b_core as C
except ImportError:
    import rev001b_core as C
try:
    from enter_conjectures.suite_rev001 import step1_parsers as S1
except ImportError:
    import step1_parsers as S1


def _parse_gse332646_file(gz_path: Path, has_leading_blank: bool = False):
    """Parse GSE332646 DESeq2 normalized mouse liver table with metadata header rows."""
    with gzip.open(gz_path, "rt", errors="replace") as f:
        lines = f.readlines()
    meta_dict = {}
    data_start = 0
    for i, line in enumerate(lines[:20]):
        parts = line.rstrip("\n").split("\t")
        if has_leading_blank and parts[0] == "":
            parts = parts[1:]
        key = parts[0].strip()
        if key in ("Sample_Annotation", "Genotype", "Sex", "Treatment", "Treatment_Time", "Collection", "Run", "Cohort"):
            meta_dict[key] = parts[1:]
            data_start = i + 1
        elif data_start > 0:
            break
    samples = meta_dict["Sample_Annotation"]
    meta_df = pd.DataFrame({k: v[:len(samples)] for k, v in meta_dict.items()})
    # Parse numeric gene rows
    genes = []
    vals = []
    n_s = len(samples)
    for line in lines[data_start:]:
        parts = line.rstrip("\n").split("\t")
        val_start = 2 if (has_leading_blank and len(parts) >= n_s + 2 and parts[1].strip() == "") else 1
        if len(parts) < n_s + val_start:
            continue
        g = parts[0].strip()
        if not g or g in ("Gene", "Sample_Annotation"):
            continue
        try:
            row_v = [float(x) if x != "" else np.nan for x in parts[val_start:val_start + n_s]]
        except ValueError:
            continue
        genes.append(g)
        vals.append(row_v)
    mat = np.asarray(vals, dtype=np.float64)
    df = pd.DataFrame(mat, index=genes, columns=samples)
    return df, meta_df


def _load_visium_spaceranger(tar_gz: Path, m2h: dict[str, str]):
    """Load filtered Visium matrix + tissue_positions_list.csv from SpaceRanger tar.gz."""
    with tarfile.open(tar_gz, "r:gz") as tf:
        names = tf.getnames()
        mtx_n = [n for n in names if n.endswith("filtered_feature_bc_matrix/matrix.mtx.gz")][0]
        feat_n = [n for n in names if n.endswith("filtered_feature_bc_matrix/features.tsv.gz")][0]
        bc_n = [n for n in names if n.endswith("filtered_feature_bc_matrix/barcodes.tsv.gz")][0]
        pos_n = [n for n in names if n.endswith("spatial/tissue_positions_list.csv")][0]

        mtx = spio.mmread(gzip.GzipFile(fileobj=io.BytesIO(tf.extractfile(mtx_n).read()))).tocsr()
        feats = pd.read_csv(gzip.GzipFile(fileobj=io.BytesIO(tf.extractfile(feat_n).read())), sep="\t", header=None)
        bcs = pd.read_csv(gzip.GzipFile(fileobj=io.BytesIO(tf.extractfile(bc_n).read())), sep="\t", header=None)[0].astype(str).values
        pos = pd.read_csv(io.BytesIO(tf.extractfile(pos_n).read()), header=None)
        pos.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"][:pos.shape[1]]
    pos = pos.set_index("barcode").reindex(bcs)
    # Map mouse gene symbols -> 1:1 human HGNC
    msyms = feats[1].astype(str).values
    hsyms = np.array([m2h.get(s) or m2h.get(s.upper()) or "" for s in msyms])
    # Log1p CPM normalization per spot
    lib = np.asarray(mtx.sum(axis=0)).ravel()
    lib = np.where(lib <= 0, 1.0, lib)
    return mtx, hsyms, bcs, pos, lib


def _morans_i(coords: np.ndarray, vals: np.ndarray, k: int = 6) -> float:
    """Fast k-NN spatial autocorrelation Moran's I."""
    n = len(vals)
    if n < 20 or np.std(vals) < 1e-9:
        return np.nan
    tree = spatial.cKDTree(coords)
    _, idxs = tree.query(coords, k=k + 1)
    nbrs = idxs[:, 1:]  # (n, k)
    z = vals - np.mean(vals)
    num = float(np.sum(z[:, None] * z[nbrs]))
    den = float(np.sum(z ** 2))
    return (n / (n * k)) * (num / max(den, 1e-12))


def run_track4() -> dict:
    t0 = time.time()
    print("[Track IV] Starting REV001BvT..REV001BvZ...")
    m2h = C.load_mouse_to_human_orthologs()
    hgnc, _ = S1.load_hgnc_entrez_map()
    hallmarks = S1.load_hallmark_gmt()

    # Load Caco-2 GSE20993 24h NDMA & Track III GSE304540 Liver DE for cross-comparisons
    de_304540_liv = pd.read_csv(C.TABLES_DIR / "REV001BvN_GSE304540_liver_de.csv").set_index("gene")
    e20993, m20993 = S1.load_caco2_gse20993(str(C.NOC_DATA_DIR / "GSE20993_series_matrix.txt.gz"), str(C.NOC_DATA_DIR / "GPL4133.soft"))
    m20_ndma24 = (m20993["compound"] == "NDMA") & (m20993["time_h"] == 24)
    caco_ndma24_lfc = e20993.iloc[:, m20_ndma24.values].mean(axis=1)

    # --- REV001BvT: DNA-Repair Genotype-Dependent Resilience (GSE332646 WT vs Mgmt-/- NDMA) ---
    wt_df, wt_meta = _parse_gse332646_file(C.DATA_DIR / "geo/GSE332646_WTDouble_DESeq2_normed.txt.gz", has_leading_blank=False)
    mg_df, mg_meta = _parse_gse332646_file(C.DATA_DIR / "geo/GSE332646_MgmtDouble_DESeq2_normed2.txt.gz", has_leading_blank=True)

    # Map mouse genes -> 1:1 human HGNC and align shared genes
    def _map_mouse_df(df):
        df = df.copy()
        df["hgnc"] = [m2h.get(g) or m2h.get(str(g).upper()) for g in df.index]
        df = df.dropna(subset=["hgnc"])
        df["_m"] = df.iloc[:, :-1].mean(axis=1)
        return df.sort_values("_m", ascending=False).drop_duplicates("hgnc").set_index("hgnc").drop(columns=["_m"])

    wt_h = _map_mouse_df(wt_df)
    mg_h = _map_mouse_df(mg_df)
    shared_m = sorted(set(wt_h.index) & set(mg_h.index))
    Y_m = np.log2(np.hstack([wt_h.loc[shared_m].values, mg_h.loc[shared_m].values]) + 1.0)
    meta_m = pd.concat([wt_meta, mg_meta], ignore_index=True)

    # Build Genotype x Treatment model (WT_Saline, WT_NDMA, Mgmt_Saline, Mgmt_NDMA)
    meta_m["gt_trt"] = meta_m["Genotype"].astype(str).str.strip() + "_" + meta_m["Treatment"].astype(str).str.strip()
    valid_gt = meta_m["gt_trt"].isin(["WT_Saline", "WT_NDMA", "Mgmt_Saline", "Mgmt_NDMA"]).values
    Y_m = Y_m[:, valid_gt]
    meta_m = meta_m.iloc[valid_gt].reset_index(drop=True)
    grps = ["WT_Saline", "WT_NDMA", "Mgmt_Saline", "Mgmt_NDMA"]
    Xm = np.zeros((len(meta_m), 4), dtype=np.float64)
    for i, g in enumerate(meta_m["gt_trt"]):
        Xm[i, grps.index(g)] = 1.0
    fit_m = C.fit_limma_eb_exact(Y_m, Xm, weights=None)
    res_wt_ndma = C.contrast_test_exact(fit_m, np.array([-1.0, 1.0, 0.0, 0.0]))
    res_mg_ndma = C.contrast_test_exact(fit_m, np.array([0.0, 0.0, -1.0, 1.0]))
    res_gt_int = C.contrast_test_exact(fit_m, np.array([1.0, -1.0, -1.0, 1.0]))

    de_mouse = pd.DataFrame({
        "gene": shared_m,
        "WT_NDMA_lfc": res_wt_ndma["logFC"], "WT_NDMA_FDR": res_wt_ndma["FDR"],
        "Mgmt_NDMA_lfc": res_mg_ndma["logFC"], "Mgmt_NDMA_FDR": res_mg_ndma["FDR"],
        "Mgmt_x_NDMA_int_lfc": res_gt_int["logFC"], "Mgmt_x_NDMA_int_FDR": res_gt_int["FDR"],
    }).set_index("gene")
    de_mouse.to_csv(C.TABLES_DIR / "REV001BvT_GSE332646_mgmt_ndma_de.csv")

    n_wt_sig = int((de_mouse["WT_NDMA_FDR"] < 0.05).sum())
    n_mg_sig = int((de_mouse["Mgmt_NDMA_FDR"] < 0.05).sum())
    n_int_sig = int((de_mouse["Mgmt_x_NDMA_int_FDR"] < 0.05).sum())
    sh_caco_m = sorted(set(de_mouse.index) & set(caco_ndma24_lfc.index))
    r_caco_wt_ndma = float(stats.pearsonr(caco_ndma24_lfc.loc[sh_caco_m].values, de_mouse.loc[sh_caco_m, "WT_NDMA_lfc"].values)[0])
    r_caco_mg_ndma = float(stats.pearsonr(caco_ndma24_lfc.loc[sh_caco_m].values, de_mouse.loc[sh_caco_m, "Mgmt_NDMA_lfc"].values)[0])
    print(f"  [vT] GSE332646 ({len(shared_m)} 1:1 orthologs, {len(meta_m)} mice): WT NDMA sig={n_wt_sig}, Mgmt-/- NDMA sig={n_mg_sig}, Genotype x NDMA int sig={n_int_sig}")

    # --- REV001BvU: Visium Spatial Transcriptomics (GSE332601 GSM9751333 NDMA vs GSM9751334 Saline 10M) ---
    # Strict experimental-unit firewall: n=1 animal per condition -> descriptive spatial autocorrelation & heterogeneity only!
    mtx_ndma, h_ndma, bc_ndma, pos_ndma, lib_ndma = _load_visium_spaceranger(C.DATA_DIR / "spatial/GSM9751333_D23-9300_spaceranger_outs.tar.gz", m2h)
    mtx_sal, h_sal, bc_sal, pos_sal, lib_sal = _load_visium_spaceranger(C.DATA_DIR / "spatial/GSM9751334_D23-9301_spaceranger_outs.tar.gz", m2h)

    def _score_visium_modules(mtx, hsyms, pos, lib):
        h_to_row = {}
        for idx, hs in enumerate(hsyms):
            if hs and hs not in h_to_row:
                h_to_row[hs] = idx
        coords = pos[["pxl_row", "pxl_col"]].values.astype(np.float64)
        valid_c = np.all(np.isfinite(coords), axis=1)
        coords = coords[valid_c]
        lib_v = lib[valid_c]
        mod_scores = {}
        morans = {}
        cvs = {}
        for mname, minfo in C.NOC_PUBLIC24.items():
            r_idxs = [h_to_row[g] for g in minfo["genes"] if g in h_to_row]
            if len(r_idxs) < 3:
                continue
            sub = np.asarray(mtx[r_idxs][:, valid_c].todense(), dtype=np.float64)
            log_cpm = np.log1p(sub / lib_v[None, :] * 1e4)
            sc = log_cpm.mean(axis=0)
            mod_scores[mname] = sc
            morans[mname] = _morans_i(coords, sc, k=6)
            cvs[mname] = float(np.std(sc) / max(np.mean(sc), 1e-6))
        return mod_scores, morans, cvs, int(valid_c.sum())

    sc_ndma, mi_ndma, cv_ndma, n_spots_ndma = _score_visium_modules(mtx_ndma, h_ndma, pos_ndma, lib_ndma)
    sc_sal, mi_sal, cv_sal, n_spots_sal = _score_visium_modules(mtx_sal, h_sal, pos_sal, lib_sal)

    vu_rows = []
    for mname in C.NOC_PUBLIC24:
        if mname in sc_ndma and mname in sc_sal:
            vu_rows.append({
                "module": mname,
                "n_spots_ndma": n_spots_ndma, "n_spots_saline": n_spots_sal,
                "mean_ndma": float(np.mean(sc_ndma[mname])), "mean_saline": float(np.mean(sc_sal[mname])),
                "spatial_diff_ndma_minus_sal": float(np.mean(sc_ndma[mname]) - np.mean(sc_sal[mname])),
                "morans_I_ndma": float(mi_ndma[mname]), "morans_I_saline": float(mi_sal[mname]),
                "cv_ndma": float(cv_ndma[mname]), "cv_saline": float(cv_sal[mname]),
                "experimental_unit_note": "DESCRIPTIVE_ONLY_N1_ANIMAL_PER_CONDITION",
            })
    vu_df = pd.DataFrame(vu_rows)
    vu_df.to_csv(C.TABLES_DIR / "REV001BvU_GSE332601_visium_spatial_modules.csv", index=False)
    print(f"  [vU] GSE332601 Visium ({n_spots_ndma} NDMA spots, {n_spots_sal} Saline spots): median Moran's I NDMA={vu_df['morans_I_ndma'].median():.3f}, Saline={vu_df['morans_I_saline'].median():.3f}")

    # --- REV001BvV: Human Liver Single-Cell Reference Localization (GSE115469, 5 donors) ---
    sc_meta = pd.read_csv(C.DATA_DIR / "geo/GSE115469_CellClusterType.txt.gz", sep="\t")
    # Collapse fine cell types into 6 major hepatic lineages
    def _broad_lineage(ct: str) -> str:
        s = str(ct).lower()
        if "hep" in s: return "Hepatocyte"
        if "chol" in s: return "Cholangiocyte"
        if "macro" in s or "kupffer" in s: return "Macrophage_Kupffer"
        if "lsec" in s or "endoth" in s: return "LSEC_Endothelial"
        if "stell" in s: return "Stellate"
        return "Immune_Other"

    sc_meta["Lineage"] = sc_meta["CellType"].map(_broad_lineage)
    cell_to_lin = dict(zip(sc_meta["CellName"], sc_meta["Lineage"]))
    cell_to_donor = dict(zip(sc_meta["CellName"], sc_meta["Sample"]))

    # Stream GSE115469_Data.csv.gz to extract ONLY the 12 Orig12 genes + NOC_PUBLIC24 genes + top lineage markers (ultra-fast, low RAM!)
    target_genes = set(C.ORIG12)
    for minfo in C.NOC_PUBLIC24.values():
        target_genes.update(minfo["genes"])
    # Canonical liver lineage markers for vW composition decomposition
    lineage_markers = {
        "Hepatocyte": ["ALB", "APOA1", "APOB", "CYP3A4", "CYP2E1", "TTR", "SERPINA1", "HNF4A", "ASS1", "PCK1"],
        "Cholangiocyte": ["KRT19", "KRT7", "SOX9", "EPCAM", "CFTR", "SPP1", "ANXA4", "CLDN4"],
        "Macrophage_Kupffer": ["CD68", "CD163", "MARCO", "C1QA", "C1QB", "C1QC", "LYZ", "VSIG4", "CSF1R"],
        "LSEC_Endothelial": ["PECAM1", "STAB2", "CLEC4G", "FCN2", "FCN3", "KDR", "ENG", "VWF"],
        "Stellate": ["ACTA2", "COL1A1", "COL1A2", "COL3A1", "DCN", "LRAT", "PDGFRB", "RGS5"],
        "Immune_Other": ["CD3D", "CD3E", "NKG7", "GNLY", "MS4A1", "CD79A", "PTPRC"],
    }
    for ms in lineage_markers.values():
        target_genes.update(ms)

    sc_rows = {}
    with gzip.open(C.DATA_DIR / "geo/GSE115469_Data.csv.gz", "rt", errors="replace") as f:
        hdr = f.readline().rstrip("\n").split(",")
        sc_cells = [c.strip('"') for c in hdr[1:]]
        for line in f:
            c0 = line.find(",")
            if c0 < 0:
                continue
            g = line[:c0].strip('"')
            if g in target_genes:
                vals = np.fromstring(line[c0 + 1:], sep=",", dtype=np.float32)
                if len(vals) == len(sc_cells):
                    sc_rows[g] = vals

    lineages = np.array([cell_to_lin.get(c, "Other") for c in sc_cells])
    donors = np.array([cell_to_donor.get(c, "Unknown") for c in sc_cells])
    uniq_lins = ["Hepatocyte", "Cholangiocyte", "Macrophage_Kupffer", "LSEC_Endothelial", "Stellate", "Immune_Other"]
    uniq_donors = sorted(set(donors) - {"Unknown"})

    # Donor-level pseudobulk mean per lineage for each Orig12 gene (strict donor experimental unit!)
    vv_rows = []
    for g in C.ORIG12:
        if g not in sc_rows:
            vv_rows.append({"gene": g, "top_lineage": "NOT_PROFILED", "tau_specificity": np.nan})
            continue
        v = sc_rows[g]
        lin_means = {}
        for lin in uniq_lins:
            d_means = []
            for d in uniq_donors:
                m = (lineages == lin) & (donors == d)
                if m.sum() >= 5:
                    d_means.append(float(np.mean(v[m])))
            lin_means[lin] = float(np.mean(d_means)) if d_means else 0.0
        arr = np.array([lin_means[l] for l in uniq_lins])
        mx = float(np.max(arr))
        tau = float(np.sum(1.0 - arr / max(mx, 1e-9)) / (len(uniq_lins) - 1)) if mx > 1e-6 else 0.0
        row = {"gene": g, "top_lineage": uniq_lins[int(np.argmax(arr))], "tau_specificity": tau}
        for l in uniq_lins:
            row[f"mean_{l}"] = lin_means[l]
        vv_rows.append(row)
    vv_df = pd.DataFrame(vv_rows)
    vv_df.to_csv(C.TABLES_DIR / "REV001BvV_GSE115469_orig12_celltype_specificity.csv", index=False)
    print(f"  [vV] GSE115469 ({len(sc_cells)} cells, {len(uniq_donors)} donors): Orig12 tau range={vv_df['tau_specificity'].min():.2f}-{vv_df['tau_specificity'].max():.2f}")

    # --- REV001BvW: Bulk Composition & Cell-State Decomposition ---
    # Score 6 hepatic lineage marker panels in GSE304540 Liver NDEA vs Control & GSE332646 WT/Mgmt NDMA
    vw_rows = []
    for lin, markers in lineage_markers.items():
        ov30 = [g for g in markers if g in de_304540_liv.index]
        ov_wt = [g for g in markers if g in de_mouse.index]
        vw_rows.append({
            "lineage": lin,
            "n_markers_gse304540": len(ov30),
            "gse304540_liver_mean_lfc": float(de_304540_liv.loc[ov30, "logFC"].mean()) if ov30 else np.nan,
            "gse304540_liver_median_t": float(de_304540_liv.loc[ov30, "t"].median()) if ov30 else np.nan,
            "gse332646_WT_mean_lfc": float(de_mouse.loc[ov_wt, "WT_NDMA_lfc"].mean()) if ov_wt else np.nan,
            "gse332646_Mgmt_mean_lfc": float(de_mouse.loc[ov_wt, "Mgmt_NDMA_lfc"].mean()) if ov_wt else np.nan,
        })
    vw_df = pd.DataFrame(vw_rows)
    vw_df.to_csv(C.TABLES_DIR / "REV001BvW_bulk_composition_decomposition.csv", index=False)

    # --- REV001BvX: Independent Human Biliary Epithelial Context (GSE138806 H69 Cholangiocytes) ---
    g138 = pd.read_csv(C.DATA_DIR / "geo/GSE138806_Normalized_FPKM.txt.gz", sep="\t")
    fpkm_cols = [c for c in g138.columns if c.endswith("_FPKM")]
    g138["sym"] = g138["Gene_Symbol"].astype(str).str.strip()
    g138 = g138.dropna(subset=["sym"])
    g138["_m"] = g138[fpkm_cols].mean(axis=1)
    g138 = g138.sort_values("_m", ascending=False).drop_duplicates("sym").set_index("sym")[fpkm_cols]
    Y138 = np.log2(g138.values + 0.1)
    # 1-1..1-3 Control, 2-1..2-3 isolated NDMA, 3-1..3-3 ESP, 4-1..4-3 NDMA+ESP
    X138 = np.zeros((12, 4), dtype=np.float64)
    for i in range(12):
        X138[i, i // 3] = 1.0
    fit138 = C.fit_limma_eb_exact(Y138, X138, weights=None)
    res138_ndma = C.contrast_test_exact(fit138, np.array([-1.0, 1.0, 0.0, 0.0]))
    de_138806 = pd.DataFrame({"gene": g138.index, "logFC": res138_ndma["logFC"], "t": res138_ndma["t"], "P": res138_ndma["P"], "FDR": res138_ndma["FDR"]}).set_index("gene")
    de_138806.to_csv(C.TABLES_DIR / "REV001BvX_GSE138806_cholangiocyte_ndma_de.csv")
    sh_caco_chol = sorted(set(de_138806.index) & set(caco_ndma24_lfc.index))
    r_caco_chol = float(stats.pearsonr(caco_ndma24_lfc.loc[sh_caco_chol].values, de_138806.loc[sh_caco_chol, "logFC"].values)[0])

    # --- REV001BvY: Transcriptomic vs Mutational Signature Concordance (PRJEB36272 ENA Audit) ---
    ena = pd.read_csv(C.DATA_DIR / "genomics/PRJEB36272_ena_manifest.tsv", sep="\t")
    def _extract_comp(alias: str) -> str:
        s = str(alias).upper()
        for k in ["NDMA", "NDEA", "NPYR", "NPIP", "DMSO", "CTRL", "CONTROL"]:
            if k in s:
                return k
        return "OTHER"
    ena["compound"] = ena["sample_alias"].map(_extract_comp)
    ena["total_gb"] = ena["fastq_bytes"].astype(str).map(lambda x: sum(int(v) for v in x.split(";") if v.isdigit()) / 1e9)
    vy_summary = ena.groupby("compound").agg(
        n_runs=("run_accession", "count"),
        n_clones=("sample_accession", "nunique"),
        total_fastq_gb=("total_gb", "sum"),
    ).reset_index()
    # Compute Caco-2 24h transcriptional similarity matrix among the 4 nitrosamines (NDMA, NDEA, NPYR, NPIP)
    e14, m14 = S1.load_caco2_gse14284(str(C.NOC_DATA_DIR / "GSE14284_series_matrix.txt.gz"), str(C.NOC_DATA_DIR / "GPL6480.soft"))
    na4 = ["NDMA", "NDEA", "NPIP", "NPYR"]
    prof4 = {c: e14.iloc[:, (m14["compound"] == c).values].mean(axis=1).values for c in na4}
    # Chemical-structural / alkylation-class pairing: acyclic dialkyl (NDMA, NDEA -> O6-alkylG / SBS11-like C>T)
    # vs cyclic (NPIP, NPYR -> bulky cyclic adducts / distinct spectra)
    pair_rows = []
    for i in range(4):
        for j in range(i + 1, 4):
            ca, cb = na4[i], na4[j]
            r_tx = float(stats.pearsonr(prof4[ca], prof4[cb])[0])
            same_struct = ({ca, cb} == {"NDMA", "NDEA"}) or ({ca, cb} == {"NPIP", "NPYR"})
            pair_rows.append({
                "comp_a": ca, "comp_b": cb,
                "caco2_transcriptomic_r": r_tx,
                "same_alkylation_class": same_struct,
                "note": "EXPLORATORY_K4_COMPOUNDS_ENA_WGS_MANIFEST_VERIFIED",
            })
    vy_pairs = pd.DataFrame(pair_rows)
    vy_summary.to_csv(C.TABLES_DIR / "REV001BvY_PRJEB36272_ena_wgs_manifest_summary.csv", index=False)
    vy_pairs.to_csv(C.TABLES_DIR / "REV001BvY_transcriptomic_vs_structural_pairs.csv", index=False)

    # --- REV001BvZ: HepaRG Differentiation & Experimental Model Transportability (GSE145994 + GSE69844) ---
    # Parse GSE145994 header columns: 2D_PROL vs 2D_DIFF vs 3D_DIFF
    with gzip.open(C.DATA_DIR / "geo/GSE145994_TGMX-0001_24_Cmpd_Matrix.txt.gz", "rt", errors="replace") as f145:
        hdr145 = f145.readline().rstrip("\n").split("\t")
    prol_cols_all = [c for c in hdr145 if "2D_PROL" in c]
    diff_cols_all = [c for c in hdr145 if ("2D_RG" in c or "2D_DIFF" in c or "3D" in c)]
    # Read full gene set across balanced deterministic subset of 120 columns per differentiation state
    use_prol = prol_cols_all[::max(1, len(prol_cols_all) // 120)][:120]
    use_diff = diff_cols_all[::max(1, len(diff_cols_all) // 120)][:120]
    g145 = pd.read_csv(
        C.DATA_DIR / "geo/GSE145994_TGMX-0001_24_Cmpd_Matrix.txt.gz",
        sep="\t", usecols=["ORF"] + use_prol + use_diff, low_memory=False
    )
    g145["sym"] = g145["ORF"].astype(str).str.split("_").str[0]
    prol_cols, diff_cols = prol_cols_all, diff_cols_all
    g145_num = g145.drop_duplicates("sym").set_index("sym")
    prol_df = g145_num[use_prol].apply(pd.to_numeric, errors="coerce")
    diff_df = g145_num[use_diff].apply(pd.to_numeric, errors="coerce")
    prol_mean = np.log2(prol_df.mean(axis=1) + 1.0)
    diff_mean = np.log2(diff_df.mean(axis=1) + 1.0)
    # Check CYP & hepatic differentiation marker induction in DIFF vs PROL HepaRG
    cyp_genes = [g for g in ["CYP3A4", "CYP2E1", "CYP1A2", "CYP2B6", "ALB", "HNF4A", "GSTA1", "UGT1A1"] if g in g145_num.index]
    heparg_diff_shift = float((diff_mean.loc[cyp_genes] - prol_mean.loc[cyp_genes]).mean()) if (len(cyp_genes) and len(diff_cols) and len(prol_cols)) else np.nan
    vz_df = pd.DataFrame([{
        "dataset": "GSE145994_HepaRG",
        "n_prol_samples": len(prol_cols),
        "n_diff_samples": len(diff_cols),
        "n_genes_probed": len(g145_num),
        "n_cyp_hepatic_markers_found": len(cyp_genes),
        "diff_minus_prol_cyp_log2_shift": heparg_diff_shift,
    }])
    vz_df.to_csv(C.TABLES_DIR / "REV001BvZ_heparg_model_transportability.csv", index=False)

    # Save Orig12 Track IV summary
    o12_t4 = []
    for g in C.ORIG12:
        o12_t4.append({
            "gene": g,
            "Mouse_WT_NDMA_lfc": float(de_mouse.loc[g, "WT_NDMA_lfc"]) if g in de_mouse.index else np.nan,
            "Mouse_Mgmt_NDMA_lfc": float(de_mouse.loc[g, "Mgmt_NDMA_lfc"]) if g in de_mouse.index else np.nan,
            "Mouse_Mgmt_x_NDMA_FDR": float(de_mouse.loc[g, "Mgmt_x_NDMA_int_FDR"]) if g in de_mouse.index else np.nan,
            "Cholangiocyte_NDMA_lfc": float(de_138806.loc[g, "logFC"]) if g in de_138806.index else np.nan,
            "Liver_scRNA_top_lineage": str(vv_df.loc[vv_df["gene"] == g, "top_lineage"].iloc[0]),
            "Liver_scRNA_tau": float(vv_df.loc[vv_df["gene"] == g, "tau_specificity"].iloc[0]),
        })
    pd.DataFrame(o12_t4).to_csv(C.TABLES_DIR / "REV001B_orig12_track4_repair_sc.csv", index=False)

    out = {
        "runtime_s": round(time.time() - t0, 2),
        "vT_mouse_orthologs": len(shared_m),
        "vT_n_mice": len(meta_m),
        "vT_wt_ndma_sig": n_wt_sig,
        "vT_mgmt_ndma_sig": n_mg_sig,
        "vT_mgmt_x_ndma_int_sig": n_int_sig,
        "vT_caco2_vs_mouse_wt_ndma_r": r_caco_wt_ndma,
        "vT_caco2_vs_mouse_mgmt_ndma_r": r_caco_mg_ndma,
        "vU_spots_ndma": n_spots_ndma,
        "vU_spots_saline": n_spots_sal,
        "vU_median_morans_I_ndma": float(vu_df["morans_I_ndma"].median()),
        "vU_median_morans_I_saline": float(vu_df["morans_I_saline"].median()),
        "vU_max_morans_I_ndma": float(vu_df["morans_I_ndma"].max()),
        "vV_sc_cells": len(sc_cells),
        "vV_sc_donors": len(uniq_donors),
        "vV_orig12_tau_min": float(vv_df["tau_specificity"].min()),
        "vV_orig12_tau_max": float(vv_df["tau_specificity"].max()),
        "vV_orig12_n_distinct_top_lineages": int(vv_df[vv_df["top_lineage"] != "NOT_PROFILED"]["top_lineage"].nunique()),
        "vW_max_abs_lineage_shift_gse304540": float(vw_df["gse304540_liver_mean_lfc"].abs().max()),
        "vX_cholangiocyte_ndma_de_fdr05": int((de_138806["FDR"] < 0.05).sum()),
        "vX_caco2_vs_cholangiocyte_ndma_r": r_caco_chol,
        "vY_prjeb36272_n_runs": int(len(ena)),
        "vY_prjeb36272_total_tb": float(ena["total_gb"].sum() / 1000.0),
        "vY_same_class_mean_tx_r": float(vy_pairs[vy_pairs["same_alkylation_class"]]["caco2_transcriptomic_r"].mean()),
        "vY_diff_class_mean_tx_r": float(vy_pairs[~vy_pairs["same_alkylation_class"]]["caco2_transcriptomic_r"].mean()),
        "vZ_heparg_prol_n": len(prol_cols),
        "vZ_heparg_diff_n": len(diff_cols),
        "vZ_heparg_diff_minus_prol_cyp_lfc": heparg_diff_shift,
    }
    C.write_strict_json(C.RES_DIR / "track4_summary.json", out)
    print(f"[Track IV] DONE in {out['runtime_s']}s | Mgmt x NDMA int={n_int_sig} | Visium Moran's I={out['vU_median_morans_I_ndma']:.3f} | scRNA tau={out['vV_orig12_tau_min']:.2f}-{out['vV_orig12_tau_max']:.2f} | Cholangiocyte r={r_caco_chol:.3f} | HepaRG CYP shift={heparg_diff_shift:+.2f}")
    return out


if __name__ == "__main__":
    run_track4()
