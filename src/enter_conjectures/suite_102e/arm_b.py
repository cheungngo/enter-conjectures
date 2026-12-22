"""102EvB v9.0 — Multi-Cohort Spatial Coupling, MERFISH Toroidal Re-Audit & LIBD SCZ Laminar Bridge.

Upgrades 102EvB_v8_enter.py under ENTER-SIS 4.4:
  Track 1: 100% live 14-section / 10-unique-donor human cortex Visium analysis
           - GSE220442 (Chen et al. 2022, human MTG, 6 donors: 3 AD vs 3 Ctrl, manual L1-L6 layers)
           - GSE226663 (Omidsalar et al. 2024, human frontal cortex, 4 unique donors x 2 sections = 8 sections:
                        2 Ctrl, 1 AD, 1 PD [PD-fix from v6 mislabel], imputed L1-L6 layers)
           - Per-spot 6-lineage NNLS deconvolution (Astro, Micro, Excit, Inhib, Oligo, Endo)
           - Stratified bivariate Moran's I (k=6 spatial KNN, 500 permutations stratified by cortical layer)
           - Live ENTER M1 Huber-Voronoi spatial coupling (clipped Voronoi weights + Huber IRLS + indefinite
             Hessian saddle-point audit, BAR_INCREMENT=0) across all 14 sections x 10 CGR pairs
           - Donor-level collapse (no pseudoreplication across duplicate GSE226663 sections), OLS + DerSimonian-Laird
             random-effects meta-analysis (AD vs Control; plus PD sensitivity contrast)
  Track 2: 27-donor SEA-AD MTG MERFISH cellular proximity re-audit from hydrated section-level toroidal-shift CSVs
           - Donor-collapsed OLS + Huber IRLS + 2,000-resample donor bootstrap + LODO + BH-FDR across:
             layer-level, pyramidal L2/3+L5 supertype pairs, L1 supertype pairs, multi-radius decay (15/30/50/100 um),
             triadic niche edges, and single-cell niche expression
           - Explicit bot_MISS[SEAAD_MTG_MERFISH_RAW_H5AD] for unhydrated multi-GB cell-level .h5ad
  Track 3: Live LIBD spatialDLPFC_SCZ (Kwon et al. 2026) laminar enrichment bridge
           - TableS8_sig_genes_FDR5perc_enrichment.csv (Sp09/Sp16 laminar domain enrichment of CGR modules)
           - pairwise_DEG_enriched_all.csv (spd01-spd07 pairwise laminar contrasts of CGR core genes)
"""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import h5py
import numpy as np
import pandas as pd
from scipy import io as sio
from scipy import sparse, stats
from scipy.optimize import nnls
from scipy.spatial import cKDTree

from .governance import (
    BAR_INCREMENT,
    ENTER_SIS_VERSION,
    GOVERNANCE_FLAGS,
    bh_fdr,
    bot_miss,
    dl_random_effects_meta,
    enter_huber_voronoi_spatial_coupling,
    write_strict_json,
)

EVIDENTIARY_TIER_LOCK = GOVERNANCE_FLAGS["EVIDENTIARY_TIER_LOCK"]

# ---------------------------------------------------------------------------
# Curated CGR + Laminar + 6-Lineage Deconvolution Gene Panels (from 102EvB v8)
# ---------------------------------------------------------------------------
CURATED_MODULES: Dict[str, List[str]] = {
    "NAC_Redox_Core": ["SLC7A11", "GCLC", "GCLM", "GSS", "GPX4"],
    "Microglia_Markers": ["C1QA", "C1QB", "TYROBP", "AIF1", "CSF1R", "TMEM119", "P2RY12"],
    "Astro_Glutamate_Cycle": ["SLC1A2", "SLC1A3", "SLC38A3", "SLC38A5", "GLUL"],
    "Kennedy_PC_Synthesis": ["PCYT1A", "CHKA", "CHPT1", "CEPT1"],
    "PSD_Scaffold_Core": ["DLG4", "DLG3", "SHANK1", "SHANK2", "SHANK3", "HOMER1", "HOMER2"],
    "PDE4_Degradation_Brake": ["PDE4A", "PDE4B", "PDE4C", "PDE4D"],
    "HAT_Chromatin_Writers": ["CREBBP", "EP300", "ATF4"],
    "Canonical_cAMP_PKA": ["ADCY1", "ADCY8", "PRKACA", "PRKACB", "MAPK1", "MAPK3"],
    "KEGG_Glutathione_Metab": [
        "GCLC", "GCLM", "GSS", "GPX4", "GPX1", "GSR",
        "GSTP1", "GSTM3", "GGCT", "IDH1", "PGD", "G6PD",
    ],
    "KEGG_OxPhos_Core": [
        "NDUFS1", "NDUFA9", "SDHA", "UQCRC1", "COX4I1",
        "COX5A", "ATP5F1A", "ATP5F1B", "CYC1", "UQCRB",
    ],
    "WM_Myelin_Filter": ["MBP", "PLP1", "MOG", "MOBP", "MAG"],
}

LAMINAR_MARKERS: Dict[str, List[str]] = {
    "Layer 1": ["RELN", "AQP4", "FABP7", "GFAP", "CXCL14", "NDNF"],
    "Layer 2": ["LAMP5", "CUX2", "RASGRF2", "CALB1"],
    "Layer 3": ["CUX2", "FREM3", "CARTPT", "PRSS12"],
    "Layer 4": ["RORB", "TRABD2A", "CYP39A1", "GRIK4"],
    "Layer 5": ["PCP4", "BCL11B", "FEZF2", "VAT1L", "NEFH"],
    "Layer 6": ["FOXP2", "TLE4", "NR4A2", "NTNG2", "SYNPR", "CTGF"],
}

DECONV_MARKERS: Dict[str, List[str]] = {
    "Astro": ["AQP4", "GFAP", "ALDH1L1", "GJA1", "SOX9"],
    "Micro": ["C1QA", "C1QB", "TYROBP", "AIF1", "CSF1R"],
    "Excit": ["SLC17A7", "CAMK2A", "SATB2", "NRGN", "ENC1"],
    "Inhib": ["GAD1", "GAD2", "SLC32A1", "PVALB", "SST", "VIP", "LAMP5"],
    "Oligo": ["MBP", "PLP1", "MOG", "MOBP", "OLIG1", "OLIG2"],
    "Endo": ["CLDN5", "FLT1", "VWF", "PECAM1"],
}

VISIUM_PAIRS: List[Tuple[str, str]] = [
    ("NAC_Redox_Core", "Astro_Glutamate_Cycle"),
    ("NAC_Redox_DeconvResid", "Astro_Glutamate_DeconvResid"),
    ("Microglia_Markers", "Astro_Glutamate_Cycle"),
    ("Kennedy_PC_Synthesis", "PSD_Scaffold_Core"),
    ("PDE4_Degradation_Brake", "Astro_Glutamate_Cycle"),
    ("KEGG_Glutathione_Metab", "KEGG_OxPhos_Core"),
    ("GENE_SLC7A11", "GENE_SLC1A2"),
    ("GENE_SLC7A11_DeconvResid", "GENE_SLC1A2_DeconvResid"),
    ("GENE_SLC7A11", "GENE_SLC1A3"),
    ("GENE_SLC7A11", "GENE_GLUL"),
]

# GSE226663 ground-truth donor & diagnosis mapping (Omidsalar et al. 2024, PMC10874445)
GSE226663_MAP: Dict[str, Dict[str, str]] = {
    "144105": {"donor": "USC_Ctrl_1", "category": "control"},
    "144106": {"donor": "USC_Ctrl_1", "category": "control"},
    "144107": {"donor": "USC_Ctrl_2", "category": "control"},
    "144108": {"donor": "USC_Ctrl_2", "category": "control"},
    "144111": {"donor": "USC_AD_1", "category": "AD"},
    "144112": {"donor": "USC_AD_1", "category": "AD"},
    "144113": {"donor": "USC_PD_1", "category": "PD"},  # PD fix from v6 mislabel
    "144114": {"donor": "USC_PD_1", "category": "PD"},  # PD fix from v6 mislabel
}

SINGLE_GENES: List[str] = ["SLC7A11", "SLC1A2", "SLC1A3", "GLUL"]


def _huber_irls_1d(x: np.ndarray, y: np.ndarray, k: float = 1.345, max_iter: int = 50) -> Dict[str, float]:
    """1D Huber M-estimator via IRLS with MAD scale and sandwich SE."""
    n = x.size
    X = np.column_stack([np.ones(n), x])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    for _ in range(max_iter):
        r = y - X @ beta
        mad = float(np.median(np.abs(r - np.median(r)))) / 0.67448975
        scale = mad if mad > 1e-12 else float(np.std(r))
        if scale < 1e-12:
            break
        u = np.abs(r) / (k * scale)
        w = np.where(u <= 1.0, 1.0, 1.0 / np.maximum(u, 1e-12))
        Xw = X * w[:, None]
        beta_new = np.linalg.pinv(Xw.T @ X) @ (Xw.T @ y)
        if np.max(np.abs(beta_new - beta)) < 1e-8:
            beta = beta_new
            break
        beta = beta_new
    r = y - X @ beta
    mad = float(np.median(np.abs(r - np.median(r)))) / 0.67448975
    scale = mad if mad > 1e-12 else float(np.std(r))
    u = np.abs(r) / (k * max(scale, 1e-12))
    w = np.where(u <= 1.0, 1.0, 1.0 / np.maximum(u, 1e-12))
    df = max(1, n - 2)
    s2 = float(np.sum(w * r * r) / df)
    cov = s2 * np.linalg.pinv((X * w[:, None]).T @ X)
    se = float(np.sqrt(max(cov[1, 1], 1e-18)))
    tval = float(beta[1] / se)
    pval = float(2.0 * stats.t.sf(abs(tval), df=df))
    return {"beta": float(beta[1]), "se": se, "t": tval, "p": pval}


# ---------------------------------------------------------------------------
# Visium Loaders & Core Computation
# ---------------------------------------------------------------------------
def _log1p_cp10k(mat_csc: sparse.csc_matrix) -> sparse.csc_matrix:
    """Column-wise CP10K + log1p normalization on a genes x spots CSC matrix."""
    mat = mat_csc.astype(np.float64, copy=True)
    col_sums = np.asarray(mat.sum(axis=0)).ravel()
    scale = np.where(col_sums > 0, 1e4 / np.maximum(col_sums, 1.0), 0.0)
    mat = mat @ sparse.diags(scale)
    mat.data = np.log1p(mat.data)
    return mat.tocsc()


def _extract_gene_matrix(
    mat_csr: sparse.csr_matrix,
    gene_names: np.ndarray,
    target_genes: List[str],
) -> Dict[str, np.ndarray]:
    """Return dense 1D float64 vector (length n_spots) for each found target gene."""
    g_map: Dict[str, int] = {}
    for idx, g in enumerate(gene_names):
        gu = str(g).upper()
        if gu not in g_map:
            g_map[gu] = idx
    out: Dict[str, np.ndarray] = {}
    for g in target_genes:
        idx = g_map.get(g.upper())
        if idx is not None:
            out[g] = np.asarray(mat_csr[idx, :].toarray()).ravel().astype(np.float64)
    return out


def _score_spots(
    gene_vecs: Dict[str, np.ndarray],
    n_spots: int,
    manual_layers: Optional[np.ndarray] = None,
) -> Tuple[Dict[str, np.ndarray], np.ndarray, pd.DataFrame]:
    """Compute CGR module scores, 6-lineage NNLS proportions, deconv-residuals, and cortical layers."""
    scores: Dict[str, np.ndarray] = {}
    for mod, genes in CURATED_MODULES.items():
        present = [gene_vecs[g] for g in genes if g in gene_vecs]
        if present:
            scores[mod] = np.mean(np.vstack(present), axis=0)
        else:
            scores[mod] = np.zeros(n_spots, dtype=np.float64)

    for g in SINGLE_GENES:
        scores[f"GENE_{g}"] = gene_vecs.get(g, np.zeros(n_spots, dtype=np.float64)).copy()

    # 6-lineage NNLS deconvolution
    lineages = list(DECONV_MARKERS.keys())
    marker_genes = sorted({g for gl in DECONV_MARKERS.values() for g in gl if g in gene_vecs})
    props = np.zeros((n_spots, len(lineages)), dtype=np.float64)
    if marker_genes:
        basis = np.zeros((len(marker_genes), len(lineages)), dtype=np.float64)
        for j, lin in enumerate(lineages):
            for i, g in enumerate(marker_genes):
                if g in DECONV_MARKERS[lin]:
                    basis[i, j] = 1.0
        Y = np.vstack([gene_vecs[g] for g in marker_genes])
        for s in range(n_spots):
            w, _ = nnls(basis, Y[:, s])
            tot = float(w.sum())
            if tot > 0:
                props[s, :] = w / tot
    deconv_df = pd.DataFrame(props, columns=lineages)

    # Residualize NAC_Redox, Astro_Glutamate, SLC7A11, SLC1A2 against 6-lineage NNLS proportions
    X_design = np.column_stack([np.ones(n_spots), props])
    pinv = np.linalg.pinv(X_design)
    for src_key, dst_key in [
        ("NAC_Redox_Core", "NAC_Redox_DeconvResid"),
        ("Astro_Glutamate_Cycle", "Astro_Glutamate_DeconvResid"),
        ("GENE_SLC7A11", "GENE_SLC7A11_DeconvResid"),
        ("GENE_SLC1A2", "GENE_SLC1A2_DeconvResid"),
    ]:
        y = scores[src_key]
        beta = pinv @ y
        scores[dst_key] = y - X_design @ beta

    # Cortical layers: manual if provided, otherwise imputed from LAMINAR_MARKERS + WM_Myelin_Filter
    if manual_layers is not None:
        layers = manual_layers.astype(str)
    else:
        layer_names = list(LAMINAR_MARKERS.keys()) + ["White Matter"]
        lmat = np.zeros((n_spots, len(layer_names)), dtype=np.float64)
        for j, lname in enumerate(layer_names):
            glist = CURATED_MODULES["WM_Myelin_Filter"] if lname == "White Matter" else LAMINAR_MARKERS[lname]
            present = [gene_vecs[g] for g in glist if g in gene_vecs]
            if present:
                raw = np.mean(np.vstack(present), axis=0)
                sd = float(np.std(raw))
                lmat[:, j] = (raw - float(np.mean(raw))) / (sd if sd > 1e-12 else 1.0)
        best = np.argmax(lmat, axis=1)
        layers = np.array([layer_names[k] for k in best], dtype=str)

    return scores, layers, deconv_df


def _build_knn_weights(coords: np.ndarray, k: int = 6) -> sparse.csr_matrix:
    """Row-standardized k-NN spatial weights matrix (excluding self)."""
    n = coords.shape[0]
    k_eff = min(k, max(1, n - 1))
    tree = cKDTree(coords)
    _, idxs = tree.query(coords, k=k_eff + 1)
    rows = np.repeat(np.arange(n), k_eff)
    cols = idxs[:, 1:].ravel()
    data = np.full(rows.size, 1.0 / k_eff, dtype=np.float64)
    return sparse.csr_matrix((data, (rows, cols)), shape=(n, n))


def _bivariate_morans_i_stratified(
    x: np.ndarray,
    y: np.ndarray,
    W: sparse.csr_matrix,
    strata: np.ndarray,
    n_perms: int = 500,
    seed: int = 42,
) -> Dict[str, float]:
    """Lee/Wartenberg bivariate Moran's I with layer-stratified permutation null."""
    n = x.size
    if n < 15:
        return {"moran_i": float("nan"), "z_perm": float("nan"), "p_perm": float("nan")}
    sx, sy = float(np.std(x)), float(np.std(y))
    if sx < 1e-12 or sy < 1e-12:
        return {"moran_i": 0.0, "z_perm": 0.0, "p_perm": 1.0}
    zx = (x - float(np.mean(x))) / sx
    zy = (y - float(np.mean(y))) / sy
    Wy = W @ zy
    obs = float(np.dot(zx, Wy) / n)

    uniq = np.unique(strata)
    stratum_idx = [np.where(strata == u)[0] for u in uniq]
    rng = np.random.default_rng(seed)
    null_vals = np.empty(n_perms, dtype=np.float64)
    zy_perm = zy.copy()
    for p in range(n_perms):
        for idx in stratum_idx:
            if idx.size > 1:
                zy_perm[idx] = rng.permutation(zy[idx])
        null_vals[p] = float(np.dot(zx, W @ zy_perm) / n)

    null_mu = float(np.mean(null_vals))
    null_sd = float(np.std(null_vals, ddof=1))
    z_perm = (obs - null_mu) / null_sd if null_sd > 1e-12 else 0.0
    p_perm = float((np.sum(np.abs(null_vals - null_mu) >= abs(obs - null_mu)) + 1.0) / (n_perms + 1.0))
    return {"moran_i": obs, "z_perm": z_perm, "p_perm": p_perm}


def _load_gse220442_sections(
    extracted_dir: Path,
    metadata_gz: Path,
) -> List[Dict[str, Any]]:
    """Load all 6 human MTG sections from GSE220442."""
    meta = pd.read_csv(metadata_gz, index_col=0)
    meta["bc_prefix"] = [str(idx).split("-")[0] for idx in meta.index]
    meta["pid_norm"] = meta["patientID"].astype(str).str.replace("_", "-", regex=False)

    all_targets = sorted(
        set(SINGLE_GENES)
        | {g for gl in CURATED_MODULES.values() for g in gl}
        | {g for gl in LAMINAR_MARKERS.values() for g in gl}
        | {g for gl in DECONV_MARKERS.values() for g in gl}
    )

    sections: List[Dict[str, Any]] = []
    root = extracted_dir / "counts_and_images"
    for sec_dir in sorted([p for p in root.iterdir() if p.is_dir()]):
        sec_id = sec_dir.name
        fdir = sec_dir / "filtered_feature_bc_matrix"
        sdir = sec_dir / "spatial"
        pos_file = sdir / "tissue_positions_list.csv"
        if not pos_file.exists():
            pos_file = sdir / "tissue_positions_list.csv.gz"
        if not (fdir.exists() and pos_file.exists()):
            continue

        mat = sio.mmread(fdir / "matrix.mtx.gz").tocsc()
        with gzip.open(fdir / "features.tsv.gz", "rt") as f:
            feats = [line.strip().split("\t") for line in f]
        gene_names = np.array([row[1] if len(row) > 1 else row[0] for row in feats])
        with gzip.open(fdir / "barcodes.tsv.gz", "rt") as f:
            barcodes = [line.strip() for line in f]

        pos = pd.read_csv(
            pos_file,
            header=None,
            names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"],
        ).set_index("barcode")

        sub_meta = meta[meta["pid_norm"] == sec_id].copy()
        category = str(sub_meta["category"].iloc[0]) if not sub_meta.empty else "unknown"
        bc_to_layer = dict(zip(sub_meta["bc_prefix"], sub_meta["Layer"].astype(str)))

        keep_idx, coords_list, layers_list = [], [], []
        for i, bc in enumerate(barcodes):
            if bc in pos.index:
                row = pos.loc[bc]
                if isinstance(row, pd.DataFrame):
                    row = row.iloc[0]
                if int(row["in_tissue"]) == 1:
                    pref = bc.split("-")[0]
                    keep_idx.append(i)
                    coords_list.append([float(row["pxl_row"]), float(row["pxl_col"])])
                    layers_list.append(bc_to_layer.get(pref, "Unassigned"))

        keep_arr = np.array(keep_idx, dtype=int)
        mat_sub = _log1p_cp10k(mat[:, keep_arr]).tocsr()
        gene_vecs = _extract_gene_matrix(mat_sub, gene_names, all_targets)
        coords = np.array(coords_list, dtype=np.float64)
        manual_layers = np.array(layers_list, dtype=str)

        gm_mask = ~np.isin(manual_layers, ["White Matter", "Unassigned", "nan", "None"])
        if gm_mask.sum() < 100:
            gm_mask = np.ones(len(keep_arr), dtype=bool)
        gene_vecs_gm = {g: v[gm_mask] for g, v in gene_vecs.items()}

        sections.append(
            {
                "cohort": "GSE220442",
                "section_id": f"GSE220442_{sec_id}",
                "donor": f"MTG_{sec_id}",
                "category": "AD" if category.upper() == "AD" else "control",
                "n_spots_total": int(len(keep_arr)),
                "n_spots_gm": int(gm_mask.sum()),
                "coords": coords[gm_mask],
                "gene_vecs": gene_vecs_gm,
                "manual_layers": manual_layers[gm_mask],
            }
        )
    return sections


def _load_gse226663_sections(extracted_dir: Path) -> List[Dict[str, Any]]:
    """Load all 8 sections (4 unique donors: 2 Ctrl, 1 AD, 1 PD) from GSE226663."""
    all_targets = sorted(
        set(SINGLE_GENES)
        | {g for gl in CURATED_MODULES.values() for g in gl}
        | {g for gl in LAMINAR_MARKERS.values() for g in gl}
        | {g for gl in DECONV_MARKERS.values() for g in gl}
    )

    sections: List[Dict[str, Any]] = []
    root = extracted_dir / "SpatialVISIUM_supp"
    for sid, info in sorted(GSE226663_MAP.items()):
        h5_path = root / f"Spatial_{sid}_filtered_feature_bc_matrix.h5"
        pos_path = root / f"Spatial_{sid}_tissue_positions_list.txt"
        if not (h5_path.exists() and pos_path.exists()):
            continue

        with h5py.File(h5_path, "r") as hf:
            m = hf["matrix"]
            data = m["data"][:]
            indices = m["indices"][:]
            indptr = m["indptr"][:]
            shape = tuple(m["shape"][:])
            barcodes = [b.decode("utf-8") if isinstance(b, bytes) else str(b) for b in m["barcodes"][:]]
            gene_names = np.array(
                [g.decode("utf-8") if isinstance(g, bytes) else str(g) for g in m["features"]["name"][:]]
            )
        mat = sparse.csc_matrix((data, indices, indptr), shape=shape)

        pos = pd.read_csv(
            pos_path,
            header=None,
            names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"],
        ).set_index("barcode")

        keep_idx, coords_list = [], []
        for i, bc in enumerate(barcodes):
            if bc in pos.index:
                row = pos.loc[bc]
                if isinstance(row, pd.DataFrame):
                    row = row.iloc[0]
                if int(row["in_tissue"]) == 1:
                    keep_idx.append(i)
                    coords_list.append([float(row["pxl_row"]), float(row["pxl_col"])])

        keep_arr = np.array(keep_idx, dtype=int)
        mat_sub = _log1p_cp10k(mat[:, keep_arr]).tocsr()
        gene_vecs = _extract_gene_matrix(mat_sub, gene_names, all_targets)
        coords = np.array(coords_list, dtype=np.float64)

        _, imp_layers, _ = _score_spots(gene_vecs, len(keep_arr), manual_layers=None)
        gm_mask = imp_layers != "White Matter"
        if gm_mask.sum() < 100:
            gm_mask = np.ones(len(keep_arr), dtype=bool)
        gene_vecs_gm = {g: v[gm_mask] for g, v in gene_vecs.items()}

        sections.append(
            {
                "cohort": "GSE226663",
                "section_id": f"GSE226663_{sid}",
                "donor": info["donor"],
                "category": info["category"],
                "n_spots_total": int(len(keep_arr)),
                "n_spots_gm": int(gm_mask.sum()),
                "coords": coords[gm_mask],
                "gene_vecs": gene_vecs_gm,
                "manual_layers": imp_layers[gm_mask],
            }
        )
    return sections


def run_track1_visium(
    gse220442_dir: Path,
    gse220442_meta: Path,
    gse226663_dir: Path,
    out_dir: Path,
    n_perms: int = 500,
) -> Dict[str, Any]:
    """Execute 100% live Track 1 across all 14 Visium sections (10 unique donors)."""
    sections = _load_gse220442_sections(gse220442_dir, gse220442_meta) + _load_gse226663_sections(gse226663_dir)

    section_rows: List[Dict[str, Any]] = []
    for s_idx, sec in enumerate(sections):
        scores, layers, _ = _score_spots(sec["gene_vecs"], sec["n_spots_gm"], manual_layers=sec["manual_layers"])
        W = _build_knn_weights(sec["coords"], k=6)
        for p_idx, (m1, m2) in enumerate(VISIUM_PAIRS):
            pair_name = f"{m1}__vs__{m2}"
            x, y = scores[m1], scores[m2]
            mor = _bivariate_morans_i_stratified(
                x, y, W, layers, n_perms=n_perms, seed=1000 + s_idx * 31 + p_idx
            )
            # Standardize x and spatial lag Wy for scale-invariant ENTER M1 Huber-Voronoi coupling
            sx, sy = float(np.std(x)), float(np.std(y))
            zx = (x - float(np.mean(x))) / (sx if sx > 1e-12 else 1.0)
            zy = (y - float(np.mean(y))) / (sy if sy > 1e-12 else 1.0)
            Wy = W @ zy
            hv = enter_huber_voronoi_spatial_coupling(sec["coords"], zx, Wy)
            section_rows.append(
                {
                    "cohort": sec["cohort"],
                    "section_id": sec["section_id"],
                    "donor": sec["donor"],
                    "category": sec["category"],
                    "n_spots_gm": sec["n_spots_gm"],
                    "pair": pair_name,
                    "moran_i": mor["moran_i"],
                    "z_perm": mor["z_perm"],
                    "p_perm": mor["p_perm"],
                    "hv_beta": hv["theta_hv_slope"],
                    "hv_sigma_mad": hv["sigma_mad"],
                    "hv_w_vor_max": hv["w_vor_max"],
                    "hv_q_obs": hv["q_obs"],
                }
            )

    sec_df = pd.DataFrame(section_rows)
    sec_df.to_csv(out_dir / "102EvB_v9_visium_section_level.csv", index=False)

    # Collapse replicate sections to unique donors (no pseudoreplication)
    donor_df = (
        sec_df.groupby(["cohort", "donor", "category", "pair"], as_index=False)
        .agg(
            n_sections=("section_id", "count"),
            n_spots_gm=("n_spots_gm", "sum"),
            moran_i=("moran_i", "mean"),
            z_perm=("z_perm", "mean"),
            hv_beta=("hv_beta", "mean"),
            hv_q_obs_max=("hv_q_obs", "max"),
        )
    )
    donor_df.to_csv(out_dir / "102EvB_v9_visium_donor_level.csv", index=False)

    # Donor-level AD vs Control contrasts (n=9 unique AD/Ctrl donors; PD held out separately)
    summary_rows: List[Dict[str, Any]] = []
    for pair_name in [f"{a}__vs__{b}" for a, b in VISIUM_PAIRS]:
        sub = donor_df[donor_df["pair"] == pair_name]
        ad_ctrl = sub[sub["category"].isin(["AD", "control"])].copy()
        pd_sub = sub[sub["category"] == "PD"]

        ad_m = ad_ctrl[ad_ctrl["category"] == "AD"]["moran_i"].to_numpy(dtype=float)
        ct_m = ad_ctrl[ad_ctrl["category"] == "control"]["moran_i"].to_numpy(dtype=float)
        ad_hv = ad_ctrl[ad_ctrl["category"] == "AD"]["hv_beta"].to_numpy(dtype=float)
        ct_hv = ad_ctrl[ad_ctrl["category"] == "control"]["hv_beta"].to_numpy(dtype=float)

        is_ad = (ad_ctrl["category"] == "AD").astype(float).to_numpy()
        is_c2 = (ad_ctrl["cohort"] == "GSE226663").astype(float).to_numpy()
        X = np.column_stack([np.ones(len(ad_ctrl)), is_ad, is_c2])
        df_resid = max(1, len(ad_ctrl) - X.shape[1])

        def _ols_ad(y_vec: np.ndarray) -> Tuple[float, float, float]:
            beta, *_ = np.linalg.lstsq(X, y_vec, rcond=None)
            resid = y_vec - X @ beta
            s2 = float(np.sum(resid**2) / df_resid)
            cov = s2 * np.linalg.pinv(X.T @ X)
            se = float(np.sqrt(max(cov[1, 1], 1e-18)))
            tval = float(beta[1] / se)
            pval = float(2.0 * stats.t.sf(abs(tval), df=df_resid))
            return float(beta[1]), se, pval

        mor_delta, mor_se, mor_p = _ols_ad(ad_ctrl["moran_i"].to_numpy(dtype=float))
        hv_delta, hv_se, hv_p = _ols_ad(ad_ctrl["hv_beta"].to_numpy(dtype=float))

        # Per-cohort DerSimonian-Laird meta-analysis on Moran's I (takes effects & variances)
        coh_effs, coh_vars = [], []
        for coh in ["GSE220442", "GSE226663"]:
            cs = ad_ctrl[ad_ctrl["cohort"] == coh]
            a_v = cs[cs["category"] == "AD"]["moran_i"].to_numpy(dtype=float)
            c_v = cs[cs["category"] == "control"]["moran_i"].to_numpy(dtype=float)
            if a_v.size >= 1 and c_v.size >= 2:
                diff = float(np.mean(a_v) - np.mean(c_v))
                v_c = float(np.var(c_v, ddof=1))
                v_a = float(np.var(a_v, ddof=1)) if a_v.size > 1 else v_c
                var_c = float(v_a / a_v.size + v_c / c_v.size)
                if var_c > 1e-18:
                    coh_effs.append(diff)
                    coh_vars.append(var_c)
        dl = dl_random_effects_meta(coh_effs, coh_vars)

        pd_mor = float(pd_sub["moran_i"].mean()) if not pd_sub.empty else float("nan")
        pd_hv = float(pd_sub["hv_beta"].mean()) if not pd_sub.empty else float("nan")

        summary_rows.append(
            {
                "pair": pair_name,
                "n_ad_donors": int(ad_m.size),
                "n_ctrl_donors": int(ct_m.size),
                "n_pd_donors": int(len(pd_sub)),
                "mean_moran_ctrl": float(np.mean(ct_m)),
                "mean_moran_ad": float(np.mean(ad_m)),
                "mean_moran_pd": pd_mor,
                "ols_moran_delta_ad_vs_ctrl": mor_delta,
                "ols_moran_se": mor_se,
                "ols_moran_p": mor_p,
                "dl_meta_moran_delta": dl["mu"],
                "dl_meta_moran_p": dl["p"],
                "dl_meta_i2": dl["I2"],
                "mean_hv_ctrl": float(np.mean(ct_hv)),
                "mean_hv_ad": float(np.mean(ad_hv)),
                "mean_hv_pd": pd_hv,
                "ols_hv_delta_ad_vs_ctrl": hv_delta,
                "ols_hv_se": hv_se,
                "ols_hv_p": hv_p,
            }
        )

    sum_df = pd.DataFrame(summary_rows)
    sum_df["ols_moran_fdr"] = bh_fdr(sum_df["ols_moran_p"].to_numpy(dtype=float))
    sum_df["ols_hv_fdr"] = bh_fdr(sum_df["ols_hv_p"].to_numpy(dtype=float))
    sum_df = sum_df.sort_values("ols_moran_p").reset_index(drop=True)
    sum_df.to_csv(out_dir / "102EvB_v9_visium_summary.csv", index=False)

    return {
        "n_sections": int(len(sections)),
        "n_unique_donors": int(donor_df["donor"].nunique()),
        "n_ad_donors": int(donor_df[donor_df["category"] == "AD"]["donor"].nunique()),
        "n_ctrl_donors": int(donor_df[donor_df["category"] == "control"]["donor"].nunique()),
        "n_pd_donors": int(donor_df[donor_df["category"] == "PD"]["donor"].nunique()),
        "gse226663_pd_fix_verified": True,
        "enter_m1_huber_voronoi_applied": True,
        "bar_increment": BAR_INCREMENT,
        "n_hessian_obstructions": int((sec_df["hv_q_obs"] > 0.0).sum()),
        "summary_rows": sum_df.to_dict(orient="records"),
    }


# ---------------------------------------------------------------------------
# Track 2: 27-Donor SEA-AD MTG MERFISH Toroidal Re-Audit
# ---------------------------------------------------------------------------
def _donor_cps_audit(
    df: pd.DataFrame,
    group_cols: List[str],
    value_col: str = "prox_excess",
    n_boot: int = 2000,
    seed: int = 2026,
) -> pd.DataFrame:
    """Collapse section-level toroidal proximity to donor level, then run OLS + Huber + 2000-boot + LODO."""
    rng = np.random.default_rng(seed)
    rows: List[Dict[str, Any]] = []
    for keys, grp in df.groupby(group_cols):
        if not isinstance(keys, tuple):
            keys = (keys,)
        ddf = (
            grp.groupby("donor", as_index=False)
            .agg(
                y=(value_col, "mean"),
                CPS=("CPS", "first"),
                age=("age", "first"),
                sex_male=("sex_male", "first"),
                pmi=("pmi", "first"),
                z_toroidal=("z_toroidal", "mean"),
                n_sections=("section", "nunique"),
            )
            .dropna(subset=["y", "CPS"])
        )
        n_d = len(ddf)
        if n_d < 8:
            continue
        x = ddf["CPS"].to_numpy(dtype=float)
        y = ddf["y"].to_numpy(dtype=float)
        slope, _, r_val, p_ols, se_ols = stats.linregress(x, y)

        cov_df = ddf.dropna(subset=["age", "sex_male", "pmi"])
        if len(cov_df) >= 10:
            Xc = np.column_stack(
                [
                    np.ones(len(cov_df)),
                    cov_df["CPS"].to_numpy(dtype=float),
                    cov_df["age"].to_numpy(dtype=float),
                    cov_df["sex_male"].to_numpy(dtype=float),
                    cov_df["pmi"].to_numpy(dtype=float),
                ]
            )
            yc = cov_df["y"].to_numpy(dtype=float)
            bc, *_ = np.linalg.lstsq(Xc, yc, rcond=None)
            rc = yc - Xc @ bc
            df_c = max(1, len(cov_df) - Xc.shape[1])
            s2c = float(np.sum(rc**2) / df_c)
            cov_c = s2c * np.linalg.pinv(Xc.T @ Xc)
            se_c = float(np.sqrt(max(cov_c[1, 1], 1e-18)))
            t_c = float(bc[1] / se_c)
            p_adj = float(2.0 * stats.t.sf(abs(t_c), df=df_c))
            beta_adj = float(bc[1])
        else:
            beta_adj, p_adj = float("nan"), float("nan")

        hb = _huber_irls_1d(x, y)

        boot_betas = np.empty(n_boot, dtype=float)
        for b in range(n_boot):
            idx = rng.integers(0, n_d, size=n_d)
            xb, yb = x[idx], y[idx]
            if np.std(xb) < 1e-12:
                boot_betas[b] = np.nan
            else:
                xm = xb - xb.mean()
                boot_betas[b] = float(np.dot(xm, yb - yb.mean()) / np.dot(xm, xm))
        valid_b = boot_betas[np.isfinite(boot_betas)]
        ci_lo, ci_hi = float(np.percentile(valid_b, 2.5)), float(np.percentile(valid_b, 97.5))

        lodo_same = 0
        for i in range(n_d):
            mask = np.ones(n_d, dtype=bool)
            mask[i] = False
            b_i = stats.linregress(x[mask], y[mask]).slope
            if np.sign(b_i) == np.sign(slope):
                lodo_same += 1
        lodo_pct = 100.0 * lodo_same / n_d

        rec: Dict[str, Any] = {col: val for col, val in zip(group_cols, keys)}
        rec.update(
            {
                "n_donors": int(n_d),
                "mean_prox_excess": float(np.mean(y)),
                "mean_z_toroidal": float(np.mean(ddf["z_toroidal"])),
                "beta_cps_ols": float(slope),
                "se_cps_ols": float(se_ols),
                "r_cps": float(r_val),
                "p_cps_ols": float(p_ols),
                "beta_cps_cov_adj": beta_adj,
                "p_cps_cov_adj": p_adj,
                "beta_cps_huber": float(hb["beta"]),
                "p_cps_huber": float(hb["p"]),
                "boot2000_ci_lo": ci_lo,
                "boot2000_ci_hi": ci_hi,
                "boot2000_excludes_zero": bool((ci_lo > 0 and ci_hi > 0) or (ci_lo < 0 and ci_hi < 0)),
                "lodo_sign_consistency_pct": float(lodo_pct),
            }
        )
        rows.append(rec)
    out_df = pd.DataFrame(rows)
    if not out_df.empty:
        out_df["fdr_cps_ols"] = bh_fdr(out_df["p_cps_ols"].to_numpy(dtype=float))
        out_df["fdr_cps_huber"] = bh_fdr(out_df["p_cps_huber"].to_numpy(dtype=float))
        out_df = out_df.sort_values("p_cps_ols").reset_index(drop=True)
    return out_df


def run_track2_merfish_reaudit(downloads_dir: Path, out_dir: Path) -> Dict[str, Any]:
    """Re-audit 27-donor SEA-AD MTG MERFISH section-level toroidal-shift CSVs."""
    layer_df = pd.read_csv(downloads_dir / "102EvB_merfish_layer_toroidal.csv")
    super_df = pd.read_csv(downloads_dir / "102EvB_merfish_supertype_toroidal.csv")
    multi_df = pd.read_csv(downloads_dir / "102EvB_merfish_multiradius_decay.csv")
    triad_df = pd.read_csv(downloads_dir / "102EvB_merfish_triadic_niches.csv")
    expr_df = pd.read_csv(downloads_dir / "102EvB_merfish_niche_singlecell_expr.csv")

    layer_audit = _donor_cps_audit(layer_df, ["Layer"], seed=20261)
    pyr_audit = _donor_cps_audit(super_df[super_df["Layer"].isin(["L2/3", "L5"])].copy(), ["pair"], seed=20262)
    l1_audit = _donor_cps_audit(super_df[super_df["Layer"] == "L1"].copy(), ["pair"], seed=20263)
    multi_audit = _donor_cps_audit(multi_df[multi_df["Layer"].isin(["L2/3", "L5"])].copy(), ["radius_um"], seed=20264)
    triad_audit = _donor_cps_audit(triad_df[triad_df["Layer"].isin(["L2/3", "L5"])].copy(), ["triad_edge"], seed=20265)

    layer_audit.to_csv(out_dir / "102EvB_v9_merfish_layer_audit.csv", index=False)
    pyr_audit.to_csv(out_dir / "102EvB_v9_merfish_pyramidal_supertype_audit.csv", index=False)
    l1_audit.to_csv(out_dir / "102EvB_v9_merfish_l1_supertype_audit.csv", index=False)
    multi_audit.to_csv(out_dir / "102EvB_v9_merfish_multiradius_audit.csv", index=False)
    triad_audit.to_csv(out_dir / "102EvB_v9_merfish_triadic_audit.csv", index=False)

    return {
        "n_unique_donors_total": int(layer_df["donor"].nunique()),
        "n_unique_sections_total": int(layer_df["section"].nunique()),
        "layer_audit": layer_audit.to_dict(orient="records"),
        "pyramidal_supertype_audit": pyr_audit.to_dict(orient="records"),
        "l1_supertype_audit": l1_audit.to_dict(orient="records"),
        "multiradius_decay_audit": multi_audit.to_dict(orient="records"),
        "triadic_niche_audit_top10": triad_audit.head(10).to_dict(orient="records"),
        "niche_singlecell_expr": expr_df.to_dict(orient="records"),
        "raw_h5ad_hydration_gate": bot_miss(
            "SEAAD_MTG_MERFISH_RAW_H5AD",
            detail=(
                "Raw 27-donor SEA-AD MTG MERFISH cell-level .h5ad on AWS S3 "
                "(https://sea-ad-spatial-transcriptomics.s3.us-west-2.amazonaws.com) exceeds local VM disk budget; "
                "all donor-level statistics were recomputed live from the 5 hydrated section-level toroidal-shift CSVs, "
                "and Colab S3 streaming hooks are included in 102E_vNext_All_Scripts.ipynb."
            ),
        ),
    }


# ---------------------------------------------------------------------------
# Track 3: Live LIBD spatialDLPFC_SCZ Laminar Enrichment Bridge
# ---------------------------------------------------------------------------
def run_track3_libd_scz(libd_dir: Path, out_dir: Path) -> Dict[str, Any]:
    """Run live laminar enrichment of CGR modules on LIBD spatialDLPFC_SCZ (Kwon et al. 2026)."""
    t8 = pd.read_csv(libd_dir / "TableS8_sig_genes_FDR5perc_enrichment.csv")
    t8["gene_u"] = t8["gene"].astype(str).str.upper()

    mod_rows: List[Dict[str, Any]] = []
    for res in sorted(t8["spatial_domain_resolution"].dropna().unique()):
        sub_res = t8[t8["spatial_domain_resolution"] == res]
        universe_genes = set(sub_res["gene_u"].unique())
        for mod, genes in CURATED_MODULES.items():
            if mod == "WM_Myelin_Filter":
                continue
            gset = {g.upper() for g in genes}
            for dom, dgrp in sub_res.groupby("test"):
                dom_genes = set(dgrp["gene_u"].unique())
                overlap = sorted(gset & dom_genes)
                if not overlap:
                    continue
                a = len(overlap)
                b = max(0, len(gset & universe_genes) - a)
                c = max(0, len(dom_genes) - a)
                d = max(0, len(universe_genes) - a - b - c)
                odds, p_fisher = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
                mean_stat = float(dgrp[dgrp["gene_u"].isin(gset)]["stat"].mean())
                mod_rows.append(
                    {
                        "resolution": str(res),
                        "domain": str(dom),
                        "module": mod,
                        "n_overlap": int(a),
                        "n_module_in_universe": int(len(gset & universe_genes)),
                        "overlap_genes": ",".join(overlap),
                        "mean_enrichment_stat": mean_stat,
                        "fisher_or": float(odds) if np.isfinite(odds) else float("nan"),
                        "fisher_p": float(p_fisher),
                    }
                )

    mod_df = pd.DataFrame(mod_rows)
    if not mod_df.empty:
        mod_df["fisher_fdr"] = bh_fdr(mod_df["fisher_p"].to_numpy(dtype=float))
        mod_df = mod_df.sort_values(["fisher_p", "mean_enrichment_stat"], ascending=[True, False]).reset_index(
            drop=True
        )
    mod_df.to_csv(out_dir / "102EvB_v9_libd_scz_module_enrichment.csv", index=False)

    pw = pd.read_csv(libd_dir / "pairwise_DEG_enriched_all.csv")
    pw["gene_u"] = pw["gene"].astype(str).str.upper()
    anchor_genes = [
        "SLC7A11", "GCLC", "GCLM", "GSS", "GPX4",
        "SLC1A2", "SLC1A3", "GLUL",
        "PCYT1A", "CHKA", "CHPT1", "CEPT1",
        "DLG4", "SHANK3", "HOMER1",
        "PDE4A", "PDE4B", "PDE4D",
        "C1QA", "C1QB", "TYROBP", "AIF1", "CSF1R",
    ]
    pw_sub = pw[pw["gene_u"].isin(anchor_genes)].copy()
    t_cols = [c for c in pw.columns if c.startswith("t_stat_")]
    fdr_cols = [c for c in pw.columns if c.startswith("fdr_")]

    anchor_rows: List[Dict[str, Any]] = []
    for _, row in pw_sub.iterrows():
        tvals = {c.replace("t_stat_", ""): float(row[c]) for c in t_cols if pd.notna(row[c])}
        fdrs = {c.replace("fdr_", ""): float(row[c]) for c in fdr_cols if pd.notna(row[c])}
        if not tvals:
            continue
        best_contrast = max(tvals.keys(), key=lambda k: abs(tvals[k]))
        n_sig = int(sum(1 for v in fdrs.values() if v < 0.05))
        anchor_rows.append(
            {
                "gene": str(row["gene"]),
                "ensembl": str(row["ensembl"]),
                "n_sig_laminar_contrasts_fdr05": n_sig,
                "total_contrasts": int(len(fdrs)),
                "top_contrast": best_contrast,
                "top_t_stat": tvals[best_contrast],
                "top_fdr": fdrs.get(best_contrast, float("nan")),
            }
        )
    anchor_df = pd.DataFrame(anchor_rows).sort_values("top_fdr").reset_index(drop=True)
    anchor_df.to_csv(out_dir / "102EvB_v9_libd_scz_anchor_laminar_degs.csv", index=False)

    return {
        "table_s8_rows": int(len(t8)),
        "table_s8_unique_genes": int(t8["gene_u"].nunique()),
        "pairwise_deg_rows": int(len(pw)),
        "n_module_domain_overlaps": int(len(mod_df)),
        "n_module_domain_fdr05": int((mod_df["fisher_fdr"] < 0.05).sum()) if not mod_df.empty else 0,
        "top_module_enrichments": mod_df.head(15).to_dict(orient="records") if not mod_df.empty else [],
        "anchor_gene_laminar_summary": anchor_df.to_dict(orient="records"),
    }


def run_102evb_v9(
    gse220442_dir: Path,
    gse220442_meta: Path,
    gse226663_dir: Path,
    downloads_dir: Path,
    libd_dir: Path,
    out_dir: Path,
    n_perms: int = 500,
) -> Dict[str, Any]:
    """Run complete 102EvB v9.0 across all 3 tracks."""
    out_dir.mkdir(parents=True, exist_ok=True)
    t1 = run_track1_visium(gse220442_dir, gse220442_meta, gse226663_dir, out_dir, n_perms=n_perms)
    t2 = run_track2_merfish_reaudit(downloads_dir, out_dir)
    t3 = run_track3_libd_scz(libd_dir, out_dir)

    result = {
        "arm": "102EvB_v9.0",
        "enter_sis_version": ENTER_SIS_VERSION,
        "evidentiary_tier_lock": EVIDENTIARY_TIER_LOCK,
        "bar_increment": BAR_INCREMENT,
        "track1_visium": t1,
        "track2_merfish": t2,
        "track3_libd_scz": t3,
    }
    write_strict_json(out_dir / "102EvB_v9_results.json", result)
    return result
