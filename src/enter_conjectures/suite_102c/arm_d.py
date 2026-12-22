"""102CvD v5.0: Insight-Circuit Postmortem Brain & Multi-Cohort Replication (GSE53987 + GSE80655)."""
from __future__ import annotations

import csv
import gzip
import pathlib
import re
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .governance import GOVERNANCE, bh_fdr, bot_miss, camera_vif_test, load_gmt

CELL_DECONV_MARKERS: Dict[str, List[str]] = {
    "Neuron": ["RBFOX3", "SNAP25", "SYT1", "ENO2", "STMN2", "SYN1"],
    "Astrocyte": ["AQP4", "GFAP", "ALDH1L1", "SLC1A2", "SLC1A3", "GJA1"],
    "Oligodendrocyte": ["MBP", "MOG", "PLP1", "MOBP", "MAG", "CLDN11"],
    "Microglia": ["CX3CR1", "C1QA", "C1QB", "P2RY12", "CSF1R", "AIF1"],
}

LOCKED_CUSTOM_SETS: Dict[str, List[str]] = {
    "097DvC_ClassA_Risk24": [
        "ANO6", "CACNB2", "GRM3", "PDLIM4", "NKX3-1", "MCOLN3", "MCOLN2",
        "KCND3", "TPT1", "TRPM2", "PSEN2", "EZR", "ATP2B2", "CPEB4", "CCR5",
        "ATP2C1", "P2RY6", "NMUR2", "ISCU", "SLC1A7", "TIPARP", "PLEKHA1",
        "SH2B3", "SYNGR1",
    ],
    "097DvC_ClassB_Resilience18": [
        "CFTR", "DHX8", "ZC3H12A", "DRD5", "HSPA1B", "TRPM6", "ZFP36L1",
        "ARL6IP5", "FGB", "FES", "P2RX4", "NCOA4", "NCOA3", "PSMD9", "TRPC6",
        "SIRT6", "NCDN", "SFRP5",
    ],
    "097DvC_Tipping_Stable13": [
        "CACNA1D", "GRIN1", "GRIN2C", "TRPM6", "ORAI1", "DRD5", "TRPC6",
        "MCOLN1", "P2RX4", "ATP2C1", "SLC8A2", "SLC24A1", "MCOLN2",
    ],
    "097DvC_GABA_Dominant20": [
        "CFTR", "ANO6", "ANO9", "SLC4A1", "HAPLN4", "SLC1A7", "CLCNKA", "SLC26A7",
        "SLC4A8", "SLC12A8", "SLC26A9", "SLC12A5", "SLC26A1", "TTYH1", "LRRC8A",
        "APOL1", "GABRA6", "GABRA4", "CLIC3", "ANO7",
    ],
    "097DvC_Glutamate_Dominant20": [
        "GRM3", "PDLIM4", "GRIA4", "CPEB4", "NPFF", "PLCB1", "SLC1A7", "CACNG8",
        "SLC1A6", "SHISA6", "GSK3A", "GRIN1", "SLC25A12", "GSK3B", "SLC8A2",
        "GRIN3A", "GRIN3B", "NAPA", "SLC1A4", "GRIN2C",
    ],
    "CGR_Astro_Glutamate_Cycle": [
        "SLC1A2", "SLC1A3", "GLUL", "GLS", "GLS2", "SLC38A1", "SLC38A2", "SLC38A3",
        "SLC38A5", "SLC17A7", "SLC17A6", "GOT1", "GOT2", "GLUD1",
    ],
    "CGR_Astro_Redox_NAC": [
        "SLC7A11", "GCLC", "GCLM", "GSS", "GSR", "GPX1", "GPX4", "NFE2L2",
        "SOD1", "SOD2", "TXNRD1", "PRDX1", "MT1X", "MT2A", "MT3",
    ],
    "CGR_102AvI_VATPass_mTORC1": [
        "ATP6V0D1", "ATP6V1C1", "ATP6V1D", "ATP6V1E2", "ATP6V1A", "ATP6V1B2",
        "RPTOR", "RICTOR", "MTOR", "TSC1", "TSC2", "RHEB", "RHEBL1", "EEF2",
        "EEF2K", "RPS6KB1", "EIF4EBP1", "LAMTOR1", "LAMTOR2", "RRAGA",
    ],
}

TIER1_KEGG_PATTERNS = [
    ("CGR01_KEGG_LTP", "long-term potentiation"),
    ("CGR01_KEGG_Glutamatergic_synapse", "glutamatergic synapse"),
    ("CGR02_KEGG_mTOR_signaling", "mtor signaling pathway"),
    ("CGR02_KEGG_Neurotrophin_signaling", "neurotrophin signaling pathway"),
    ("CGR05_KEGG_Synaptic_vesicle_cycle", "synaptic vesicle cycle"),
    ("STD_KEGG_GABAergic_synapse", "gabaergic synapse"),
    ("STD_KEGG_Dopaminergic_synapse", "dopaminergic synapse"),
    ("STD_KEGG_Calcium_signaling", "calcium signaling pathway"),
    ("V2_KEGG_Fatty_acid_degradation", "fatty acid degradation"),
    ("V2_KEGG_PPAR_signaling", "ppar signaling pathway"),
    ("V2_KEGG_Proteasome", "proteasome"),
    ("V2_KEGG_Oxidative_phosphorylation", "oxidative phosphorylation"),
]

TIER1_GOBP_PATTERNS = [
    ("STD_GOBP_Chemical_synaptic_trans", "chemical synaptic transmission"),
    ("STD_GOBP_Chloride_transport", "chloride transmembrane transport"),
    ("STD_GOBP_Vacuolar_acidification", "vacuolar acidification"),
    ("V2_GOBP_Mitochondrial_translation", "mitochondrial translation"),
    ("V2_GOBP_Mitochondrial_fission", "mitochondrial fission"),
    ("V2_GOBP_Response_to_copper_ion", "response to copper ion"),
]

BIOENERGETIC_FOCUS_SETS = [
    "V2_KEGG_Proteasome",
    "V2_GOBP_Mitochondrial_translation",
    "V2_KEGG_Oxidative_phosphorylation",
    "V2_KEGG_PPAR_signaling",
    "V2_KEGG_Fatty_acid_degradation",
    "STD_GOBP_Chemical_synaptic_trans",
    "CGR05_KEGG_Synaptic_vesicle_cycle",
    "CGR_102AvI_VATPass_mTORC1",
    "CGR_Astro_Glutamate_Cycle",
]


def build_locked_gene_sets(cache_102c: pathlib.Path) -> Dict[str, List[str]]:
    kegg = load_gmt(cache_102c / "KEGG_2021_Human.gmt")
    gobp = load_gmt(cache_102c / "GO_Biological_Process_2023.gmt")
    out = {k: list(v) for k, v in LOCKED_CUSTOM_SETS.items()}

    def _add(lib: Dict[str, List[str]], patterns: List[Tuple[str, str]]) -> None:
        for label, pat in patterns:
            matches = [k for k in lib if pat in k.lower()]
            if matches:
                best = sorted(matches, key=len)[0]
                out[label] = lib[best]

    _add(kegg, TIER1_KEGG_PATTERNS)
    _add(gobp, TIER1_GOBP_PATTERNS)
    return out


def _fit_ols_with_resid(Y: np.ndarray, X: np.ndarray) -> Tuple[np.ndarray, np.ndarray, int]:
    """Vectorized OLS: Y (genes x samples), X (samples x p) with col 1 = group indicator."""
    n, p = X.shape
    df_resid = n - p
    XtX_inv = np.linalg.pinv(X.T @ X)
    coef = (Y @ X) @ XtX_inv.T  # genes x p
    resid = Y - coef @ X.T
    s2 = np.sum(resid ** 2, axis=1) / max(df_resid, 1)
    se1 = np.sqrt(np.maximum(s2 * XtX_inv[1, 1], 1e-18))
    t_stat = coef[:, 1] / se1
    return t_stat, resid, df_resid


def _add_cell_deconv_scores(expr_df: pd.DataFrame, meta_df: pd.DataFrame) -> pd.DataFrame:
    meta = meta_df.copy()
    z = expr_df.sub(expr_df.mean(axis=1), axis=0).div(expr_df.std(axis=1).replace(0, np.nan), axis=0)
    for ct, markers in CELL_DECONV_MARKERS.items():
        present = [g for g in markers if g in z.index]
        if present:
            meta[f"ct_{ct}"] = z.loc[present].mean(axis=0).values
        else:
            meta[f"ct_{ct}"] = np.nan
    return meta


def _parse_gpl570_map(gpl570_gz: pathlib.Path) -> Dict[str, str]:
    probe2gene: Dict[str, str] = {}
    in_table = False
    id_col = sym_col = None
    with gzip.open(gpl570_gz, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_table = True
                header = f.readline().rstrip("\r\n").split("\t")
                id_col = header.index("ID")
                for cand in ["Gene symbol", "Gene Symbol", "GENE_SYMBOL"]:
                    if cand in header:
                        sym_col = header.index(cand)
                        break
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_table and sym_col is not None:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) > max(id_col, sym_col):
                    sym = parts[sym_col].split("///")[0].strip().upper()
                    if sym and sym != "---":
                        probe2gene[parts[id_col].strip()] = sym
    return probe2gene


def load_gse53987(cache_102b: pathlib.Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    probe2gene = _parse_gpl570_map(cache_102b / "GPL570.annot.gz")
    gsm_ids: List[str] = []
    titles: List[str] = []
    char_rows: List[List[str]] = []
    expr_rows: Dict[str, np.ndarray] = {}
    in_table = False
    header_samples: List[str] = []

    with gzip.open(cache_102b / "GSE53987_matrix.txt.gz", "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                gsm_ids = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_rows.append([x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
                header_samples = [x.strip().strip('"') for x in f.readline().rstrip("\r\n").split("\t")[1:]]
                continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_table:
                parts = line.rstrip("\r\n").split("\t")
                pid = parts[0].strip().strip('"')
                gene = probe2gene.get(pid)
                if gene is None or len(parts) - 1 != len(header_samples):
                    continue
                try:
                    vals = np.array([float(v) if v not in ("", "null", "NA") else np.nan for v in parts[1:]], dtype=np.float32)
                except ValueError:
                    continue
                if np.isnan(vals).any():
                    continue
                # Collapse multiple probes to max-variance probe per gene
                var_v = float(np.var(vals))
                if gene not in expr_rows or var_v > expr_rows[gene][0]:
                    expr_rows[gene] = (var_v, vals)

    genes = sorted(expr_rows.keys())
    mat = np.vstack([expr_rows[g][1] for g in genes])
    if float(np.nanmax(mat)) > 50.0:
        mat = np.log2(np.maximum(mat, 1.0))
    expr_df = pd.DataFrame(mat, index=genes, columns=header_samples)

    # Parse sample metadata
    recs = []
    for i, gsm in enumerate(gsm_ids):
        kv: Dict[str, str] = {}
        for row in char_rows:
            if i < len(row) and ":" in row[i]:
                k, v = row[i].split(":", 1)
                kv[k.strip().lower()] = v.strip()
        diag_raw = kv.get("disease state", "").lower()
        if "schiz" in diag_raw:
            diag = "SCZ"
        elif "bipolar" in diag_raw:
            diag = "BP"
        elif "depress" in diag_raw:
            diag = "MDD"
        elif "control" in diag_raw:
            diag = "CTRL"
        else:
            diag = "OTHER"
        reg_raw = kv.get("tissue", "").lower()
        if "pre-frontal" in reg_raw or "prefrontal" in reg_raw or "ba46" in reg_raw:
            reg = "PFC_BA46"
        elif "hippocamp" in reg_raw:
            reg = "HIP"
        elif "striat" in reg_raw:
            reg = "STR"
        else:
            reg = reg_raw.upper()

        def _f(key: str) -> float:
            v = kv.get(key, "")
            m = re.search(r"-?\d+(\.\d+)?", v)
            return float(m.group(0)) if m else np.nan

        sex_raw = kv.get("gender", kv.get("sex", "")).lower()
        sex = 1.0 if sex_raw.startswith("m") else (0.0 if sex_raw.startswith("f") else np.nan)
        # Extract donor ID from title (e.g. "SCZ_1001_PFC") or numeric token
        title = titles[i] if i < len(titles) else gsm
        m_don = re.search(r"(\d{3,})", title)
        donor = m_don.group(1) if m_don else gsm
        recs.append({
            "sample": gsm, "donor": donor, "region": reg, "diag": diag,
            "age": _f("age"), "sex": sex, "pmi": _f("pmi"), "ph": _f("ph"), "rin": _f("rin"),
        })
    meta_df = pd.DataFrame(recs).set_index("sample").loc[header_samples]
    meta_df = _add_cell_deconv_scores(expr_df, meta_df)
    return expr_df, meta_df


def load_gse80655(cache_102c: pathlib.Path, cache_102b: pathlib.Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    # Build Ensembl -> HGNC map from live Gandal2018_TableS1.csv + PsychENCODE_DER13_DEX_Genes.csv
    ens2sym: Dict[str, str] = {}
    with open(cache_102b / "Gandal2018_TableS1.csv", "r", encoding="utf-8", errors="replace") as f:
        r = csv.DictReader(f)
        for row in r:
            ens = row.get("ensembl_gene_id", "").split(".")[0].strip()
            sym = (row.get("hgnc_symbol") or row.get("external_gene_id") or "").strip().upper()
            if ens and sym:
                ens2sym[ens] = sym
    with open(cache_102b / "PsychENCODE_DER13_DEX_Genes.csv", "r", encoding="utf-8", errors="replace") as f:
        r = csv.DictReader(f)
        for row in r:
            ens = row.get("Ensembl_Name", "").split(".")[0].strip()
            sym = row.get("Gene_Name", "").strip().upper()
            if ens and sym and ens not in ens2sym:
                ens2sym[ens] = sym

    # Parse GSE80655 series matrix metadata
    gsm_ids: List[str] = []
    titles: List[str] = []
    char_rows: List[List[str]] = []
    with gzip.open(cache_102c / "GSE80655_series_matrix.txt.gz", "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                gsm_ids = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_rows.append([x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]])

    recs = []
    for i, gsm in enumerate(gsm_ids):
        kv: Dict[str, str] = {}
        for row in char_rows:
            if i < len(row) and ":" in row[i]:
                k, v = row[i].split(":", 1)
                kv[k.strip().lower()] = v.strip()
        title = titles[i] if i < len(titles) else gsm
        m_sl = re.search(r"(SL\d+)", title)
        sl_id = m_sl.group(1) if m_sl else title
        m_don = re.search(r"(X\d+)", title)
        donor = m_don.group(1) if m_don else sl_id
        diag_raw = kv.get("clinical diagnosis", "").lower()
        if "schiz" in diag_raw:
            diag = "SCZ"
        elif "bipolar" in diag_raw:
            diag = "BP"
        elif "depress" in diag_raw:
            diag = "MDD"
        elif "control" in diag_raw:
            diag = "CTRL"
        else:
            diag = "OTHER"
        reg = kv.get("brain region", "UNK").strip()

        def _f(key: str) -> float:
            v = kv.get(key, "")
            m = re.search(r"-?\d+(\.\d+)?", v)
            return float(m.group(0)) if m else np.nan

        sex_raw = kv.get("gender", kv.get("sex", "")).lower()
        sex = 1.0 if sex_raw.startswith("m") else (0.0 if sex_raw.startswith("f") else np.nan)
        recs.append({
            "sample": sl_id, "gsm": gsm, "donor": donor, "region": reg, "diag": diag,
            "age": _f("age at death"), "sex": sex, "pmi": _f("post-mortem interval"),
            "ph": _f("brain ph"),
        })
    meta_df = pd.DataFrame(recs).set_index("sample")

    # Load RNA-seq counts & convert to log2(CPM + 1)
    counts = pd.read_csv(
        cache_102c / "GSE80655_GeneExpressionData_Updated_3-26-2018.txt.gz",
        sep="\t", index_col=0,
    )
    common = [c for c in meta_df.index if c in counts.columns]
    counts = counts[common]
    meta_df = meta_df.loc[common]

    # Map Ensembl -> HGNC and collapse duplicates by highest mean expression
    ens_clean = [str(idx).split(".")[0] for idx in counts.index]
    syms = [ens2sym.get(e, "") for e in ens_clean]
    counts["__sym"] = syms
    counts = counts[counts["__sym"] != ""]
    counts["__mean"] = counts.iloc[:, :-1].mean(axis=1)
    counts = counts.sort_values("__mean", ascending=False).drop_duplicates("__sym").set_index("__sym")
    counts = counts.drop(columns=["__mean"])

    # Filter lowly expressed genes (mean count >= 5) and normalize log2(CPM + 1)
    keep = counts.mean(axis=1) >= 5.0
    counts = counts.loc[keep]
    lib_sizes = counts.sum(axis=0).replace(0, 1.0)
    cpm = counts.div(lib_sizes, axis=1) * 1e6
    expr_df = np.log2(cpm + 1.0)
    meta_df = _add_cell_deconv_scores(expr_df, meta_df)
    return expr_df, meta_df


def _build_design(sub_meta: pd.DataFrame, grp: np.ndarray, covs: List[str]) -> Tuple[np.ndarray, np.ndarray]:
    cols = [np.ones(len(sub_meta), dtype=float), grp.astype(float)]
    keep_mask = np.ones(len(sub_meta), dtype=bool)
    for c in covs:
        if c in sub_meta.columns:
            v = sub_meta[c].to_numpy(dtype=float)
            if np.isfinite(v).sum() >= max(int(0.8 * len(v)), 10) and np.nanstd(v) > 1e-8:
                keep_mask &= np.isfinite(v)
    sub_idx = np.where(keep_mask)[0]
    cols = [np.ones(len(sub_idx), dtype=float), grp[sub_idx].astype(float)]
    for c in covs:
        if c in sub_meta.columns:
            v = sub_meta[c].to_numpy(dtype=float)[sub_idx]
            if np.isfinite(v).all() and np.std(v) > 1e-8:
                cols.append((v - np.mean(v)) / np.std(v))
    return np.column_stack(cols), sub_idx


def _run_cohort_camera(
    expr_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    gene_sets: Dict[str, List[str]],
    regions: List[str],
    cov_tier2: List[str],
    cov_tier3: List[str],
    cohort_name: str,
) -> Tuple[List[Dict[str, Any]], Dict[Tuple[str, str], np.ndarray]]:
    gene_index = {g: i for i, g in enumerate(expr_df.index)}
    set_idxs = {
        sname: np.array([gene_index[g] for g in glist if g in gene_index], dtype=int)
        for sname, glist in gene_sets.items()
    }
    Y_full = expr_df.to_numpy(dtype=float)
    rows: List[Dict[str, Any]] = []
    tier2_t_map: Dict[Tuple[str, str], np.ndarray] = {}

    for reg in regions:
        for diag in ["SCZ", "BP", "MDD"]:
            sub = meta_df[(meta_df["region"] == reg) & (meta_df["diag"].isin([diag, "CTRL"]))]
            n_case = int((sub["diag"] == diag).sum())
            n_ctrl = int((sub["diag"] == "CTRL").sum())
            if n_case < 5 or n_ctrl < 5:
                continue
            grp = (sub["diag"] == diag).to_numpy(dtype=float)
            col_pos = np.array([expr_df.columns.get_loc(s) for s in sub.index], dtype=int)
            Y_sub_all = Y_full[:, col_pos]

            for tier_name, covs in [("Tier1_Base", []), ("Tier2_Cov", cov_tier2), ("Tier3_CellDeconv", cov_tier3)]:
                X, keep = _build_design(sub, grp, covs)
                if len(keep) < 12 or X.shape[1] >= len(keep) - 3:
                    continue
                Y_use = Y_sub_all[:, keep]
                t_all, resid_all, df_res = _fit_ols_with_resid(Y_use, X)
                if tier_name == "Tier2_Cov":
                    tier2_t_map[(reg, diag)] = t_all
                for sname, idxs in set_idxs.items():
                    res = camera_vif_test(t_all, resid_all, idxs, df_res)
                    rows.append({
                        "cohort": cohort_name,
                        "region": reg,
                        "contrast": f"{diag}_vs_CTRL",
                        "tier": tier_name,
                        "gene_set": sname,
                        "n_case": int(grp[keep].sum()),
                        "n_ctrl": int((1 - grp[keep]).sum()),
                        **res,
                    })

    # Apply BH-FDR per (region, contrast, tier)
    df = pd.DataFrame(rows)
    if not df.empty:
        df["q_bh"] = np.nan
        for (_, _, _), g in df.groupby(["region", "contrast", "tier"]):
            df.loc[g.index, "q_bh"] = bh_fdr(g["p_camera"].to_numpy(dtype=float))
        rows = df.to_dict(orient="records")
    return rows, tier2_t_map


def run_102cvd(cache_102c: pathlib.Path, cache_102b: pathlib.Path, seed: int = 102026) -> Dict[str, Any]:
    rng = np.random.default_rng(seed)
    gene_sets = build_locked_gene_sets(cache_102c)

    # 1. Load live GSE53987 & GSE80655
    expr53, meta53 = load_gse53987(cache_102b)
    expr80, meta80 = load_gse80655(cache_102c, cache_102b)

    cov2_53 = ["age", "sex", "pmi", "ph", "rin"]
    cov3_53 = cov2_53 + ["ct_Neuron", "ct_Astrocyte", "ct_Oligodendrocyte", "ct_Microglia"]
    rows53, tmap53 = _run_cohort_camera(
        expr53, meta53, gene_sets, ["PFC_BA46", "HIP", "STR"], cov2_53, cov3_53, "GSE53987"
    )

    cov2_80 = ["age", "sex", "pmi", "ph"]
    cov3_80 = cov2_80 + ["ct_Neuron", "ct_Astrocyte", "ct_Oligodendrocyte", "ct_Microglia"]
    rows80, tmap80 = _run_cohort_camera(
        expr80, meta80, gene_sets, ["DLPFC", "nAcc", "AnCg"], cov2_80, cov3_80, "GSE80655"
    )

    # 2. Donor-permutation null (300 perms) for SCZ Tier2 in GSE53987 across focus sets
    gene_index53 = {g: i for i, g in enumerate(expr53.index)}
    Y53_full = expr53.to_numpy(dtype=float)
    perm_audit = []
    n_perm = 300
    for reg in ["PFC_BA46", "HIP", "STR"]:
        sub = meta53[(meta53["region"] == reg) & (meta53["diag"].isin(["SCZ", "CTRL"]))]
        grp = (sub["diag"] == "SCZ").to_numpy(dtype=float)
        col_pos = np.array([expr53.columns.get_loc(s) for s in sub.index], dtype=int)
        X_base, keep = _build_design(sub, grp, cov2_53)
        Y_use = Y53_full[:, col_pos[keep]]
        t_obs, res_obs, df_res = _fit_ols_with_resid(Y_use, X_base)
        obs_means = {}
        for sname in BIOENERGETIC_FOCUS_SETS:
            idxs = np.array([gene_index53[g] for g in gene_sets.get(sname, []) if g in gene_index53], dtype=int)
            if len(idxs) >= 3:
                obs_means[sname] = (idxs, float(np.mean(t_obs[idxs])))
        exceed = {sname: 0 for sname in obs_means}
        grp_keep = X_base[:, 1].copy()
        for _ in range(n_perm):
            X_p = X_base.copy()
            X_p[:, 1] = rng.permutation(grp_keep)
            t_p, _, _ = _fit_ols_with_resid(Y_use, X_p)
            for sname, (idxs, obs_m) in obs_means.items():
                if abs(float(np.mean(t_p[idxs]))) >= abs(obs_m):
                    exceed[sname] += 1
        for sname, (idxs, obs_m) in obs_means.items():
            p_emp = (exceed[sname] + 1.0) / (n_perm + 1.0)
            perm_audit.append({
                "cohort": "GSE53987", "region": reg, "gene_set": sname,
                "n_genes": int(len(idxs)), "mean_t_obs": round(obs_m, 4),
                "p_donor_perm": round(p_emp, 5), "n_perms": n_perm,
            })

    # 3. Split-Control Disjoint Validation (SCZ vs BP in GSE53987 PFC_BA46)
    split_r_vals = []
    sub_pfc = meta53[meta53["region"] == "PFC_BA46"]
    ctrl_samples = sub_pfc[sub_pfc["diag"] == "CTRL"].index.tolist()
    scz_samples = sub_pfc[sub_pfc["diag"] == "SCZ"].index.tolist()
    bp_samples = sub_pfc[sub_pfc["diag"] == "BP"].index.tolist()
    if len(ctrl_samples) >= 10 and len(scz_samples) >= 5 and len(bp_samples) >= 5:
        for _ in range(100):
            perm_c = rng.permutation(ctrl_samples)
            mid = len(perm_c) // 2
            c_a, c_b = list(perm_c[:mid]), list(perm_c[mid:])
            sub_a = sub_pfc.loc[scz_samples + c_a]
            sub_b = sub_pfc.loc[bp_samples + c_b]
            Xa, ka = _build_design(sub_a, (sub_a["diag"] == "SCZ").to_numpy(float), cov2_53)
            Xb, kb = _build_design(sub_b, (sub_b["diag"] == "BP").to_numpy(float), cov2_53)
            Ya = expr53[sub_a.index].to_numpy(float)[:, ka]
            Yb = expr53[sub_b.index].to_numpy(float)[:, kb]
            ta, _, _ = _fit_ols_with_resid(Ya, Xa)
            tb, _, _ = _fit_ols_with_resid(Yb, Xb)
            r_val = float(stats.pearsonr(ta, tb)[0])
            if np.isfinite(r_val):
                split_r_vals.append(r_val)
    shared_ctrl_r = None
    if ("PFC_BA46", "SCZ") in tmap53 and ("PFC_BA46", "BP") in tmap53:
        shared_ctrl_r = float(stats.pearsonr(tmap53[("PFC_BA46", "SCZ")], tmap53[("PFC_BA46", "BP")])[0])

    # 4. LOO Hub Audit in GSE53987 PFC_BA46 SCZ Tier2
    loo_audit = []
    if ("PFC_BA46", "SCZ") in tmap53:
        t_scz = tmap53[("PFC_BA46", "SCZ")]
        for sname in ["V2_KEGG_Proteasome", "V2_KEGG_Oxidative_phosphorylation", "CGR_102AvI_VATPass_mTORC1", "CGR_Astro_Glutamate_Cycle"]:
            present = [g for g in gene_sets.get(sname, []) if g in gene_index53]
            if len(present) < 5:
                continue
            vals = np.array([t_scz[gene_index53[g]] for g in present])
            full_mean = float(np.mean(vals))
            abs_order = np.argsort(np.abs(vals))[::-1]
            top_gene = present[int(abs_order[0])]
            loo_vals = np.delete(vals, int(abs_order[0]))
            loo3_vals = np.delete(vals, abs_order[:3]) if len(vals) > 5 else loo_vals
            loo_audit.append({
                "gene_set": sname,
                "n_genes": len(present),
                "full_mean_t": round(full_mean, 4),
                "top_driver_gene": top_gene,
                "top_driver_t": round(float(vals[abs_order[0]]), 4),
                "loo1_mean_t": round(float(np.mean(loo_vals)), 4),
                "loo3_mean_t": round(float(np.mean(loo3_vals)), 4),
                "sign_preserved_loo3": bool(np.sign(full_mean) == np.sign(np.mean(loo3_vals))),
            })

    # 5. Cross-Cohort Replication Correlation (GSE53987 vs GSE80655 on SCZ Tier2 CAMERA t-stats)
    df53 = pd.DataFrame(rows53)
    df80 = pd.DataFrame(rows80)
    repl_pairs = [("PFC_BA46", "DLPFC"), ("STR", "nAcc"), ("PFC_BA46", "AnCg")]
    cross_cohort = []
    for r53, r80 in repl_pairs:
        a = df53[(df53["region"] == r53) & (df53["contrast"] == "SCZ_vs_CTRL") & (df53["tier"] == "Tier2_Cov")].set_index("gene_set")["t_camera"].dropna()
        b = df80[(df80["region"] == r80) & (df80["contrast"] == "SCZ_vs_CTRL") & (df80["tier"] == "Tier2_Cov")].set_index("gene_set")["t_camera"].dropna()
        shared = a.index.intersection(b.index)
        if len(shared) >= 5:
            r_p, p_p = stats.pearsonr(a.loc[shared], b.loc[shared])
            r_s, p_s = stats.spearmanr(a.loc[shared], b.loc[shared])
            sign_agree = float(np.mean(np.sign(a.loc[shared]) == np.sign(b.loc[shared])))
            cross_cohort.append({
                "gse53987_region": r53,
                "gse80655_region": r80,
                "n_sets": int(len(shared)),
                "pearson_r": round(float(r_p), 4),
                "pearson_p": float(p_p),
                "spearman_rho": round(float(r_s), 4),
                "spearman_p": float(p_s),
                "sign_concordance": round(sign_agree, 4),
            })

    # Highlight top SCZ Tier2 findings in GSE53987 & GSE80655
    scz53_t2 = df53[(df53["contrast"] == "SCZ_vs_CTRL") & (df53["tier"] == "Tier2_Cov")].sort_values("p_camera")
    scz80_t2 = df80[(df80["contrast"] == "SCZ_vs_CTRL") & (df80["tier"] == "Tier2_Cov")].sort_values("p_camera")

    return {
        "arm": "102CvD",
        "version": "v5.0",
        "governance": GOVERNANCE,
        "cohorts": {
            "GSE53987": {
                "n_samples": int(len(meta53)),
                "n_genes": int(len(expr53)),
                "region_counts": meta53["region"].value_counts().to_dict(),
                "diag_counts": meta53["diag"].value_counts().to_dict(),
            },
            "GSE80655": {
                "n_samples": int(len(meta80)),
                "n_genes": int(len(expr80)),
                "region_counts": meta80["region"].value_counts().to_dict(),
                "diag_counts": meta80["diag"].value_counts().to_dict(),
            },
        },
        "n_locked_gene_sets": len(gene_sets),
        "gse53987_camera_summary": {
            "total_tests": int(len(df53)),
            "n_fdr05_scz_tier2": int((scz53_t2["q_bh"] < 0.05).sum()) if not scz53_t2.empty else 0,
            "top_scz_tier2": scz53_t2.head(15).to_dict(orient="records"),
        },
        "gse80655_camera_summary": {
            "total_tests": int(len(df80)),
            "n_fdr05_scz_tier2": int((scz80_t2["q_bh"] < 0.05).sum()) if not scz80_t2.empty else 0,
            "top_scz_tier2": scz80_t2.head(15).to_dict(orient="records"),
        },
        "donor_permutation_audit": perm_audit,
        "split_control_validation_pfc_scz_vs_bp": {
            "shared_control_r": round(shared_ctrl_r, 4) if shared_ctrl_r is not None else None,
            "disjoint_split_mean_r": round(float(np.mean(split_r_vals)), 4) if split_r_vals else None,
            "disjoint_split_ci95": [
                round(float(np.percentile(split_r_vals, 2.5)), 4),
                round(float(np.percentile(split_r_vals, 97.5)), 4),
            ] if split_r_vals else None,
            "n_splits": len(split_r_vals),
        },
        "loo_hub_audit_pfc_scz": loo_audit,
        "cross_cohort_replication": cross_cohort,
        "stage2_single_cell_census": bot_miss(
            "STAGE2_CELLXGENE_CENSUS_2025_11_08",
            "Multi-GB TileDB-SOMA CELLxGENE Census human brain archive is not hydrated in local VM; Colab hydration cell provided in 102C_vNext_All_Scripts.ipynb.",
            scope="single_cell_atlas",
        ),
        "all_gse53987_rows": rows53,
        "all_gse80655_rows": rows80,
    }
