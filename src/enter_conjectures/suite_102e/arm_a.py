"""102EvA v3.0 — Multi-Region SEA-AD Expansion & 6-Region Psychiatric Replication (ENTER-SIS 4.4)."""
from __future__ import annotations

import gzip
import os
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from enter_conjectures.suite_102e.governance import (
    GOVERNANCE_FLAGS,
    bh_fdr,
    bot_miss,
    dl_random_effects_meta,
    write_strict_json,
)

# Exact 102EvA v2/v3 CGR Curated (14) + Benchmark (4) Gene Sets
CURATED_SETS: Dict[str, List[str]] = {
    "01_LTP_init": [
        "GRIN1", "GRIN2A", "GRIN2B", "GRIN2C", "GRIN2D", "GRIA1", "GRIA2", "GRIA3", "GRIA4",
        "GRM2", "GRM3", "CACNA1C", "CALM1", "CALM2", "CALM3", "CAMK2A", "CAMK2B",
        "ADCY1", "ADCY8", "PRKACA", "PRKACB", "PRKACG", "RAPGEF3", "RAP1A", "RAP1B",
        "HRAS", "BRAF", "RAF1", "MAP2K1", "MAP2K2", "MAPK1", "MAPK3", "RPS6KA1", "RPS6KA2",
        "RPS6KA3", "RPS6KA6", "CREBBP", "EP300", "ATF4", "PLA2G4A", "PLA2G4C", "PLD1", "PLD2",
    ],
    "02_TrkB_mTOR": [
        "BDNF", "NTRK2", "PIK3CA", "AKT1", "AKT2", "AKT3", "STK11", "PRKAA1", "PRKAA2",
        "TSC1", "TSC2", "RHEB", "MTOR", "RPTOR", "RPS6KB1", "EIF4E", "EIF4EBP1", "EEF2",
        "BCL2", "BCL2L1", "BAD", "TP53", "CDKN1A", "CALM3", "CAMK2A", "CAMK2B",
        "MAPK1", "MAPK3", "RAF1", "BRAF", "HRAS", "ATF4",
    ],
    "03_Actin_spine": [
        "RAC1", "CDC42", "RHOA", "PAK1", "PAK3", "LIMK1", "CFL1", "ACTB", "ACTG1",
        "ACTR2", "ACTR3", "WASL", "DBN1", "PIP5K1A", "PIP5K1B", "PIP5K1C", "PIK3CA",
        "CAMK2B", "NLGN1", "DLG4", "SHANK1", "SHANK3", "KALRN", "EZR",
    ],
    "04_Adhesion_PSD": [
        "DLG4", "DLG3", "SHANK1", "SHANK2", "SHANK3", "HOMER1", "HOMER2",
        "NLGN1", "NLGN2", "NLGN3", "NRXN1", "NRXN3", "CDH2", "NCAM1",
        "SYNGAP1", "SLC12A5", "GABBR1", "BDNF", "NCDN",
    ],
    "05_Vesicles": [
        "SYN1", "SYN2", "SYT1", "SNAP25", "VAMP2", "STX1A", "STX4", "STXBP1",
        "SYNGR1", "SV2A", "SYP", "RAB3A", "SLC17A6", "SLC17A7", "SLC17A8",
        "ATP6V0D1", "ATP6V1C1", "ATP6V1D",
    ],
    "06_Astro_Glu_Redox": [
        "SLC1A1", "SLC1A2", "SLC1A3", "SLC1A6", "SLC1A7", "GLUL", "GLS", "GLS2",
        "SLC38A1", "SLC38A2", "SLC38A3", "SLC38A5", "SLC7A11", "GCLC", "GCLM", "GSR", "GPX4", "NFE2L2",
    ],
    "Role_Core_Trigger": ["GRIN1", "GRIN2A", "GRIN2B", "GRIN2C", "GRIN2D", "GRIA1", "GRIA2", "GRIA3", "GRIA4", "SIGMAR1", "SLC6A4", "CYP2D6"],
    "Role_cAMP_Consolidation": ["ADCY1", "ADCY8", "PDE4A", "PDE4B", "PDE4C", "PDE4D", "PRKACA", "PRKACB", "CREBBP", "EP300", "MAPK1", "MAPK3"],
    "NAC_Redox_Core": ["SLC7A11", "GCLC", "GCLM", "GSS", "GPX4"],
    "NAC_NMDAR_Target": ["GRIN1", "GRIN2A", "GRIN2B"],
    "Role_Bioenergetic_NMN": ["NAMPT", "SIRT1", "PPARGC1A", "STK11", "PRKAA1", "PRKAA2", "MTOR", "RPTOR"],
    "Role_CDP_Choline_Kennedy": ["PCYT1A", "CHKA", "CHPT1", "CEPT1", "CHRNA7", "P2RY2", "UCK2", "SLC5A7"],
    "Role_Structural_Lipid": ["PCYT1A", "CHKA", "PLA2G4A", "PLA2G4B", "PLA2G4C", "PLA2G4D", "PLA2G4E", "PLA2G4F", "PLD1", "PLD2", "DLG4", "SHANK1", "SHANK2", "SHANK3"],
    "Astro_Glutamate_Cycle": ["SLC1A2", "SLC1A3", "SLC38A3", "SLC38A5", "GLUL"],
}

BENCHMARK_SETS: Dict[str, List[str]] = {
    "KEGG_Glutathione_Metabolism": ["GCLC", "GCLM", "GSS", "GSR", "GPX1", "GPX4", "GSTA4", "GSTM3", "GSTP1", "IDH1", "IDH2", "PGD", "G6PD"],
    "KEGG_Glycerophospholipid_Metab": ["CHKA", "CHKB", "PCYT1A", "PCYT1B", "CHPT1", "CEPT1", "PEMT", "ETNK1", "PCYT2", "EPT1", "PLD1", "PLD2", "DGKA", "DGKZ"],
    "GOBP_NAD_Metabolic_Process": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NADSYN1", "NAPRT", "QPRT", "SIRT1", "SIRT3", "PARP1", "CD38", "BST1"],
    "GOBP_Glutamate_Receptor_Signaling": ["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "GRIA3", "GRIA4", "GRM1", "GRM5", "DLG4", "SHANK3", "HOMER1"],
}

ALL_SETS: Dict[str, List[str]] = {**CURATED_SETS, **BENCHMARK_SETS}


def _hedges_g(x_case: np.ndarray, x_ctrl: np.ndarray) -> Tuple[float, float, float]:
    """Hedges' g, variance, and two-sided Welch p-value."""
    n1, n2 = len(x_case), len(x_ctrl)
    if n1 < 3 or n2 < 3:
        return np.nan, np.nan, np.nan
    m1, m2 = float(np.mean(x_case)), float(np.mean(x_ctrl))
    v1, v2 = float(np.var(x_case, ddof=1)), float(np.var(x_ctrl, ddof=1))
    sp = np.sqrt(((n1 - 1) * v1 + (n2 - 1) * v2) / max(n1 + n2 - 2, 1))
    if sp < 1e-12:
        return 0.0, np.nan, 1.0
    d = (m1 - m2) / sp
    J = 1.0 - 3.0 / (4.0 * (n1 + n2 - 2) - 1.0)
    g = d * J
    vg = (n1 + n2) / (n1 * n2) + (g**2) / (2.0 * (n1 + n2))
    _, p = stats.ttest_ind(x_case, x_ctrl, equal_var=False)
    return float(g), float(vg), float(p)


def _load_gse53987(cache_102b: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE53987 (PFC_BA46, HIP, STR; SCZ/BD/MDD vs Control) mapped to HGNC symbols."""
    mat_p = cache_102b / "GSE53987_matrix.txt.gz"
    annot_p = cache_102b / "GPL570.annot.gz"
    # Parse sample metadata from series matrix header
    sample_ids: List[str] = []
    tissue_vals: List[str] = []
    dx_vals: List[str] = []
    with gzip.open(mat_p, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                sample_ids = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                if vals and vals[0].lower().startswith("tissue:"):
                    tissue_vals = [v.split(":", 1)[-1].strip() for v in vals]
                elif vals and ("disease state:" in vals[0].lower() or "diagnosis:" in vals[0].lower()):
                    dx_vals = [v.split(":", 1)[-1].strip() for v in vals]
            elif line.startswith("!series_matrix_table_begin"):
                break
    meta = pd.DataFrame({"sample": sample_ids, "tissue": tissue_vals, "dx_raw": dx_vals})
    def _norm_reg(t: str) -> str:
        tl = t.lower()
        if "hipp" in tl:
            return "HIP"
        if "striat" in tl:
            return "STR"
        return "PFC_BA46"
    def _norm_dx(d: str) -> str:
        dl = d.lower()
        if "schiz" in dl:
            return "SCZ"
        if "bipolar" in dl:
            return "BD"
        if "depress" in dl or "mdd" in dl:
            return "MDD"
        if "control" in dl:
            return "Control"
        return "Other"
    meta["region"] = meta["tissue"].map(_norm_reg)
    meta["dx"] = meta["dx_raw"].map(_norm_dx)

    # Map GPL570 probe -> gene symbol
    probe_to_sym: Dict[str, str] = {}
    with gzip.open(annot_p, "rt", encoding="utf-8", errors="ignore") as f:
        header = None
        for line in f:
            if line.startswith("#") or line.startswith("^") or line.startswith("!"):
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None:
                header = parts
                id_i = 0
                sym_i = header.index("Gene symbol") if "Gene symbol" in header else 2
                continue
            if len(parts) > sym_i:
                sym = parts[sym_i].split("///")[0].strip()
                if sym:
                    probe_to_sym[parts[id_i].strip()] = sym

    # Read expression matrix
    expr = pd.read_csv(
        mat_p, sep="\t", comment="!", index_col=0, compression="gzip", low_memory=False
    )
    expr.index = expr.index.astype(str).str.strip('"')
    expr.columns = [str(c).strip('"') for c in expr.columns]
    expr["gene"] = expr.index.map(probe_to_sym)
    expr = expr.dropna(subset=["gene"])
    # Collapse probes to gene symbol by highest mean expression
    num_cols = [c for c in expr.columns if c != "gene"]
    expr[num_cols] = expr[num_cols].apply(pd.to_numeric, errors="coerce")
    expr["_mean"] = expr[num_cols].mean(axis=1)
    expr = expr.sort_values("_mean", ascending=False).drop_duplicates(subset=["gene"]).set_index("gene")[num_cols]
    # Log2 if raw scale
    if float(np.nanmedian(expr.values)) > 50.0:
        expr = np.log2(np.maximum(expr, 0.0) + 1.0)
    return expr, meta


def _load_gse80655(cache_102c: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE80655 (DLPFC, AnCg, nAcc; SCZ/BD/MDD vs Control) RNA-seq expression."""
    expr_p = cache_102c / "GSE80655_GeneExpressionData_Updated_3-26-2018.txt.gz"
    mat_p = cache_102c / "GSE80655_series_matrix.txt.gz"
    sample_ids: List[str] = []
    titles: List[str] = []
    region_vals: List[str] = []
    dx_vals: List[str] = []
    with gzip.open(mat_p, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                sample_ids = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                if vals and "brain region:" in vals[0].lower():
                    region_vals = [v.split(":", 1)[-1].strip() for v in vals]
                elif vals and "clinical diagnosis:" in vals[0].lower():
                    dx_vals = [v.split(":", 1)[-1].strip() for v in vals]
            elif line.startswith("!series_matrix_table_begin"):
                break
    # Extract SLxxxxx sample key from title or accession
    sl_keys = [t.split("_")[0].strip() if "_" in t else t.strip() for t in titles]
    meta = pd.DataFrame({"gsm": sample_ids, "sample": sl_keys, "region": region_vals, "dx_raw": dx_vals})
    dx_map = {"Schizophrenia": "SCZ", "Bipolar Disorder": "BD", "Major Depression": "MDD", "Control": "Control"}
    meta["dx"] = meta["dx_raw"].map(lambda x: dx_map.get(x, "Other"))
    # Map Ensembl gene_id -> HGNC gene symbol using hydrated 10x features.tsv.gz
    ens_to_sym = {}
    feat_path = Path(os.environ.get("SUITE_102E_CACHE_DIR", str(Path(tempfile.gettempdir()) / "102E_work" / "cache"))) / "GSE220442_extracted/counts_and_images/1-1/filtered_feature_bc_matrix/features.tsv.gz"
    if feat_path.exists():
        with gzip.open(feat_path, "rt") as ff:
            for line in ff:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 2:
                    ens_to_sym[parts[0].split(".")[0]] = parts[1].strip()
    df = pd.read_csv(expr_p, sep="\t", compression="gzip", low_memory=False)
    id_col = df.columns[0]
    sample_cols = [c for c in df.columns if c.startswith("SL")]
    if "gene_symbol" in df.columns:
        df["_sym"] = df["gene_symbol"].astype(str).str.strip()
    else:
        df["_sym"] = df[id_col].astype(str).str.split(".").str[0].map(ens_to_sym)
    df = df.dropna(subset=["_sym"]).copy()
    df = df[df["_sym"] != ""].copy()
    num_df = df[sample_cols].apply(pd.to_numeric, errors="coerce")
    df = pd.concat([df[["_sym"]], num_df, pd.Series(num_df.mean(axis=1), name="_mean")], axis=1)
    expr = df.sort_values("_mean", ascending=False).drop_duplicates(subset=["_sym"]).set_index("_sym")[sample_cols]
    expr = np.log2(np.maximum(expr, 0.0) + 1.0)
    return expr, meta


def run_102eva_v3(
    out_dir: Path,
    downloads_dir: Path,
    cache_102b: Path,
    cache_102c: Path,
) -> Dict[str, Any]:
    """Run 102EvA v3.0: 4-Region SEA-AD Dual-Concordance Re-Audit + 6-Region Live Psychiatric Replication."""
    out_dir.mkdir(parents=True, exist_ok=True)
    print("\n=== [102EvA v3.0] Multi-Region SEA-AD Re-Audit + Live 6-Region Postmortem Replication ===")

    # Track A1: Re-audit 4-Region SEA-AD (MTG, AnG, FI, HIP) Dual-Concordance & By-Region CAMERA
    dual_p = downloads_dir / "102EvA_v2_dual_concordance.csv"
    byreg_p = downloads_dir / "102EvA_v2_camera_by_region.csv"
    seaad_dual_df = pd.read_csv(dual_p)
    seaad_byreg_df = pd.read_csv(byreg_p)

    # Recompute cross-region Stouffer Z and sign-consistency across the 4 SEA-AD regions
    reg_summary_rows = []
    for (sub, gset), grp in seaad_byreg_df.groupby(["subclass", "gene_set"]):
        zs = grp["camera_z"].dropna().values
        n_reg = len(zs)
        stouffer_z = float(np.sum(zs) / np.sqrt(n_reg)) if n_reg > 0 else np.nan
        stouffer_p = float(2.0 * stats.norm.sf(abs(stouffer_z))) if np.isfinite(stouffer_z) else np.nan
        n_neg = int(np.sum(zs < 0))
        n_pos = int(np.sum(zs > 0))
        sign_cons = float(max(n_neg, n_pos) / n_reg) if n_reg > 0 else np.nan
        reg_summary_rows.append({
            "subclass": sub,
            "gene_set": gset,
            "n_regions_camera": n_reg,
            "regions_tested": ",".join(sorted(grp["region"].unique())),
            "stouffer_camera_z": stouffer_z,
            "stouffer_camera_p": stouffer_p,
            "camera_sign_consistency": sign_cons,
            "mean_vif": float(grp["vif"].mean()),
        })
    reg_sum_df = pd.DataFrame(reg_summary_rows)
    reg_sum_df["stouffer_camera_q"] = bh_fdr(reg_sum_df["stouffer_camera_p"].values)

    merged_seaad = seaad_dual_df.merge(reg_sum_df, on=["subclass", "gene_set"], how="left")
    merged_seaad = merged_seaad.sort_values("q_lmm_frac", ascending=True).reset_index(drop=True)
    merged_seaad.to_csv(out_dir / "102EvA_v3_seaad_4region_audit.csv", index=False)

    n_lmm_fdr05 = int((merged_seaad["q_lmm_frac"] < 0.05).sum())
    n_cl_fdr05 = int((merged_seaad["q_cl_frac"] < 0.05).sum())
    n_tier2 = int((merged_seaad["concordance_tier"] == "Tier2_LMM_FDR_plus_CompNominal").sum())
    astro_glut = merged_seaad[
        (merged_seaad["subclass"] == "Astrocyte") & (merged_seaad["gene_set"] == "Astro_Glutamate_Cycle")
    ].to_dict("records")
    print(
        f"  [SEA-AD 4-Region Audit] n_pairs={len(merged_seaad)} | LMM FDR<0.05={n_lmm_fdr05} "
        f"| Cluster-OLS FDR<0.05={n_cl_fdr05} | Tier2 Dual-Concordant={n_tier2}"
    )

    # Track A2: Live 6-Region Postmortem Human Brain Replication (GSE53987 + GSE80655)
    psych_rows: List[Dict[str, Any]] = []
    cohorts = [
        ("GSE53987", *_load_gse53987(cache_102b)),
        ("GSE80655", *_load_gse80655(cache_102c)),
    ]
    for cohort_name, expr, meta in cohorts:
        valid_samples = [s for s in meta["sample"] if s in expr.columns]
        meta_v = meta[meta["sample"].isin(valid_samples)].copy()
        for reg in sorted(meta_v["region"].unique()):
            m_reg = meta_v[meta_v["region"] == reg]
            ctrl_s = m_reg[m_reg["dx"] == "Control"]["sample"].tolist()
            if len(ctrl_s) < 5:
                continue
            # Z-score genes within region for module scoring
            reg_s = m_reg["sample"].tolist()
            sub_e = expr[reg_s]
            g_mean = sub_e.mean(axis=1)
            g_std = sub_e.std(axis=1).replace(0, np.nan)
            sub_z = sub_e.sub(g_mean, axis=0).div(g_std, axis=0)
            for dx in ["SCZ", "BD", "MDD"]:
                case_s = m_reg[m_reg["dx"] == dx]["sample"].tolist()
                if len(case_s) < 5:
                    continue
                for gset_name, genes in ALL_SETS.items():
                    pres = [g for g in genes if g in sub_z.index]
                    if len(pres) < 3:
                        continue
                    mod_case = sub_z.loc[pres, case_s].mean(axis=0).dropna().values
                    mod_ctrl = sub_z.loc[pres, ctrl_s].mean(axis=0).dropna().values
                    g_val, v_val, p_val = _hedges_g(mod_case, mod_ctrl)
                    psych_rows.append({
                        "cohort": cohort_name,
                        "region": reg,
                        "disorder": dx,
                        "gene_set": gset_name,
                        "is_benchmark": gset_name in BENCHMARK_SETS,
                        "n_genes_present": len(pres),
                        "n_genes_panel": len(genes),
                        "n_case": len(mod_case),
                        "n_ctrl": len(mod_ctrl),
                        "hedges_g": g_val,
                        "var_g": v_val,
                        "p_welch": p_val,
                    })

    psych_df = pd.DataFrame(psych_rows)
    psych_df["q_bh"] = bh_fdr(psych_df["p_welch"].values)
    psych_df.to_csv(out_dir / "102EvA_v3_psych_6region_modules.csv", index=False)

    # DerSimonian-Laird 6-Region Random-Effects Meta-Analysis per (disorder, gene_set)
    meta_rows = []
    for (dx, gset), grp in psych_df.groupby(["disorder", "gene_set"]):
        res = dl_random_effects_meta(grp["hedges_g"].values, grp["var_g"].values)
        n_neg = int((grp["hedges_g"] < 0).sum())
        meta_rows.append({
            "disorder": dx,
            "gene_set": gset,
            "is_benchmark": bool(grp["is_benchmark"].iloc[0]),
            "k_regions": res["k"],
            "mu_g": res["mu"],
            "se_g": res["se"],
            "z_meta": res["z"],
            "p_meta": res["p"],
            "tau2": res["tau2"],
            "I2": res["I2"],
            "n_regions_negative": n_neg,
        })
    psych_meta_df = pd.DataFrame(meta_rows).sort_values("p_meta", ascending=True).reset_index(drop=True)
    psych_meta_df["q_meta"] = bh_fdr(psych_meta_df["p_meta"].values)
    psych_meta_df.to_csv(out_dir / "102EvA_v3_psych_6region_meta.csv", index=False)

    n_psych_fdr05 = int((psych_meta_df["q_meta"] < 0.05).sum())
    print(
        f"  [Live 6-Region Psychiatric Replication] n_contrasts={len(psych_df)} "
        f"| 6-region DL meta pairs={len(psych_meta_df)} | meta FDR<0.05={n_psych_fdr05}"
    )

    summary = {
        "study_id": "102EvA_v3.0",
        "governance": GOVERNANCE_FLAGS,
        "seaad_4region_audit": {
            "regions": ["MTG", "AnG", "FI", "HIP"],
            "n_subclass_set_pairs": int(len(merged_seaad)),
            "n_lmm_fdr_lt_005": n_lmm_fdr05,
            "n_cluster_ols_fdr_lt_005": n_cl_fdr05,
            "n_tier2_dual_concordant": n_tier2,
            "astrocyte_glutamate_cycle": astro_glut[0] if astro_glut else bot_miss("ASTRO_GLUT_ABSENT"),
            "top10_lmm_hits": merged_seaad.head(10)[
                ["subclass", "gene_set", "n_regions", "n_donors", "z_lmm_frac", "q_lmm_frac", "camera_z", "camera_p", "concordance_tier"]
            ].to_dict("records"),
            "raw_s3_h5ad_streaming": bot_miss(
                "SEAAD_S3_RAW_MULTIGB_H5AD",
                "Multi-GB SEA-AD S3 single-nucleus .h5ad archives (>15 GB) exceed sandbox VM disk; full Colab streaming cell preserved in 102E_vNext_All_Scripts.ipynb.",
            ),
        },
        "psych_6region_live_replication": {
            "cohorts": ["GSE53987 (PFC_BA46, HIP, STR)", "GSE80655 (DLPFC, AnCg, nAcc)"],
            "n_region_disorder_module_tests": int(len(psych_df)),
            "n_meta_tests": int(len(psych_meta_df)),
            "n_meta_fdr_lt_005": n_psych_fdr05,
            "top10_meta_hits": psych_meta_df.head(10).to_dict("records"),
        },
    }
    write_strict_json(out_dir / "102EvA_v3_summary.json", summary)
    return summary
