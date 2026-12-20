"""
Programme 083H — AXIS III: Epigenomic Regulation & Chromatin Architecture (083HvH, 083HvI, 083HvJ)
Uses live GSE113957 (133 human fibroblast donors with chr/start/end/Length),
GSE268487 (Proliferating vs Quiescent vs Replicative Senescent fibroblasts),
GSE262856 (MRC5 Bleo/RAS/PDL senescence), CellAge signatures1.csv, and GSE164471.
"""
from __future__ import annotations

import io
import re
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .core_083h import (
    BotMissRegistry,
    LEGACY_MODULES_108I,
    MODULES_083H,
    bh_fdr,
    bootstrap_ols_slope,
    log2_cpm,
    score_module_matrix,
    write_strict_json,
)

# Approximate GRCh37/38 human chromosome lengths (Mb) for exact telomere-end distance
CHR_LEN_BP: Dict[str, int] = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555,
    "chr5": 181538259, "chr6": 170805979, "chr7": 159345973, "chr8": 145138636,
    "chr9": 138394717, "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
    "chr13": 114364328, "chr14": 107043718, "chr15": 101991189, "chr16": 90338345,
    "chr17": 83257441, "chr18": 80373285, "chr19": 58617616, "chr20": 64444167,
    "chr21": 46709983, "chr22": 50818468, "chrX": 156040895, "chrY": 57227415,
}


def load_gse113957(cache: Path) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Load GSE113957_fpkm.txt.gz -> (log2_expr_by_symbol, sample_meta, gene_coords)."""
    df = pd.read_csv(cache / "GSE113957_fpkm.txt.gz", sep="\t", low_memory=False)
    sample_cols = [c for c in df.columns if re.search(r"_\d+yr_", str(c))]
    syms = df["Annotation/Divergence"].astype(str).str.split("|").str[0].str.upper()

    coords = pd.DataFrame({
        "symbol": syms,
        "chr": df["chr"].astype(str),
        "start": pd.to_numeric(df["start"], errors="coerce"),
        "end": pd.to_numeric(df["end"], errors="coerce"),
        "length": pd.to_numeric(df["Length"], errors="coerce"),
    })

    mat = df[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    mat.index = syms
    expr_sym = np.log2(mat[mat.index != ""].groupby(level=0).mean() + 1.0)

    # Keep first coordinate per symbol
    coords = coords[coords["symbol"] != ""].drop_duplicates(subset=["symbol"]).set_index("symbol")

    meta_rows = []
    for c in sample_cols:
        m = re.search(r"_(\d+)yr_([^_]+)", c)
        age = float(m.group(1)) if m else np.nan
        sex = m.group(2) if m else "Unknown"
        meta_rows.append({"sample": c, "age_yr": age, "sex_male": 1.0 if sex.lower() == "male" else 0.0})
    meta = pd.DataFrame(meta_rows).set_index("sample")
    return expr_sym, meta, coords


def run_axis3(cache_dir: str | Path, out_dir: str | Path, bot_miss: BotMissRegistry) -> Dict[str, Any]:
    cache = Path(cache_dir)
    out = Path(out_dir)

    expr113, meta113, coords113 = load_gse113957(cache)
    ages113_dec = meta113["age_yr"].values / 10.0

    # ------------------------------------------------------------------
    # 083HvH: Organism-Wide Chromatin-Transcription Discordance
    # ------------------------------------------------------------------
    primary_axes = {
        "A08_Nuclear_Lamina": LEGACY_MODULES_108I["A08_Nuclear_Lamina"],
        "A16_OXPHOS": LEGACY_MODULES_108I["A16_OXPHOS"],
        "A01_DNA_Repair_HR": LEGACY_MODULES_108I["A01_Homologous_Recombination"],
        "A28_Cellular_Senescence": LEGACY_MODULES_108I["A28_Cellular_Senescence"],
        "A19_Proteostasis_CCT": LEGACY_MODULES_108I["A19_Chaperonin_CCT"],
        "A22_Calcium_Handling": LEGACY_MODULES_108I["A22_Calcium_Handling"],
        "A29_Chromatin_Maintenance": LEGACY_MODULES_108I["A29_Chromatin_Maintenance"],
        "H08_CHROMATIN_ARCHITECTURE": MODULES_083H["H08_CHROMATIN_ARCHITECTURE"]["genes"],
    }

    hvh_rows = []
    # Coupling between A29_Chromatin_Maintenance and each downstream axis in GSE113957
    chrom_sc, _ = score_module_matrix(expr113, LEGACY_MODULES_108I["A29_Chromatin_Maintenance"])
    for ax_name, genes in primary_axes.items():
        sc, matched = score_module_matrix(expr113, genes)
        ols = bootstrap_ols_slope(ages113_dec, sc.values, n_boot=1000, seed=20261223)
        # Young (<40y) vs Old (>=65y) coupling with A29_Chromatin_Maintenance
        y_mask = meta113["age_yr"].values < 40
        o_mask = meta113["age_yr"].values >= 65
        r_young = float(stats.pearsonr(chrom_sc.values[y_mask], sc.values[y_mask])[0]) if y_mask.sum() >= 5 else None
        r_old = float(stats.pearsonr(chrom_sc.values[o_mask], sc.values[o_mask])[0]) if o_mask.sum() >= 5 else None
        hvh_rows.append({
            "cohort": "GSE113957_Human_Fibroblasts",
            "axis": ax_name,
            "n_donors": ols["n"],
            "n_genes": len(matched),
            "beta_rna_per_decade": ols["beta"],
            "ci95_lo": ols["ci95"][0],
            "ci95_hi": ols["ci95"][1],
            "p_rna_age": ols["p"],
            "r_with_A29_young": r_young,
            "r_with_A29_old": r_old,
            "delta_r_chromatin_coupling": (r_old - r_young) if (r_young is not None and r_old is not None) else None,
        })

    hvh_df = pd.DataFrame(hvh_rows)
    hvh_df["bh_fdr"] = bh_fdr(hvh_df["p_rna_age"].tolist())
    (out / "083HvH").mkdir(parents=True, exist_ok=True)
    hvh_df.to_csv(out / "083HvH" / "083HvH_chromatin_rna_axis_trajectories.csv", index=False)

    bm_epiage = bot_miss.add(
        "083HvH", "PROCESSED_MATRIX_NOT_PUBLICLY_STAGED",
        "GSE288730 (EpiAge scATAC) & GSE247719 (PanSci 21.8M-cell H5AD)",
        "Multi-GB scATAC/snRNA matrices (80-250 GB Profile P3) exceed sandbox VM; staged in Colab Pro Stage-2. RNA chromatin-axis trajectories completed on GSE113957 (n=133).",
    )
    hvh_summary = {
        "study_id": "083HvH",
        "title": "Organism-Wide Chromatin-Transcription Discordance",
        "status": "COMPLETED_RNA_PROXY_WITH_STAGE2_ATAC_BOUNDARY",
        "enter_genomics_algorithms_used": ["ALG-H05_multimodal_concordance", "Bootstrap_OLS_Age_Slopes", "BH_FDR"],
        "dataset": "GSE113957 (n=133 human fibroblast donors, ages 1-96 yr)",
        "n_axes_tested": int(len(hvh_df)),
        "axis_trajectories": hvh_rows,
        "interpretation_ceiling": "Transcriptional coupling with A29_Chromatin_Maintenance is a candidate regulatory buffering proxy, not direct scATAC peak accessibility.",
        "bot_miss": [bm_epiage],
    }
    write_strict_json(out / "083HvH" / "083HvH_summary.json", hvh_summary)

    # ------------------------------------------------------------------
    # 083HvI: Nuclear Lamina, Subtelomeric Architecture & Regulatory Instability
    # ALG-H06: Genomic-region matched enrichment (<1 Mb, 1-5 Mb vs >5 Mb internal)
    # ------------------------------------------------------------------
    shared_g = expr113.index.intersection(coords113.index)
    # Filter to expressed genes (mean log2FPKM > 0.5) on canonical chromosomes
    mean_expr = expr113.loc[shared_g].mean(axis=1)
    keep = shared_g[(mean_expr > 0.5) & (coords113.loc[shared_g, "chr"].isin(CHR_LEN_BP.keys()))]

    sub_e = expr113.loc[keep].values  # (G, N)
    x_age = ages113_dec - np.mean(ages113_dec)
    denom = float(np.sum(x_age**2))
    y_cent = sub_e - np.mean(sub_e, axis=1, keepdims=True)
    slopes = (y_cent @ x_age) / denom
    # Also compute age-related variance ratio (Old >=65 vs Young <40)
    y_m = meta113["age_yr"].values < 40
    o_m = meta113["age_yr"].values >= 65
    var_y = np.var(sub_e[:, y_m], axis=1, ddof=1) + 1e-6
    var_o = np.var(sub_e[:, o_m], axis=1, ddof=1) + 1e-6
    log2_vr = np.log2(var_o / var_y)

    cdf = coords113.loc[keep].copy()
    cdf["chr_len"] = cdf["chr"].map(CHR_LEN_BP)
    mid = 0.5 * (cdf["start"].values + cdf["end"].values)
    dist_tel_mb = np.minimum(mid, np.maximum(0.0, cdf["chr_len"].values - mid)) / 1e6
    cdf["dist_tel_mb"] = dist_tel_mb
    cdf["region_bin"] = np.where(dist_tel_mb < 1.0, "Subtelomeric_<1Mb",
                        np.where(dist_tel_mb < 5.0, "Subtelomeric_1_5Mb", "Internal_>5Mb"))
    cdf["abs_age_slope"] = np.abs(slopes)
    cdf["age_slope"] = slopes
    cdf["log2_var_ratio_old_vs_young"] = log2_vr
    cdf["mean_log2_fpkm"] = mean_expr.loc[keep].values
    cdf["log10_length"] = np.log10(np.maximum(100.0, cdf["length"].fillna(1000.0).values))

    # Covariate-adjusted regression: abs_age_slope ~ I(<1Mb) + I(1-5Mb) + mean_expr + log10_length
    is_lt1 = (cdf["region_bin"] == "Subtelomeric_<1Mb").astype(float).values
    is_1_5 = (cdf["region_bin"] == "Subtelomeric_1_5Mb").astype(float).values
    X_reg = np.column_stack([np.ones(len(cdf)), is_lt1, is_1_5, cdf["mean_log2_fpkm"].values, cdf["log10_length"].values])
    # Fit for both |age_slope| and log2_var_ratio
    def _fit_ols(X, y):
        b, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
        res = y - X @ b
        dof = len(y) - X.shape[1]
        se = np.sqrt(np.diag((np.sum(res**2) / dof) * np.linalg.pinv(X.T @ X)))
        p = 2 * (1 - stats.t.cdf(np.abs(b / se), df=dof))
        return b, se, p

    b_slp, se_slp, p_slp = _fit_ols(X_reg, cdf["abs_age_slope"].values)
    b_vr, se_vr, p_vr = _fit_ols(X_reg, cdf["log2_var_ratio_old_vs_young"].values)

    bin_summary = cdf.groupby("region_bin").agg(
        n_genes=("age_slope", "count"),
        mean_abs_age_slope=("abs_age_slope", "mean"),
        mean_signed_age_slope=("age_slope", "mean"),
        mean_log2_var_ratio=("log2_var_ratio_old_vs_young", "mean"),
        mean_log2_fpkm=("mean_log2_fpkm", "mean"),
    ).reset_index()
    (out / "083HvI").mkdir(parents=True, exist_ok=True)
    bin_summary.to_csv(out / "083HvI" / "083HvI_subtelomeric_genomic_enrichment.csv", index=False)

    hvi_summary = {
        "study_id": "083HvI",
        "title": "Nuclear Lamina, Subtelomeric Architecture and Regulatory Instability",
        "status": "COMPLETED_EMPIRICAL",
        "enter_genomics_algorithms_used": ["ALG-H06_genomic_region_matched_enrichment"],
        "dataset": "GSE113957 (n=133 human fibroblast donors, expressed genes with genomic coordinates)",
        "n_genes_evaluated": int(len(cdf)),
        "region_bin_summary": bin_summary.to_dict(orient="records"),
        "adjusted_abs_age_slope_model": {
            "beta_lt1Mb_vs_internal": float(b_slp[1]), "se_lt1Mb": float(se_slp[1]), "p_lt1Mb": float(p_slp[1]),
            "beta_1_5Mb_vs_internal": float(b_slp[2]), "se_1_5Mb": float(se_slp[2]), "p_1_5Mb": float(p_slp[2]),
            "covariates": ["baseline_mean_log2_fpkm", "log10_gene_length"],
        },
        "adjusted_variance_instability_model": {
            "beta_lt1Mb_vs_internal": float(b_vr[1]), "se_lt1Mb": float(se_vr[1]), "p_lt1Mb": float(p_vr[1]),
            "beta_1_5Mb_vs_internal": float(b_vr[2]), "se_1_5Mb": float(se_vr[2]), "p_1_5Mb": float(p_vr[2]),
        },
        "interpretation_ceiling": "Positional genomic enrichment does not directly prove physical nuclear-lamina detachment or telomere shortening.",
        "bot_miss": [],
    }
    write_strict_json(out / "083HvI" / "083HvI_summary.json", hvi_summary)

    # ------------------------------------------------------------------
    # 083HvJ: Distinguishing Cellular Senescence from Inflammatory & Quiescent States
    # ALG-H07: Signature-specificity variance decomposition
    # ------------------------------------------------------------------
    # Load CellAge curated overexpression senescence signature
    with zipfile.ZipFile(cache / "cellage_sig.zip") as z:
        cellage_df = pd.read_csv(io.BytesIO(z.read("signatures1.csv")), sep=";")
    if cellage_df.shape[1] == 1:
        with zipfile.ZipFile(cache / "cellage_sig.zip") as z:
            cellage_df = pd.read_csv(io.BytesIO(z.read("signatures1.csv")))
    sym_col = next((c for c in cellage_df.columns if "symbol" in c.lower() or "gene" in c.lower()), cellage_df.columns[0])
    dir_col = next((c for c in cellage_df.columns if "over" in c.lower() or "dir" in c.lower() or "effect" in c.lower() or "sen" in c.lower()), None)
    if dir_col:
        cellage_up = cellage_df[cellage_df[dir_col].astype(str).str.contains("over|up|induc", case=False, na=False)][sym_col].astype(str).str.upper().tolist()
    else:
        cellage_up = cellage_df[sym_col].astype(str).str.upper().tolist()[:150]
    if len(cellage_up) < 10:
        cellage_up = cellage_df[sym_col].astype(str).str.upper().tolist()[:150]

    # 1) GSE262856 MRC5 Senescence (Bleo, Bleo+RAS, PDL30..PDL75)
    df262 = pd.read_csv(cache / "GSE262856_MRC5_Senescence.txt.gz", sep="\t")
    syms262 = df262["Gene Symbol"].astype(str).str.strip().str.strip("'").str.upper()
    rc_cols = [c for c in df262.columns if "Read Count" in c]
    c262 = df262[rc_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    c262.index = syms262
    e262 = log2_cpm(c262[c262.index != ""].groupby(level=0).sum())

    # 2) Variance partitioning (ALG-H07) on BOTH GSE262856 (n=21 MRC5 conditions) and GSE113957 (n=133 human fibroblasts)
    def _decompose_senescence(expr_mat: pd.DataFrame, cohort_label: str) -> List[Dict[str, Any]]:
        sc_prolif, _ = score_module_matrix(expr_mat, LEGACY_MODULES_108I["A27_Cellular_Proliferation"])
        sc_inflam, _ = score_module_matrix(expr_mat, LEGACY_MODULES_108I["A26_Inflammatory_Signaling"])
        out_rows = []
        for sig_name, sig_genes in [("A28_Cellular_Senescence", LEGACY_MODULES_108I["A28_Cellular_Senescence"]), ("CellAge_Overexpressed", cellage_up)]:
            sc_sen, matched = score_module_matrix(expr_mat, sig_genes)
            valid = np.isfinite(sc_sen) & np.isfinite(sc_prolif) & np.isfinite(sc_inflam)
            y = sc_sen.values[valid]
            p_v = sc_prolif.values[valid]
            i_v = sc_inflam.values[valid]
            if len(y) < 6:
                continue
            r2_prolif = float(stats.pearsonr(y, p_v)[0] ** 2)
            r2_inflam = float(stats.pearsonr(y, i_v)[0] ** 2)
            X = np.column_stack([np.ones(len(y)), p_v, i_v])
            b, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
            yhat = X @ b
            r2_joint = float(1.0 - np.sum((y - yhat) ** 2) / max(1e-12, np.sum((y - y.mean()) ** 2)))
            resid_var_frac = float(max(0.0, 1.0 - r2_joint))
            out_rows.append({
                "cohort": cohort_label,
                "signature": sig_name,
                "n_samples": int(len(y)),
                "n_genes_matched": len(matched),
                "r2_cell_cycle_A27": r2_prolif,
                "r2_inflammation_A26": r2_inflam,
                "r2_joint_confounders": r2_joint,
                "residual_senescence_specific_frac": resid_var_frac,
            })
        return out_rows

    hvj_rows = _decompose_senescence(e262, "GSE262856_MRC5_Senescence") + _decompose_senescence(expr113, "GSE113957_Human_Fibroblasts")

    # Also quantify Quiescence vs Senescence DE overlap in GSE268487 (sen_pro_out vs qui_pro_out)
    sen_de = pd.read_csv(cache / "GSE268487_sen_pro_out.txt.gz", sep=r"\s+", skiprows=1)
    qui_de = pd.read_csv(cache / "GSE268487_qui_pro_out.txt.gz", sep=r"\s+", skiprows=1)
    shared_de = sen_de.index.intersection(qui_de.index)
    r_sen_qui, p_sen_qui = stats.spearmanr(sen_de.loc[shared_de, "logFC"], qui_de.loc[shared_de, "logFC"])
    sen_up = set(sen_de[(sen_de["FDR"] < 0.05) & (sen_de["logFC"] > 1.0)].index)
    qui_up = set(qui_de[(qui_de["FDR"] < 0.05) & (qui_de["logFC"] > 1.0)].index)
    jacc_up = len(sen_up & qui_up) / max(1, len(sen_up | qui_up))
    frac_sen_shared_with_qui = len(sen_up & qui_up) / max(1, len(sen_up))

    hvj_df = pd.DataFrame(hvj_rows)
    (out / "083HvJ").mkdir(parents=True, exist_ok=True)
    hvj_df.to_csv(out / "083HvJ" / "083HvJ_senescence_specificity_decomposition.csv", index=False)

    hvj_summary = {
        "study_id": "083HvJ",
        "title": "Distinguishing Cellular Senescence from Inflammatory and Quiescent States",
        "status": "COMPLETED_EMPIRICAL",
        "enter_genomics_algorithms_used": ["ALG-H07_signature_specificity_decomposition"],
        "datasets": ["GSE268487 (Proliferating/Quiescent/Senescent DE)", "GSE262856 (MRC5 Senescence)", "GSE113957 (Human Fibroblasts n=133)", "HAGR CellAge"],
        "variance_decomposition": hvj_rows,
        "quiescence_vs_senescence_overlap_GSE268487": {
            "n_shared_genes": int(len(shared_de)),
            "spearman_rho_logFC_sen_vs_qui": float(r_sen_qui),
            "p_value": float(p_sen_qui),
            "n_sen_up_fdr05_lfc1": len(sen_up),
            "n_qui_up_fdr05_lfc1": len(qui_up),
            "n_overlap_up": len(sen_up & qui_up),
            "frac_senescence_up_shared_with_quiescence": float(frac_sen_shared_with_qui),
            "jaccard_up": float(jacc_up),
        },
        "interpretation_ceiling": "A high senescence expression score must not be equated with a count of senescent cells.",
        "bot_miss": [],
    }
    write_strict_json(out / "083HvJ" / "083HvJ_summary.json", hvj_summary)

    return {"083HvH": hvh_summary, "083HvI": hvi_summary, "083HvJ": hvj_summary}
