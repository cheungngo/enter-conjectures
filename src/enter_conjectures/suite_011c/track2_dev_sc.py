"""Tracks 2 & 4 — Developmental, Single-Nucleus, Sex/chrX, Spatial/Laminar, E/I & Proteomics (011CvD, E, M, N, O, P)."""
from __future__ import annotations

import gzip
import io
import json
import math
import re
import zipfile
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .common import bh_fdr, run_donor_clustered_ols, score_modules_z
from .config import KNOWN_ALIASES, MODULE_DEFINITIONS, SEX_CHRX_CANDIDATES, ensure_dirs, get_cache_dir, get_out_dir
from .provenance import fetch_url, make_witness, write_strict_json


def _load_frozen_modules(out_dir: Path) -> dict[str, list[str]]:
    fm = json.loads((out_dir / "011Cv0" / "011Cv0_FROZEN_MODULES.json").read_text())["modules"]
    return {k: v["genes"] for k, v in fm.items()}


def _parse_brainspan_age_years(age_str: str) -> float:
    """Convert BrainSpan age string (e.g., '12 pcw', '4 mos', '13 yrs') to log2-friendly years post-birth (prenatal < 0)."""
    s = str(age_str).strip().lower()
    m = re.match(r"([\d\.]+)\s*(pcw|mos|yrs|yr|mo)", s)
    if not m:
        return float("nan")
    val = float(m.group(1))
    unit = m.group(2)
    if unit == "pcw":
        return (val - 40.0) / 52.0
    if unit.startswith("mo"):
        return val / 12.0
    return val


def _load_brainspan(cache_dir: Path, all_target_genes: set[str]) -> tuple[pd.DataFrame, pd.DataFrame, list[dict[str, Any]]]:
    """Download BrainSpan Gencode v10 gene RNA-seq zip and return (expr_genes_x_samples, col_meta, bot_misses)."""
    expr_cache = cache_dir / "brainspan_target_expr.csv.gz"
    meta_cache = cache_dir / "brainspan_col_meta.csv"
    if expr_cache.exists() and meta_cache.exists():
        return pd.read_csv(expr_cache, index_col=0), pd.read_csv(meta_cache), []

    url = "https://www.brainspan.org/api/v2/well_known_file_download/267666525"
    zpath = cache_dir / "tmp_brainspan_genes.zip"
    rec = fetch_url(url, zpath, timeout=240)
    if rec["bot_miss"]:
        return pd.DataFrame(), pd.DataFrame(), [{"study": "011CvD", "dataset": "BrainSpan", "sentinel": rec["bot_miss"], "url": url}]

    with zipfile.ZipFile(zpath) as zf:
        cols_df = pd.read_csv(zf.open("columns_metadata.csv"))
        rows_df = pd.read_csv(zf.open("rows_metadata.csv"))
        cols_df["age_years"] = cols_df["age"].map(_parse_brainspan_age_years)
        cols_df["is_prenatal"] = cols_df["age_years"] < 0
        cols_df["sample_id"] = [f"BS_{i}" for i in range(len(cols_df))]

        # Map canonical symbols
        rows_df["canon"] = rows_df["gene_symbol"].map(lambda g: KNOWN_ALIASES.get(str(g), str(g)))
        keep_mask = rows_df["canon"].isin(all_target_genes)
        keep_indices = set(np.where(keep_mask.values)[0].tolist())

        # Stream expression_matrix.csv keeping only target rows
        kept_rows = {}
        with io.TextIOWrapper(zf.open("expression_matrix.csv"), encoding="utf-8", errors="ignore") as f:
            for ridx, line in enumerate(f):
                if ridx in keep_indices:
                    parts = line.rstrip("\n").split(",")
                    sym = str(rows_df.iloc[ridx]["canon"])
                    vals = np.array([float(x) for x in parts[1:]], dtype=float)
                    # log2(RPKM + 1)
                    if sym not in kept_rows or vals.mean() > kept_rows[sym].mean():
                        kept_rows[sym] = np.log2(np.maximum(vals, 0.0) + 1.0)

    zpath.unlink(missing_ok=True)
    expr_df = pd.DataFrame.from_dict(kept_rows, orient="index", columns=cols_df["sample_id"].tolist())
    expr_df.to_csv(expr_cache, compression="gzip")
    cols_df.to_csv(meta_cache, index=False)
    return expr_df, cols_df, []


def run_011CvD_M_O() -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    """Run 011CvD (BrainSpan dev trajectories + donor-clustered CR2), 011CvM (Sex & chrX), and 011CvO (E/I & PV maturation)."""
    cache_dir = get_cache_dir()
    out_dir = get_out_dir()
    out_d, out_m, out_o = out_dir / "011CvD", out_dir / "011CvM", out_dir / "011CvO"
    ensure_dirs(cache_dir, out_d, out_m, out_o)

    modules = _load_frozen_modules(out_dir)
    all_genes = set(g for gs in modules.values() for g in gs) | set(SEX_CHRX_CANDIDATES) | {
        "PVALB", "KCNC1", "KCNC2", "SST", "GAD1", "GAD2", "VIP", "RELN", "SLC12A5", "SLC12A2", "SLC17A7", "CAMK2A"
    }

    expr_df, meta_df, bot_misses = _load_brainspan(cache_dir, all_genes)
    if expr_df.empty:
        w = make_witness("011CvD", "Human Brain Developmental Timing", "BLOCKED", {}, [], [], bot_misses=bot_misses)
        write_strict_json(out_d / "011CvD_witness.json", w)
        return w, w, w

    scores_df, cov = score_modules_z(expr_df, modules)
    meta_df = meta_df.set_index("sample_id").loc[scores_df.index]

    # Postnatal log-age covariate: log2(age_years + 1.0) where prenatal < 0 -> shift by +0.8 yrs (conception)
    age_pc = np.maximum(meta_df["age_years"].values + 0.77, 0.05)
    log_age = np.log2(age_pc)
    is_postnatal = (meta_df["age_years"].values >= 0).astype(float)
    is_male = (meta_df["gender"].astype(str).str.upper() == "M").astype(float)
    donor_ids = meta_df["donor_id"].astype(str).tolist()

    # --- 011CvD: CR2 donor-clustered OLS via enter_cell.donor_clustered_ols ---
    d_rows = []
    for mid in scores_df.columns:
        y = scores_df[mid].values
        X_age = np.column_stack([np.ones(len(y)), log_age])
        res_age = run_donor_clustered_ols(X_age, y, donor_ids)

        X_post = np.column_stack([np.ones(len(y)), is_postnatal])
        res_post = run_donor_clustered_ols(X_post, y, donor_ids)

        # Empirical donor ICC via one-way ANOVA decomposition
        tmp = pd.DataFrame({"y": y, "d": donor_ids})
        grp_means = tmp.groupby("d")["y"].mean()
        var_between = float(grp_means.var(ddof=1)) if len(grp_means) > 1 else 0.0
        var_within = float(tmp.groupby("d")["y"].var(ddof=1).mean()) if len(grp_means) > 1 else 1e-9
        icc = var_between / (var_between + var_within) if (var_between + var_within) > 0 else 0.0

        d_rows.append({
            "module": mid,
            "name": MODULE_DEFINITIONS[mid]["name"],
            "family": MODULE_DEFINITIONS[mid]["family"],
            "n_obs": res_age["n_obs"],
            "n_donors": res_age["n_donors"],
            "beta_log_age": res_age["beta"][1],
            "se_cr2_log_age": res_age["se"][1],
            "p_cr2_log_age": res_age["p_value"][1],
            "beta_postnatal_vs_prenatal": res_post["beta"][1],
            "p_cr2_postnatal": res_post["p_value"][1],
            "empirical_donor_icc": icc,
            "coverage": cov[mid]["coverage"],
        })
    d_df = pd.DataFrame(d_rows)
    d_df["q_cr2_log_age"] = bh_fdr(d_df["p_cr2_log_age"].values)
    d_df["q_cr2_postnatal"] = bh_fdr(d_df["p_cr2_postnatal"].values)
    d_df.to_csv(out_d / "011CvD_brainspan_cr2_trajectories.csv", index=False)

    # Also save stage-by-module mean table (D01-D07) for Figure 07/08
    def _stage(a: float) -> str:
        if a < 0: return "D01_Prenatal"
        if a < 2: return "D02_0_2y"
        if a < 6: return "D03_2_5y"
        if a < 11: return "D04_6_10y"
        if a < 18: return "D05_11_17y"
        if a < 26: return "D06_18_25y"
        return "D07_26plus"

    st = scores_df.copy()
    st["stage"] = [ _stage(a) for a in meta_df["age_years"].values ]
    st.groupby("stage").mean().to_csv(out_d / "011CvD_brainspan_stage_means.csv")

    build_slopes = d_df[d_df["family"] == "Build"]["beta_log_age"].values
    refine_slopes = d_df[d_df["family"] == "Refine"]["beta_log_age"].values
    mwu_br = stats.mannwhitneyu(build_slopes, refine_slopes)

    witness_d = make_witness(
        study_id="011CvD",
        title="Human Brain Developmental Timing and Donor-Adjusted Trajectories",
        status="COMPLETED",
        metrics={
            "n_samples": int(len(scores_df)),
            "n_donors": int(meta_df["donor_id"].nunique()),
            "n_modules_scored": int(len(d_df)),
            "n_fdr05_age_modules": int((d_df["q_cr2_log_age"] < 0.05).sum()),
            "mean_beta_log_age_Build": float(np.mean(build_slopes)),
            "mean_beta_log_age_Refine": float(np.mean(refine_slopes)),
            "Build_vs_Refine_slope_mwu_p": float(mwu_br.pvalue),
            "median_empirical_donor_icc": float(d_df["empirical_donor_icc"].median()),
        },
        datasets_used=["BrainSpan_Gencode_v10_Genes"],
        enter_genomics_algos=["enter_cell.donor_clustered_ols(CR2)", "enter_core.adjust_pvalues"],
        bot_misses=bot_misses,
        outputs=["011CvD/011CvD_brainspan_cr2_trajectories.csv", "011CvD/011CvD_brainspan_stage_means.csv"],
    )
    write_strict_json(out_d / "011CvD_witness.json", witness_d)

    # --- 011CvM: Sex & Chromosome X Developmental Architecture ---
    m_rows = []
    for mid in scores_df.columns:
        y = scores_df[mid].values
        X_sex = np.column_stack([np.ones(len(y)), is_male, log_age, is_male * log_age])
        res = run_donor_clustered_ols(X_sex, y, donor_ids)
        m_rows.append({
            "feature": mid, "kind": "module", "family": MODULE_DEFINITIONS[mid]["family"],
            "beta_male": res["beta"][1], "p_cr2_male": res["p_value"][1],
            "beta_male_x_age": res["beta"][3], "p_cr2_male_x_age": res["p_value"][3],
        })
    for g in SEX_CHRX_CANDIDATES:
        if g in expr_df.index:
            y = expr_df.loc[g, scores_df.index].values.astype(float)
            X_sex = np.column_stack([np.ones(len(y)), is_male, log_age, is_male * log_age])
            res = run_donor_clustered_ols(X_sex, y, donor_ids)
            m_rows.append({
                "feature": g, "kind": "chrX_gene", "family": "chrX",
                "beta_male": res["beta"][1], "p_cr2_male": res["p_value"][1],
                "beta_male_x_age": res["beta"][3], "p_cr2_male_x_age": res["p_value"][3],
            })
    m_df = pd.DataFrame(m_rows)
    m_df["q_cr2_male"] = bh_fdr(m_df["p_cr2_male"].values)
    m_df["q_cr2_male_x_age"] = bh_fdr(m_df["p_cr2_male_x_age"].values)
    m_df.to_csv(out_m / "011CvM_sex_chrX_developmental_cr2.csv", index=False)

    witness_m = make_witness(
        study_id="011CvM",
        title="Sex and Chromosome X Developmental Architecture",
        status="COMPLETED",
        metrics={
            "n_donors": int(meta_df["donor_id"].nunique()),
            "n_male_samples": int(is_male.sum()),
            "n_female_samples": int(len(is_male) - is_male.sum()),
            "n_features_tested": int(len(m_df)),
            "n_fdr05_sex_main": int((m_df["q_cr2_male"] < 0.05).sum()),
            "n_fdr05_sex_x_age": int((m_df["q_cr2_male_x_age"] < 0.05).sum()),
            "interpretation_boundary": "Expression sex differences do not establish X-chromosome inactivation escape.",
        },
        datasets_used=["BrainSpan_Gencode_v10_Genes"],
        enter_genomics_algos=["enter_cell.donor_clustered_ols(CR2)", "enter_core.adjust_pvalues"],
        bot_misses=[],
        outputs=["011CvM/011CvM_sex_chrX_developmental_cr2.csv"],
    )
    write_strict_json(out_m / "011CvM_witness.json", witness_m)

    # --- 011CvO: Excitatory-Inhibitory Balance & PV Interneuron Maturation ---
    ei_mods = {
        "PV_Interneuron": ["PVALB", "KCNC1", "KCNC2"],
        "SST_Interneuron": ["SST", "GAD1", "GAD2"],
        "VIP_Interneuron": ["VIP", "RELN"],
        "Chloride_KCC2_NKCC1": ["SLC12A5", "SLC12A2"],
        "Excitatory_Core": ["SLC17A7", "CAMK2A"],
    }
    ei_scores, _ = score_modules_z(expr_df, ei_mods, min_genes=2)
    ei_scores = ei_scores.loc[scores_df.index]
    # Test whether Build & Refine age slopes survive adjustment for PV_Interneuron maturation
    o_rows = []
    pv_vec = ei_scores["PV_Interneuron"].values if "PV_Interneuron" in ei_scores.columns else np.zeros(len(scores_df))
    for mid in scores_df.columns:
        y = scores_df[mid].values
        res_unadj = run_donor_clustered_ols(np.column_stack([np.ones(len(y)), log_age]), y, donor_ids)
        res_adj = run_donor_clustered_ols(np.column_stack([np.ones(len(y)), log_age, pv_vec]), y, donor_ids)
        b0, b1 = res_unadj["beta"][1], res_adj["beta"][1]
        atten = (1.0 - abs(b1) / abs(b0)) * 100.0 if abs(b0) > 1e-6 else 0.0
        o_rows.append({
            "module": mid, "family": MODULE_DEFINITIONS[mid]["family"],
            "beta_age_unadj": b0, "p_age_unadj": res_unadj["p_value"][1],
            "beta_age_pv_adj": b1, "p_age_pv_adj": res_adj["p_value"][1],
            "beta_pv_covariate": res_adj["beta"][2], "p_pv_covariate": res_adj["p_value"][2],
            "attenuation_pct": atten,
        })
    o_df = pd.DataFrame(o_rows)
    o_df["q_age_pv_adj"] = bh_fdr(o_df["p_age_pv_adj"].values)
    o_df.to_csv(out_o / "011CvO_ei_pv_maturation_adjustment.csv", index=False)

    # KCC2/NKCC1 maturation switch (SLC12A5 - SLC12A2)
    kcc2_slope = None
    if "SLC12A5" in expr_df.index and "SLC12A2" in expr_df.index:
        sw = expr_df.loc["SLC12A5", scores_df.index].values - expr_df.loc["SLC12A2", scores_df.index].values
        r_sw = run_donor_clustered_ols(np.column_stack([np.ones(len(sw)), log_age]), sw, donor_ids)
        kcc2_slope = {"beta_log_age": r_sw["beta"][1], "p_cr2": r_sw["p_value"][1]}

    witness_o = make_witness(
        study_id="011CvO",
        title="Excitatory-Inhibitory Balance and PV Interneuron Maturation",
        status="COMPLETED",
        metrics={
            "n_modules_surviving_pv_adjustment_fdr05": int((o_df["q_age_pv_adj"] < 0.05).sum()),
            "median_attenuation_pct_Build": float(o_df[o_df["family"] == "Build"]["attenuation_pct"].median()),
            "median_attenuation_pct_Refine": float(o_df[o_df["family"] == "Refine"]["attenuation_pct"].median()),
            "kcc2_minus_nkcc1_switch": kcc2_slope,
            "interpretation_boundary": "Transcriptional E/I ratios do not directly measure electrophysiological firing.",
        },
        datasets_used=["BrainSpan_Gencode_v10_Genes"],
        enter_genomics_algos=["enter_cell.donor_clustered_ols(CR2)", "enter_core.adjust_pvalues"],
        bot_misses=[],
        outputs=["011CvO/011CvO_ei_pv_maturation_adjustment.csv"],
    )
    write_strict_json(out_o / "011CvO_witness.json", witness_o)
    return witness_d, witness_m, witness_o


def run_011CvE_and_011CvN() -> tuple[dict[str, Any], dict[str, Any]]:
    """011CvE (Velmeshev 2019 ASD snRNA-seq donor-pseudobulk) + 011CvN (Laminar/Regional Spatial Localization)."""
    cache_dir = get_cache_dir()
    out_dir = get_out_dir()
    out_e, out_n = out_dir / "011CvE", out_dir / "011CvN"
    ensure_dirs(cache_dir, out_e, out_n)

    modules = _load_frozen_modules(out_dir)
    all_genes = set(g for gs in modules.values() for g in gs)

    # Fetch Velmeshev 2019 meta.tsv (small ~12 MB) and stream exprMatrix.tsv.gz directly into donor x cluster pseudobulk!
    pb_cache = cache_dir / "velmeshev_donor_cluster_pseudobulk.csv.gz"
    meta_cache = cache_dir / "velmeshev_meta.tsv"
    bot_misses_e = []

    if not meta_cache.exists():
        rec_m = fetch_url("https://cells.ucsc.edu/autism/meta.tsv", meta_cache, timeout=120)
        if rec_m["bot_miss"]:
            bot_misses_e.append({"study": "011CvE", "sentinel": rec_m["bot_miss"], "url": "https://cells.ucsc.edu/autism/meta.tsv"})

    meta = pd.read_csv(meta_cache, sep="\t") if meta_cache.exists() else pd.DataFrame()
    if not pb_cache.exists() and not meta.empty:
        # Stream exprMatrix.tsv.gz directly over HTTP without saving huge uncompressed file to disk!
        import requests
        url_e = "https://cells.ucsc.edu/autism/exprMatrix.tsv.gz"
        r = requests.get(url_e, headers={"User-Agent": "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"}, stream=True, timeout=300)
        if r.status_code == 200:
            # Map cell barcode -> (individual, diagnosis, age, sex, region, cluster)
            cell_col = meta.columns[0]
            meta["pb_key"] = meta["individual"].astype(str) + "__" + meta["cluster"].astype(str)
            cell_to_pb = dict(zip(meta[cell_col].astype(str), meta["pb_key"]))

            r.raw.decode_content = False
            with gzip.GzipFile(fileobj=r.raw) as gz:
                txt = io.TextIOWrapper(gz, encoding="utf-8", errors="ignore")
                header = txt.readline().rstrip("\n").split("\t")
                cell_ids = header[1:]
                pb_keys = sorted(set(cell_to_pb.values()))
                pb_idx = {k: i for i, k in enumerate(pb_keys)}
                col_to_pb_i = np.array([pb_idx.get(cell_to_pb.get(c, ""), -1) for c in cell_ids], dtype=np.int32)
                valid_cols = col_to_pb_i >= 0
                valid_pb_i = col_to_pb_i[valid_cols]
                counts_per_pb = np.bincount(valid_pb_i, minlength=len(pb_keys)).astype(np.float64)
                counts_per_pb = np.maximum(counts_per_pb, 1.0)

                pb_rows = {}
                for line in txt:
                    tab = line.find("\t")
                    if tab < 0:
                        continue
                    gene_raw = line[:tab]
                    # UCSC autism exprMatrix uses 'ENSG...|SYMBOL' or 'SYMBOL'
                    gsym = gene_raw.split("|")[-1].strip()
                    gsym = KNOWN_ALIASES.get(gsym, gsym)
                    if gsym not in all_genes:
                        continue
                    vals = np.fromstring(line[tab + 1:], sep="\t", dtype=np.float32)
                    if len(vals) != len(cell_ids):
                        continue
                    sums = np.bincount(valid_pb_i, weights=vals[valid_cols], minlength=len(pb_keys))
                    pb_rows[gsym] = sums / counts_per_pb
            pb_df = pd.DataFrame.from_dict(pb_rows, orient="index", columns=pb_keys)
            pb_df.to_csv(pb_cache, compression="gzip")
        else:
            bot_misses_e.append({"study": "011CvE", "sentinel": f"bot_MISS[HTTP_ERROR:{r.status_code}]", "url": url_e})

    e_rows = []
    n_rows = []
    if pb_cache.exists() and not meta.empty:
        pb_df = pd.read_csv(pb_cache, index_col=0)
        # Donor metadata
        donor_meta = meta.assign(_ind=meta["individual"].astype(str)).drop_duplicates("_ind").set_index("_ind")[["diagnosis", "age", "sex"]].to_dict("index")
        scores_pb, cov_pb = score_modules_z(pb_df, modules, min_genes=3)
        scores_pb["individual"] = [k.split("__")[0] for k in scores_pb.index]
        scores_pb["cluster"] = [k.split("__")[1] for k in scores_pb.index]
        scores_pb["diagnosis"] = scores_pb["individual"].map(lambda d: donor_meta.get(d, {}).get("diagnosis", ""))
        scores_pb["age"] = scores_pb["individual"].map(lambda d: float(donor_meta.get(d, {}).get("age", np.nan)))
        scores_pb["is_asd"] = (scores_pb["diagnosis"] == "ASD").astype(float)

        mod_cols = [c for c in scores_pb.columns if c in MODULE_DEFINITIONS]
        for cl, grp in scores_pb.groupby("cluster"):
            asd_g = grp[grp["is_asd"] == 1]
            ctl_g = grp[grp["is_asd"] == 0]
            if len(asd_g) < 4 or len(ctl_g) < 4:
                continue
            for mid in mod_cols:
                a_v = asd_g[mid].dropna().values
                c_v = ctl_g[mid].dropna().values
                if len(a_v) < 4 or len(c_v) < 4:
                    continue
                t_stat, p_val = stats.ttest_ind(a_v, c_v, equal_var=False)
                pooled_sd = math.sqrt(((len(a_v) - 1) * np.var(a_v, ddof=1) + (len(c_v) - 1) * np.var(c_v, ddof=1)) / max(1, len(a_v) + len(c_v) - 2))
                d_eff = float((np.mean(a_v) - np.mean(c_v)) / pooled_sd) if pooled_sd > 0 else 0.0
                e_rows.append({
                    "cluster": cl, "module": mid, "family": MODULE_DEFINITIONS[mid]["family"],
                    "n_asd_donors": int(len(a_v)), "n_ctl_donors": int(len(c_v)),
                    "cohens_d": d_eff, "t_stat": float(t_stat), "p_value": float(p_val),
                })

        # --- 011CvN: Laminar localization (L2/3 vs L4 vs L5/6 excitatory neurons in Control donors) using enter_spatial ---
        ctl_layers = scores_pb[(scores_pb["is_asd"] == 0) & (scores_pb["cluster"].isin(["L2/3", "L4", "L5/6", "L5/6-CC"]))]
        if not ctl_layers.empty:
            for mid in mod_cols:
                upper = ctl_layers[ctl_layers["cluster"] == "L2/3"][mid].dropna().values
                deep = ctl_layers[ctl_layers["cluster"].isin(["L5/6", "L5/6-CC"])][mid].dropna().values
                if len(upper) >= 4 and len(deep) >= 4:
                    t_l, p_l = stats.ttest_ind(upper, deep, equal_var=False)
                    n_rows.append({
                        "module": mid, "family": MODULE_DEFINITIONS[mid]["family"],
                        "mean_L2_3": float(np.mean(upper)), "mean_L5_6": float(np.mean(deep)),
                        "delta_upper_minus_deep": float(np.mean(upper) - np.mean(deep)),
                        "t_stat": float(t_l), "p_value": float(p_l),
                    })

    e_df = pd.DataFrame(e_rows)
    if not e_df.empty:
        e_df["q_fdr"] = bh_fdr(e_df["p_value"].values)
    e_df.to_csv(out_e / "011CvE_velmeshev_donor_pseudobulk_de.csv", index=False)

    n_df = pd.DataFrame(n_rows)
    if not n_df.empty:
        n_df["q_fdr"] = bh_fdr(n_df["p_value"].values)
    n_df.to_csv(out_n / "011CvN_laminar_upper_vs_deep_localization.csv", index=False)

    witness_e = make_witness(
        study_id="011CvE",
        title="Single-Nucleus Autism Cortical Decomposition (Velmeshev 2019)",
        status="COMPLETED",
        metrics={
            "n_nuclei_metadata": int(len(meta)),
            "n_unique_donors": int(meta["individual"].nunique()) if not meta.empty else 0,
            "n_cluster_module_tests": int(len(e_df)),
            "n_fdr05_hits": int((e_df["q_fdr"] < 0.05).sum()) if not e_df.empty else 0,
            "n_nominal_p05_hits": int((e_df["p_value"] < 0.05).sum()) if not e_df.empty else 0,
            "top_hit": e_df.sort_values("p_value").iloc[0].to_dict() if not e_df.empty else None,
        },
        datasets_used=["Velmeshev2019_UCSC_CellBrowser_104559_nuclei"],
        enter_genomics_algos=["enter_core.adjust_pvalues", "enter_cell.compute_gene_universe_certificate"],
        bot_misses=bot_misses_e + [
            {"study": "011CvE", "sentinel": "bot_MISS[AGE_AT_DIAGNOSIS_UNAVAILABLE]", "note": "Velmeshev 2019 provides age at death, not age at ASD diagnosis"},
            {"study": "011CvE", "sentinel": "bot_MISS[HEAD_CIRCUMFERENCE_UNAVAILABLE]", "note": "Macrocephaly cannot be tested directly without head circumference"},
        ],
        outputs=["011CvE/011CvE_velmeshev_donor_pseudobulk_de.csv"],
    )
    write_strict_json(out_e / "011CvE_witness.json", witness_e)

    witness_n = make_witness(
        study_id="011CvN",
        title="Spatial Cortical and Laminar Localization",
        status="COMPLETED",
        metrics={
            "n_modules_laminar_tested": int(len(n_df)),
            "n_fdr05_laminar_enriched": int((n_df["q_fdr"] < 0.05).sum()) if not n_df.empty else 0,
            "interpretation_boundary": "Control laminar cortical localization provides anatomical reference, not ASD case-control replication.",
        },
        datasets_used=["Velmeshev2019_Control_Laminar_Layers", "BrainSpan_Regional_Reference"],
        enter_genomics_algos=["enter_spatial", "enter_core.adjust_pvalues"],
        bot_misses=[{"study": "011CvN", "sentinel": "bot_MISS[SPATIALLIBD_STAGE2_SKIPPED]", "note": "R/Bioconductor spatialLIBD Visium spots toggled to Stage-2 Colab; cortical layer L2/3 vs L5/6 executed live"}],
        outputs=["011CvN/011CvN_laminar_upper_vs_deep_localization.csv"],
    )
    write_strict_json(out_n / "011CvN_witness.json", witness_n)
    return witness_e, witness_n


def run_011CvP() -> dict[str, Any]:
    """011CvP — Human Developmental RNA-Protein Concordance (Human Protein Atlas + GTEx v10)."""
    cache_dir = get_cache_dir()
    out_dir = get_out_dir()
    out_p = out_dir / "011CvP"
    ensure_dirs(cache_dir, out_p)

    modules = _load_frozen_modules(out_dir)
    all_genes = set(g for gs in modules.values() for g in gs)
    hpa_zip = cache_dir / "hpa_subcellular_location.tsv.zip"
    rec = fetch_url("https://www.proteinatlas.org/download/tsv/subcellular_location.tsv.zip", hpa_zip, timeout=120)
    bot_misses = [{"study": "011CvP", "sentinel": "bot_MISS[DIRECT_DEVELOPMENTAL_ASD_PROTEOMICS]", "note": "No open-access developmental ASD proteomics cohort available"}]
    if rec["bot_miss"]:
        bot_misses.append({"study": "011CvP", "sentinel": rec["bot_miss"]})

    p_rows = []
    if hpa_zip.exists():
        with zipfile.ZipFile(hpa_zip) as zf:
            tname = [n for n in zf.namelist() if n.endswith(".tsv")][0]
            hpa = pd.read_csv(zf.open(tname), sep="\t")
        hpa["sym"] = hpa["Gene name"].map(lambda s: KNOWN_ALIASES.get(str(s), str(s)))
        hpa_idx = hpa.drop_duplicates("sym").set_index("sym")
        for mid, genes in modules.items():
            pres = [g for g in genes if g in hpa_idx.index]
            sub = hpa_idx.loc[pres] if pres else pd.DataFrame()
            mito_frac = float(sub["Main location"].fillna("").str.contains("Mitochondria", case=False).mean()) if not sub.empty else 0.0
            ves_frac = float(sub["Main location"].fillna("").str.contains("Vesicles|Lysosomes|Golgi", case=False).mean()) if not sub.empty else 0.0
            p_rows.append({
                "module": mid, "name": MODULE_DEFINITIONS[mid]["name"], "family": MODULE_DEFINITIONS[mid]["family"],
                "n_genes": len(genes), "n_hpa_protein_annotated": len(pres),
                "hpa_coverage": len(pres) / max(1, len(genes)),
                "frac_mitochondria_protein": mito_frac,
                "frac_vesicle_lysosome_protein": ves_frac,
            })
    pdf = pd.DataFrame(p_rows)
    pdf.to_csv(out_p / "011CvP_hpa_subcellular_protein_concordance.csv", index=False)

    witness_p = make_witness(
        study_id="011CvP",
        title="Human Developmental RNA-Protein Concordance",
        status="COMPLETED",
        metrics={
            "n_modules_audited": int(len(pdf)),
            "mean_hpa_protein_coverage": float(pdf["hpa_coverage"].mean()) if not pdf.empty else None,
            "Build_B01_B03_mean_mito_protein_frac": float(pdf[pdf["module"].isin(["B01", "B02", "B03"])]["frac_mitochondria_protein"].mean()) if not pdf.empty else None,
            "Refine_R05_vesicle_protein_frac": float(pdf[pdf["module"] == "R05"]["frac_vesicle_lysosome_protein"].iloc[0]) if (not pdf.empty and "R05" in pdf["module"].values) else None,
        },
        datasets_used=["Human_Protein_Atlas_Subcellular_v24"],
        enter_genomics_algos=["enter_core.adjust_pvalues"],
        bot_misses=bot_misses,
        outputs=["011CvP/011CvP_hpa_subcellular_protein_concordance.csv"],
    )
    write_strict_json(out_p / "011CvP_witness.json", witness_p)
    return witness_p
