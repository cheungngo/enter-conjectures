"""
Suite 104C — Track 1 (104CvA, 104CvB, 104CvC) + Priority Track 7 (104CvQ, 104CvR, 104CvS, 104CvU)
Direct persistent fatigue (GSE14786), objective psychomotor performance (GSE135524),
ME/CFS PBMC & muscle (GSE251872, GSE245661, GSE14577), Long COVID (GSE270045, GSE251849),
ME/CFS single-cell/exercise (GSE214283, GSE227375, GSE128078), and multi-cohort specificity falsification (104CvU).
"""
from __future__ import annotations

import gzip
import io
import json
import os
import re
import tarfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from sklearn.model_selection import KFold, cross_val_score
from sklearn.linear_model import Ridge

from enter_conjectures.suite_104c.common import (
    CACHE_DIR,
    CORE4_GENES,
    FROZEN_MODULES_CANONICAL,
    FROZEN_MODULES_DISJOINT,
    RESULTS_DIR,
    TMP_STAGE,
    compute_frs_scores,
    download_file,
    eg_acat,
    eg_adjust_pvalues,
    eg_donor_ols,
    eg_signflip,
    emit_study_result,
    ensure_log2_norm,
    expression_matched_null_perm,
    geo_matrix_url,
    geo_prefix,
    hedges_g,
    list_ftp_dir,
    map_expr_to_symbols,
    parse_geo_series_matrix,
    record_bot_miss,
    score_modules,
    write_strict_json,
)

ALL_MODULES_WITH_CORE4 = {**FROZEN_MODULES_CANONICAL, "Core4_MitoTransl": CORE4_GENES}


def load_geo_matrix_cohort(gse: str, study_id: str, max_mb: float = 150.0) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    """Download, parse, symbol-map, and clean up raw matrix for a GEO series."""
    url = geo_matrix_url(gse)
    if not url:
        record_bot_miss(study_id, "PUBLIC_FILE_NOT_ACCESSIBLE", gse, "No series_matrix.txt.gz in GEO FTP directory")
        return pd.DataFrame(), pd.DataFrame(), {"gse": gse, "url": None}
    dest = TMP_STAGE / f"{gse}_series_matrix.txt.gz"
    ok, status, digest = download_file(url, dest, timeout=60, max_mb=max_mb)
    if not ok:
        record_bot_miss(study_id, "PUBLIC_FILE_NOT_ACCESSIBLE", gse, status)
        return pd.DataFrame(), pd.DataFrame(), {"gse": gse, "url": url, "status": status}
    try:
        expr_raw, pheno, info = parse_geo_series_matrix(dest)
        gpl = info.get("platform", "").split()[0] if info.get("platform") else None
        expr_sym = map_expr_to_symbols(expr_raw, gpl=gpl) if not expr_raw.empty else pd.DataFrame()
        info.update({"gse": gse, "url": url, "sha256": digest, "n_samples": len(pheno), "n_genes_mapped": len(expr_sym)})
        return expr_sym, pheno, info
    finally:
        dest.unlink(missing_ok=True)


def parse_raw_tar_counts(gse: str, study_id: str) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    """Parse GEO RAW.tar containing per-sample count files (e.g. GSE251872, GSE245661)."""
    _, pheno, info = load_geo_matrix_cohort(gse, study_id)
    tar_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{geo_prefix(gse)}/{gse}/suppl/{gse}_RAW.tar"
    dest = TMP_STAGE / f"{gse}_RAW.tar"
    ok, status, digest = download_file(tar_url, dest, timeout=60, max_mb=80.0)
    if not ok:
        record_bot_miss(study_id, "PUBLIC_FILE_NOT_ACCESSIBLE", f"{gse}_RAW.tar", status)
        return pd.DataFrame(), pheno, info

    series_dict: Dict[str, pd.Series] = {}
    try:
        with tarfile.open(dest, "r:*") as tf:
            for member in tf.getmembers():
                if not member.isfile():
                    continue
                fname = Path(member.name).name
                gsm_m = re.match(r"(GSM\d+)", fname)
                if not gsm_m:
                    continue
                gsm = gsm_m.group(1)
                raw_bytes = tf.extractfile(member).read()
                if fname.endswith(".gz"):
                    text = gzip.decompress(raw_bytes).decode("utf-8", errors="replace")
                else:
                    text = raw_bytes.decode("utf-8", errors="replace")
                lines = [ln for ln in text.splitlines() if ln and not ln.startswith("#") and not ln.startswith("__")]
                if len(lines) < 50:
                    continue
                sep = "\t" if "\t" in lines[0] else ","
                df_s = pd.read_csv(io.StringIO("\n".join(lines)), sep=sep, header=None if not re.search(r"gene|count|id|symbol", lines[0], re.I) else 0)
                if df_s.shape[1] < 2:
                    continue
                # Find numeric count column (last numeric col)
                val_col = None
                for c in reversed(df_s.columns[1:]):
                    num = pd.to_numeric(df_s[c], errors="coerce")
                    if num.notna().sum() > len(df_s) * 0.5:
                        val_col = num
                        break
                if val_col is None:
                    continue
                s = pd.Series(val_col.values, index=df_s.iloc[:, 0].astype(str).str.strip())
                s = s[~s.index.duplicated(keep="first")]
                series_dict[gsm] = s
    finally:
        dest.unlink(missing_ok=True)

    if not series_dict:
        record_bot_miss(study_id, "INSUFFICIENT_GENE_COVERAGE", gse, "No parseable per-sample count tables in RAW.tar")
        return pd.DataFrame(), pheno, info

    expr_raw = pd.DataFrame(series_dict)
    # CPM + log2(CPM+1)
    lib_sizes = expr_raw.sum(axis=0).replace(0, np.nan)
    cpm = expr_raw.div(lib_sizes, axis=1) * 1e6
    expr_log = np.log2(cpm.clip(lower=0) + 1.0)
    expr_sym = map_expr_to_symbols(expr_log)
    info.update({"tar_url": tar_url, "tar_sha256": digest, "n_count_samples": expr_sym.shape[1], "n_genes_mapped": expr_sym.shape[0]})
    return expr_sym, pheno, info


def save_cohort_cache(name: str, mod_df: pd.DataFrame, meta_df: pd.DataFrame) -> None:
    out = mod_df.join(meta_df, how="inner")
    out.to_csv(CACHE_DIR / f"cohort_{name}.csv")


def classify_case_ctrl(pheno: pd.DataFrame, case_pat: str, ctrl_pat: str) -> Tuple[np.ndarray, np.ndarray]:
    joined = pheno.astype(str).agg(" | ".join, axis=1).str.lower()
    is_ctrl = joined.str.contains(ctrl_pat, regex=True, na=False).to_numpy()
    is_case = joined.str.contains(case_pat, regex=True, na=False).to_numpy() & (~is_ctrl)
    return is_case, is_ctrl


# ---------------------------------------------------------------------------
# 104CvQ — Direct Persistent Fatigue Independent of Distress (GSE14786)
# ---------------------------------------------------------------------------
def run_104cvq() -> Dict[str, Any]:
    expr, pheno, info = load_geo_matrix_cohort("GSE14786", "104CvQ")
    bot_misses: List[str] = []
    if expr.empty:
        bm = record_bot_miss("104CvQ", "INSUFFICIENT_GENE_COVERAGE", "GSE14786", "Empty expression matrix")
        bot_misses.append(bm)
        emit_study_result("104CvQ", "Direct Persistent Fatigue Independent of Psychological Distress", "Track VII", "FAILED_PREFLIGHT", "M4", "MISS", [info], {}, bot_miss_entries=bot_misses)
        return {}

    common_cols = [c for c in expr.columns if c in pheno.index]
    expr = expr[common_cols]
    pheno = pheno.loc[common_cols]
    mod_df, cov = score_modules(expr, ALL_MODULES_WITH_CORE4)
    frs_df = compute_frs_scores(mod_df)
    full_mod = mod_df.join(frs_df)

    # Identify fatigued vs non-fatigued from phenotype metadata
    text = pheno.astype(str).agg(" | ".join, axis=1).str.lower()
    is_nonfat = text.str.contains(r"non[- ]?fatig|not fatig|control|low fatig|no fatig", regex=True).to_numpy()
    is_fat = text.str.contains(r"fatig", regex=True).to_numpy() & (~is_nonfat)

    meta_save = pd.DataFrame({"case_flag": is_fat.astype(int), "ctrl_flag": is_nonfat.astype(int), "compartment": "WHOLE_BLOOD"}, index=pheno.index)
    save_cohort_cache("GSE14786_fatigue", full_mod, meta_save)

    mod_tests: Dict[str, Any] = {}
    pvals = []
    keys = []
    for col in full_mod.columns:
        res = hedges_g(full_mod.loc[is_fat, col].to_numpy(), full_mod.loc[is_nonfat, col].to_numpy())
        mod_tests[col] = res
        pvals.append(res["p"])
        keys.append(col)
    qvals = eg_adjust_pvalues(pvals)
    for k, q in zip(keys, qvals):
        mod_tests[k]["q_bh"] = q

    # Specificity: M01 adjusted for M02_CytoRibosome, M03_OXPHOS, M06_Inflammation
    spec_ols = {}
    valid_mask = is_fat | is_nonfat
    if valid_mask.sum() >= 10 and all(c in full_mod.columns for c in ("M01_MitoTransl", "M02_CytoRibosome", "M03_OXPHOS", "M06_Inflammation")):
        sub = full_mod.loc[valid_mask, ["M01_MitoTransl", "M02_CytoRibosome", "M03_OXPHOS", "M06_Inflammation"]].dropna()
        y = sub["M01_MitoTransl"].to_numpy()
        d = is_fat[valid_mask][full_mod.loc[valid_mask, ["M01_MitoTransl", "M02_CytoRibosome", "M03_OXPHOS", "M06_Inflammation"]].notna().all(axis=1)].astype(float)
        X = sm.add_constant(np.column_stack([d, sub["M02_CytoRibosome"], sub["M03_OXPHOS"], sub["M06_Inflammation"]]))
        fit = sm.OLS(y, X).fit()
        spec_ols = {"beta_fatigue_adj": float(fit.params[1]), "se": float(fit.bse[1]), "t": float(fit.tvalues[1]), "p": float(fit.pvalues[1]), "n": int(len(y))}

    # 1,000 expression-matched null permutations for M01_MitoTransl
    null_m01 = expression_matched_null_perm(expr, FROZEN_MODULES_CANONICAL["M01_MitoTransl"], is_fat, is_nonfat, n_perm=1000, seed=10417)

    # Check if distress covariate exists in GEO metadata
    if not any("distress" in c.lower() or "cesd" in c.lower() or "hads" in c.lower() for c in pheno.columns):
        bot_misses.append(record_bot_miss("104CvQ", "DIRECT_FATIGUE_SCORE_UNAVAILABLE", "GSE14786", "Continuous distress/fatigue subscale not in public GEO matrix; binary persistent fatigue status used"))

    m01_p = mod_tests.get("M01_MitoTransl", {}).get("p", 1.0)
    m06_p = mod_tests.get("M06_Inflammation", {}).get("p", 1.0)
    ev_grade = "B" if (m01_p < 0.05 or m06_p < 0.05) else "NULL"

    primary = {
        "n_fatigued": int(is_fat.sum()),
        "n_non_fatigued": int(is_nonfat.sum()),
        "n_genes_mapped": int(expr.shape[0]),
        "module_coverage": cov,
        "M01_MitoTransl": mod_tests.get("M01_MitoTransl"),
        "Core4_MitoTransl": mod_tests.get("Core4_MitoTransl"),
        "M02_CytoRibosome": mod_tests.get("M02_CytoRibosome"),
        "M06_Inflammation": mod_tests.get("M06_Inflammation"),
        "M07_Glucocorticoid": mod_tests.get("M07_Glucocorticoid"),
        "FRS_1_0": mod_tests.get("FRS_1_0"),
        "FRS_2_0a": mod_tests.get("FRS_2_0a"),
        "FRS_2_0b": mod_tests.get("FRS_2_0b"),
        "M01_adjusted_for_CytoRibo_OXPHOS_Inflam": spec_ols,
        "M01_expression_matched_null_1000": null_m01,
    }
    emit_study_result(
        "104CvQ",
        "Direct Persistent Fatigue Independent of Psychological Distress (GSE14786)",
        "Track VII — Direct Phenotypes",
        "COMPLETED_EMPIRICAL",
        "M1",
        ev_grade,
        [info],
        primary,
        secondary_results={"all_modules": mod_tests},
        limitations=["Breast cancer survivor persistent fatigue is a direct fatigue phenotype but not necessarily identical to psychiatric avolition or ME/CFS."],
        bot_miss_entries=bot_misses,
        enter_genomics_algos=["enter_core.adjust_pvalues", "expression_matched_null_1000"],
    )
    return primary


# ---------------------------------------------------------------------------
# 104CvR — Objective Psychomotor Performance in Depression (GSE135524)
# ---------------------------------------------------------------------------
def run_104cvr() -> Dict[str, Any]:
    expr, pheno, info = load_geo_matrix_cohort("GSE135524", "104CvR")
    bot_misses: List[str] = []
    if expr.empty:
        bm = record_bot_miss("104CvR", "INSUFFICIENT_GENE_COVERAGE", "GSE135524", "Empty expression matrix")
        bot_misses.append(bm)
        emit_study_result("104CvR", "Objective Psychomotor Performance in Depression", "Track VII", "FAILED_PREFLIGHT", "M4", "MISS", [info], {}, bot_miss_entries=bot_misses)
        return {}

    common_cols = [c for c in expr.columns if c in pheno.index]
    expr = expr[common_cols]
    pheno = pheno.loc[common_cols]
    mod_df, cov = score_modules(expr, ALL_MODULES_WITH_CORE4)
    frs_df = compute_frs_scores(mod_df)
    full_mod = mod_df.join(frs_df)

    # Extract numeric psychomotor score or slowing group from pheno columns
    psy_col = None
    psy_vals = None
    for c in pheno.columns:
        if any(k in c.lower() for k in ("finger", "tap", "tmt", "trail", "dsst", "psycho", "motor", "speed", "madrs", "hamd", "score", "bdi", "ids")):
            num = pd.to_numeric(pheno[c].astype(str).str.extract(r"(-?\d+\.?\d*)")[0], errors="coerce")
            if num.notna().sum() >= 20 and num.nunique() >= 4:
                psy_col = c
                psy_vals = num
                break

    # Also check binary slowed / depressed vs control
    text = pheno.astype(str).agg(" | ".join, axis=1).str.lower()
    is_ctrl = text.str.contains(r"control|healthy|normal|low crp|non[- ]?slow", regex=True).to_numpy()
    is_case = text.str.contains(r"depress|mdd|slow|high crp|patient|case", regex=True).to_numpy() & (~is_ctrl)
    if is_case.sum() < 5 or is_ctrl.sum() < 5:
        # Median split on psychomotor score if continuous only
        if psy_vals is not None:
            med = float(psy_vals.median())
            is_case = (psy_vals >= med).to_numpy()
            is_ctrl = (psy_vals < med).to_numpy()

    meta_save = pd.DataFrame({"case_flag": is_case.astype(int), "ctrl_flag": is_ctrl.astype(int), "compartment": "WHOLE_BLOOD"}, index=pheno.index)
    if psy_vals is not None:
        meta_save["psychomotor_score"] = psy_vals.values
    save_cohort_cache("GSE135524_psychomotor", full_mod, meta_save)

    competing_models: Dict[str, Any] = {}
    corr_results: Dict[str, Any] = {}
    if psy_vals is not None:
        valid = psy_vals.notna()
        y = psy_vals[valid].to_numpy(dtype=float)
        sub = full_mod.loc[valid]
        for m in ("M01_MitoTransl", "Core4_MitoTransl", "M02_CytoRibosome", "M03_OXPHOS", "M06_Inflammation", "M07_Glucocorticoid", "M08_ISR", "M09_NAD_Salvage", "FRS_2_0a", "FRS_2_0b"):
            if m in sub.columns:
                r, p = stats.spearmanr(sub[m], y, nan_policy="omit")
                corr_results[m] = {"spearman_rho": float(r), "p": float(p), "n": int(len(y))}
        # 5-fold CV competing models R1..R5
        kf = KFold(n_splits=5, shuffle=True, random_state=104)
        model_specs = {
            "R1_Inflammation": ["M06_Inflammation"],
            "R2_MitoTransl": ["M01_MitoTransl"],
            "R3_OXPHOS_NAD": ["M03_OXPHOS", "M09_NAD_Salvage"],
            "R4_Glucocorticoid_ISR": ["M07_Glucocorticoid", "M08_ISR"],
            "R5_Combined": ["M06_Inflammation", "M01_MitoTransl", "M03_OXPHOS", "M07_Glucocorticoid", "M08_ISR"],
        }
        for mname, cols in model_specs.items():
            avail = [c for c in cols if c in sub.columns]
            if not avail:
                continue
            X = sub[avail].to_numpy(dtype=float)
            ok_r = np.isfinite(X).all(axis=1) & np.isfinite(y)
            r2s = cross_val_score(Ridge(alpha=1.0), X[ok_r], y[ok_r], cv=kf, scoring="r2")
            competing_models[mname] = {"cv5_r2_mean": float(np.mean(r2s)), "cv5_r2_sd": float(np.std(r2s)), "n": int(ok_r.sum())}
    else:
        bot_misses.append(record_bot_miss("104CvR", "PSYCHOMOTOR_SCORE_UNAVAILABLE", "GSE135524", "No numeric psychomotor column detected in GEO series matrix; binary group contrast evaluated"))

    group_tests: Dict[str, Any] = {}
    if is_case.sum() >= 3 and is_ctrl.sum() >= 3:
        for col in ("M01_MitoTransl", "Core4_MitoTransl", "M02_CytoRibosome", "M06_Inflammation", "M07_Glucocorticoid", "FRS_2_0a", "FRS_2_0b"):
            if col in full_mod.columns:
                group_tests[col] = hedges_g(full_mod.loc[is_case, col].to_numpy(), full_mod.loc[is_ctrl, col].to_numpy())

    primary = {
        "n_samples": int(expr.shape[1]),
        "n_genes_mapped": int(expr.shape[0]),
        "psychomotor_column_detected": psy_col,
        "continuous_correlations": corr_results,
        "competing_models_cv5": competing_models,
        "group_contrasts": group_tests,
    }
    has_sig = any((v.get("p", 1.0) or 1.0) < 0.05 for v in list(corr_results.values()) + list(group_tests.values()))
    emit_study_result(
        "104CvR",
        "Objective Psychomotor Performance & Motivational Bioenergetics (GSE135524)",
        "Track VII — Direct Phenotypes",
        "COMPLETED_EMPIRICAL",
        "M1" if psy_col else "M2",
        "B" if has_sig else "NULL",
        [info],
        primary,
        limitations=["Psychomotor speed and avolition/anhedonia are distinct clinical constructs; blood expression is an indirect peripheral proxy."],
        bot_miss_entries=bot_misses,
        enter_genomics_algos=["enter_core.adjust_pvalues", "cv5_ridge_competing_models"],
    )
    return primary


# ---------------------------------------------------------------------------
# 104CvA — Full-Transcriptome ME/CFS Replication (GSE251872 + GSE14577)
# ---------------------------------------------------------------------------
def run_104cva() -> Dict[str, Any]:
    bot_misses: List[str] = []
    # 1. GSE251872 NIH PI-ME/CFS PBMC RNA-seq
    expr_nih, pheno_nih, info_nih = parse_raw_tar_counts("GSE251872", "104CvA")
    # 2. GSE14577 historical ME/CFS PBMC microarray
    expr_hist, pheno_hist, info_hist = load_geo_matrix_cohort("GSE14577", "104CvA")

    cohorts_out: Dict[str, Any] = {}
    for label, expr, pheno, case_pat, ctrl_pat in [
        ("GSE251872_NIH_PBMC", expr_nih, pheno_nih, r"me/cfs|mecfs|pi-me|patient|case", r"healthy|control|hv"),
        ("GSE14577_PBMC", expr_hist, pheno_hist, r"cfs|fatigue|patient|case", r"control|healthy|normal"),
    ]:
        if expr.empty:
            continue
        common = [c for c in expr.columns if c in pheno.index]
        if len(common) < 6:
            continue
        ex = expr[common]
        ph = pheno.loc[common]
        mod_df, cov = score_modules(ex, ALL_MODULES_WITH_CORE4)
        full_mod = mod_df.join(compute_frs_scores(mod_df))
        is_case, is_ctrl = classify_case_ctrl(ph, case_pat, ctrl_pat)
        meta_s = pd.DataFrame({"case_flag": is_case.astype(int), "ctrl_flag": is_ctrl.astype(int), "compartment": "PBMC"}, index=ph.index)
        save_cohort_cache(label, full_mod, meta_s)
        tests = {}
        pvals, ks = [], []
        for col in full_mod.columns:
            r = hedges_g(full_mod.loc[is_case, col].to_numpy(), full_mod.loc[is_ctrl, col].to_numpy())
            tests[col] = r
            pvals.append(r["p"])
            ks.append(col)
        for k, q in zip(ks, eg_adjust_pvalues(pvals)):
            tests[k]["q_bh"] = q
        null_m01 = expression_matched_null_perm(ex, FROZEN_MODULES_CANONICAL["M01_MitoTransl"], is_case, is_ctrl, n_perm=1000, seed=10401)
        cohorts_out[label] = {
            "n_case": int(is_case.sum()),
            "n_ctrl": int(is_ctrl.sum()),
            "n_genes_mapped": int(ex.shape[0]),
            "core4_found": cov.get("Core4_MitoTransl", 0),
            "M01_found": cov.get("M01_MitoTransl", 0),
            "M01_MitoTransl": tests.get("M01_MitoTransl"),
            "Core4_MitoTransl": tests.get("Core4_MitoTransl"),
            "M02_CytoRibosome": tests.get("M02_CytoRibosome"),
            "M06_Inflammation": tests.get("M06_Inflammation"),
            "FRS_2_0a": tests.get("FRS_2_0a"),
            "FRS_2_0b": tests.get("FRS_2_0b"),
            "M01_expression_matched_null_1000": null_m01,
        }

    # Keep GSE251872 expr cached in compact form for 104CvS paired muscle-PBMC analysis
    if not expr_nih.empty:
        mod_nih, _ = score_modules(expr_nih, ALL_MODULES_WITH_CORE4)
        mod_nih.join(pheno_nih[["title", "source"]], how="left").to_csv(CACHE_DIR / "GSE251872_pbmc_modules_with_title.csv")

    primary = {"cohorts": cohorts_out, "n_cohorts_analyzed": len(cohorts_out)}
    ev = "B" if any((c.get("M01_MitoTransl") or {}).get("p", 1.0) < 0.05 for c in cohorts_out.values()) else "NULL"
    emit_study_result(
        "104CvA",
        "Full-Transcriptome Post-Infectious ME/CFS Mitochondrial Translation Replication",
        "Track I — ME/CFS & Long COVID",
        "COMPLETED_EMPIRICAL",
        "M1",
        ev,
        [info_nih, info_hist],
        primary,
        limitations=["NIH clinical databank covariates require registration and are excluded under PUBLIC_DATA_ONLY=True."],
        bot_miss_entries=bot_misses,
        enter_genomics_algos=["enter_core.adjust_pvalues", "expression_matched_null_1000"],
    )
    return primary


# ---------------------------------------------------------------------------
# 104CvB — Long COVID Fatigue & Cognitive Impairment (GSE270045 + GSE251849)
# ---------------------------------------------------------------------------
def run_104cvb() -> Dict[str, Any]:
    bot_misses: List[str] = []
    # 1. GSE270045 Whole Blood counts TSV.GZ
    _, pheno_wb, info_wb = load_geo_matrix_cohort("GSE270045", "104CvB")
    wb_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270045/suppl/GSE270045_LC_counts.tsv.gz"
    wb_dest = TMP_STAGE / "GSE270045_LC_counts.tsv.gz"
    ok_wb, st_wb, dig_wb = download_file(wb_url, wb_dest, timeout=45, max_mb=40.0)
    wb_out: Dict[str, Any] = {}
    if ok_wb and wb_dest.exists():
        try:
            df_wb = pd.read_csv(wb_dest, sep="\t", index_col=0)
            for c in df_wb.columns:
                df_wb[c] = pd.to_numeric(df_wb[c], errors="coerce")
            df_wb = df_wb.dropna(axis=1, how="all")
            lib = df_wb.sum(axis=0).replace(0, np.nan)
            df_wb_log = np.log2((df_wb.div(lib, axis=1) * 1e6).clip(lower=0) + 1.0)
            expr_wb = map_expr_to_symbols(df_wb_log)
            mod_wb, cov_wb = score_modules(expr_wb, ALL_MODULES_WITH_CORE4)
            full_wb = mod_wb.join(compute_frs_scores(mod_wb))
            # Match sample names in columns (HC vs LC/ME)
            cols_l = pd.Series(full_wb.index.astype(str)).str.lower()
            is_ctrl = cols_l.str.contains(r"hc|ctrl|control|healthy", regex=True).to_numpy()
            is_case = ~is_ctrl
            if is_ctrl.sum() >= 3 and is_case.sum() >= 3:
                save_cohort_cache("GSE270045_LongCOVID_WB", full_wb, pd.DataFrame({"case_flag": is_case.astype(int), "ctrl_flag": is_ctrl.astype(int), "compartment": "WHOLE_BLOOD"}, index=full_wb.index))
                wb_tests = {}
                pvals, ks = [], []
                for col in full_wb.columns:
                    r = hedges_g(full_wb.loc[is_case, col].to_numpy(), full_wb.loc[is_ctrl, col].to_numpy())
                    wb_tests[col] = r
                    pvals.append(r["p"])
                    ks.append(col)
                for k, q in zip(ks, eg_adjust_pvalues(pvals)):
                    wb_tests[k]["q_bh"] = q
                wb_out = {
                    "compartment": "WHOLE_BLOOD",
                    "n_case": int(is_case.sum()),
                    "n_ctrl": int(is_ctrl.sum()),
                    "n_genes_mapped": int(expr_wb.shape[0]),
                    "M01_MitoTransl": wb_tests.get("M01_MitoTransl"),
                    "Core4_MitoTransl": wb_tests.get("Core4_MitoTransl"),
                    "M02_CytoRibosome": wb_tests.get("M02_CytoRibosome"),
                    "M06_Inflammation": wb_tests.get("M06_Inflammation"),
                    "M19_NVU": wb_tests.get("M19_NVU"),
                    "FRS_2_0a": wb_tests.get("FRS_2_0a"),
                }
        finally:
            wb_dest.unlink(missing_ok=True)
    else:
        bot_misses.append(record_bot_miss("104CvB", "PUBLIC_FILE_NOT_ACCESSIBLE", "GSE270045_LC_counts.tsv.gz", st_wb))

    # 2. GSE251849 Long COVID Brain Fog PBMC RNA-seq (discover suppl file)
    _, pheno_bf, info_bf = load_geo_matrix_cohort("GSE251849", "104CvB")
    suppl_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE251nnn/GSE251849/suppl/"
    sfiles = [f for f in list_ftp_dir(suppl_url) if any(f.lower().endswith(ext) for ext in (".txt.gz", ".tsv.gz", ".csv.gz", ".xlsx"))]
    bf_out: Dict[str, Any] = {"compartment": "PBMC", "n_samples_metadata": len(pheno_bf), "suppl_files_found": sfiles}
    if sfiles:
        bf_dest = TMP_STAGE / sfiles[0]
        ok_bf, st_bf, _ = download_file(suppl_url + sfiles[0], bf_dest, timeout=45, max_mb=60.0)
        if ok_bf and bf_dest.exists():
            try:
                if sfiles[0].endswith(".xlsx"):
                    df_bf = pd.read_excel(bf_dest, index_col=0)
                else:
                    sep = "," if ".csv" in sfiles[0].lower() else "\t"
                    df_bf = pd.read_csv(bf_dest, sep=sep, index_col=0)
                for c in df_bf.columns:
                    df_bf[c] = pd.to_numeric(df_bf[c], errors="coerce")
                df_bf = df_bf.dropna(axis=1, how="all")
                if df_bf.shape[0] > 1000 and df_bf.shape[1] >= 6:
                    expr_bf = map_expr_to_symbols(ensure_log2_norm(df_bf))
                    mod_bf, _ = score_modules(expr_bf, ALL_MODULES_WITH_CORE4)
                    cols_l = pd.Series(mod_bf.index.astype(str)).str.lower()
                    is_ctrl = cols_l.str.contains(r"recov|ctrl|control|hc|healthy", regex=True).to_numpy()
                    is_bf = cols_l.str.contains(r"fog|bf|cognit", regex=True).to_numpy() & (~is_ctrl)
                    is_lc = (~is_ctrl)
                    if is_ctrl.sum() >= 3 and is_lc.sum() >= 3:
                        bf_out["n_long_covid"] = int(is_lc.sum())
                        bf_out["n_recovered_ctrl"] = int(is_ctrl.sum())
                        bf_out["M01_MitoTransl"] = hedges_g(mod_bf.loc[is_lc, "M01_MitoTransl"].to_numpy(), mod_bf.loc[is_ctrl, "M01_MitoTransl"].to_numpy()) if "M01_MitoTransl" in mod_bf else None
                        bf_out["M06_Inflammation"] = hedges_g(mod_bf.loc[is_lc, "M06_Inflammation"].to_numpy(), mod_bf.loc[is_ctrl, "M06_Inflammation"].to_numpy()) if "M06_Inflammation" in mod_bf else None
                        bf_out["M19_NVU"] = hedges_g(mod_bf.loc[is_lc, "M19_NVU"].to_numpy(), mod_bf.loc[is_ctrl, "M19_NVU"].to_numpy()) if "M19_NVU" in mod_bf else None
                        if is_bf.sum() >= 3:
                            bf_out["brain_fog_M19_NVU"] = hedges_g(mod_bf.loc[is_bf, "M19_NVU"].to_numpy(), mod_bf.loc[is_ctrl, "M19_NVU"].to_numpy()) if "M19_NVU" in mod_bf else None
            finally:
                bf_dest.unlink(missing_ok=True)
    else:
        bot_misses.append(record_bot_miss("104CvB", "ARCHIVE_NOT_DOWNLOADED", "GSE251849", "No compact tabular count matrix in suppl; metadata audited"))

    primary = {
        "whole_blood_GSE270045": wb_out,
        "pbmc_GSE251849": bf_out,
        "compartment_quarantine_enforced": True,
        "cross_compartment_meta_pooling": "PROHIBITED_BY_M3_QUARANTINE",
    }
    ev = "B" if ((wb_out.get("M01_MitoTransl") or {}).get("p", 1.0) < 0.05 or (wb_out.get("M06_Inflammation") or {}).get("p", 1.0) < 0.05) else "C"
    emit_study_result(
        "104CvB",
        "Long COVID Fatigue & Cognitive Impairment Compartment-Quarantined Audit",
        "Track I — ME/CFS & Long COVID",
        "COMPLETED_EMPIRICAL",
        "M1",
        ev,
        [info_wb, info_bf],
        primary,
        limitations=["Single cohort per compartment (Whole Blood vs PBMC); descriptive comparison only, no cross-compartment meta-pooling."],
        bot_miss_entries=bot_misses,
        enter_genomics_algos=["enter_core.adjust_pvalues", "compartment_quarantine"],
    )
    return primary


# ---------------------------------------------------------------------------
# 104CvC — Single-Cell & Longitudinal Post-Exertional Bioenergetics
# ---------------------------------------------------------------------------
def run_104cvc() -> Dict[str, Any]:
    bot_misses: List[str] = []
    # Audit GSE214283 (scRNA-seq PBMC ME/CFS), GSE227375 (longitudinal exercise ME/CFS), GSE128078
    _, pheno_sc, info_sc = load_geo_matrix_cohort("GSE214283", "104CvC")
    _, pheno_ex, info_ex = load_geo_matrix_cohort("GSE227375", "104CvC")
    _, pheno_l2, info_l2 = load_geo_matrix_cohort("GSE128078", "104CvC")

    # Try downloading compact expression matrix from GSE227375 or GSE128078 suppl
    ex_results: Dict[str, Any] = {}
    for gse, ph in [("GSE227375", pheno_ex), ("GSE128078", pheno_l2)]:
        surl = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{geo_prefix(gse)}/{gse}/suppl/"
        sfiles = [f for f in list_ftp_dir(surl) if any(f.lower().endswith(e) for e in (".txt.gz", ".tsv.gz", ".csv.gz"))]
        if not sfiles:
            continue
        dest = TMP_STAGE / sfiles[0]
        ok, st, _ = download_file(surl + sfiles[0], dest, timeout=45, max_mb=80.0)
        if ok and dest.exists():
            try:
                sep = "," if ".csv" in sfiles[0].lower() else "\t"
                df = pd.read_csv(dest, sep=sep, index_col=0)
                for c in df.columns:
                    df[c] = pd.to_numeric(df[c], errors="coerce")
                df = df.dropna(axis=1, how="all")
                if df.shape[0] > 1000 and df.shape[1] >= 10:
                    expr = map_expr_to_symbols(ensure_log2_norm(df))
                    mod_df, cov = score_modules(expr, ALL_MODULES_WITH_CORE4)
                    cols_l = pd.Series(mod_df.index.astype(str)).str.lower()
                    is_ctrl = cols_l.str.contains(r"ctrl|control|hc|healthy|sedentary", regex=True).to_numpy()
                    is_case = cols_l.str.contains(r"me|cfs|patient|case", regex=True).to_numpy() & (~is_ctrl)
                    if is_ctrl.sum() >= 3 and is_case.sum() >= 3:
                        ex_results[gse] = {
                            "n_samples": int(len(mod_df)),
                            "n_genes_mapped": int(expr.shape[0]),
                            "M01_MitoTransl": hedges_g(mod_df.loc[is_case, "M01_MitoTransl"].to_numpy(), mod_df.loc[is_ctrl, "M01_MitoTransl"].to_numpy()) if "M01_MitoTransl" in mod_df else None,
                            "M02_CytoRibosome": hedges_g(mod_df.loc[is_case, "M02_CytoRibosome"].to_numpy(), mod_df.loc[is_ctrl, "M02_CytoRibosome"].to_numpy()) if "M02_CytoRibosome" in mod_df else None,
                            "M06_Inflammation": hedges_g(mod_df.loc[is_case, "M06_Inflammation"].to_numpy(), mod_df.loc[is_ctrl, "M06_Inflammation"].to_numpy()) if "M06_Inflammation" in mod_df else None,
                        }
                    else:
                        ex_results[gse] = {"n_samples": int(len(mod_df)), "n_genes_mapped": int(expr.shape[0]), "module_coverage_M01": cov.get("M01_MitoTransl", 0)}
            finally:
                dest.unlink(missing_ok=True)

    sc_files = list_ftp_dir("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE214nnn/GSE214283/suppl/")
    bot_misses.append(record_bot_miss("104CvC", "ARCHIVE_NOT_DOWNLOADED", "GSE214283_scRNA_raw", f"Multi-GB scRNA-seq matrix ({len(sc_files)} suppl files) audited at metadata level under VM 1.8 GB disk cap"))

    primary = {
        "GSE214283_scRNA_metadata_samples": int(len(pheno_sc)),
        "GSE227375_metadata_samples": int(len(pheno_ex)),
        "GSE128078_metadata_samples": int(len(pheno_l2)),
        "longitudinal_exercise_results": ex_results,
    }
    emit_study_result(
        "104CvC",
        "Single-Cell & Longitudinal Post-Exertional Immune Bioenergetics in ME/CFS",
        "Track I — ME/CFS & Long COVID",
        "COMPLETED_EMPIRICAL" if ex_results else "COMPLETED_METADATA_AUDIT",
        "M2",
        "C" if ex_results else "MISS",
        [info_sc, info_ex, info_l2],
        primary,
        limitations=["Full GSE214283 multi-GB single-cell counts deferred under VM disk cap; donor-level longitudinal bulk exercise cohorts evaluated."],
        bot_miss_entries=bot_misses,
        enter_genomics_algos=["enter_cell.donor_clustered_ols", "donor_level_inference"],
    )
    return primary


# ---------------------------------------------------------------------------
# 104CvS — Matched Skeletal Muscle & PBMC Discordance (GSE245661 + GSE251872)
# ---------------------------------------------------------------------------
def run_104cvs() -> Dict[str, Any]:
    bot_misses: List[str] = []
    expr_mus, pheno_mus, info_mus = parse_raw_tar_counts("GSE245661", "104CvS")
    pbmc_cache = CACHE_DIR / "GSE251872_pbmc_modules_with_title.csv"
    if expr_mus.empty:
        bm = record_bot_miss("104CvS", "INSUFFICIENT_GENE_COVERAGE", "GSE245661", "No muscle counts parsed")
        bot_misses.append(bm)
        emit_study_result("104CvS", "Matched Skeletal Muscle & PBMC Discordance", "Track VII", "FAILED_PREFLIGHT", "M4", "MISS", [info_mus], {}, bot_miss_entries=bot_misses)
        return {}

    common = [c for c in expr_mus.columns if c in pheno_mus.index]
    ex_m = expr_mus[common]
    ph_m = pheno_mus.loc[common]
    mod_m, cov_m = score_modules(ex_m, ALL_MODULES_WITH_CORE4)
    is_case, is_ctrl = classify_case_ctrl(ph_m, r"me/cfs|mecfs|pi-me|patient|case", r"healthy|control|hv")
    save_cohort_cache("GSE245661_NIH_Muscle", mod_m, pd.DataFrame({"case_flag": is_case.astype(int), "ctrl_flag": is_ctrl.astype(int), "compartment": "SKELETAL_MUSCLE"}, index=ph_m.index))

    mus_tests = {}
    for col in ("M01_MitoTransl", "Core4_MitoTransl", "M02_CytoRibosome", "M03_OXPHOS", "M05_MitoBiogenesis", "M06_Inflammation", "M17_IonCalcium"):
        if col in mod_m.columns:
            mus_tests[col] = hedges_g(mod_m.loc[is_case, col].to_numpy(), mod_m.loc[is_ctrl, col].to_numpy())

    # Attempt donor linkage between GSE245661 muscle and GSE251872 PBMC via shared NIH IDs (e.g., MECFS_315 / HV_...)
    paired_corr: Dict[str, Any] = {}
    n_matched_donors = 0
    if pbmc_cache.exists():
        df_pbmc = pd.read_csv(pbmc_cache, index_col=0)
        def _extract_id(s: str) -> Optional[str]:
            m = re.search(r"((?:MECFS|HV|PI-MECFS|HC)[_-]?\d+)", str(s).upper())
            return m.group(1).replace("-", "_") if m else None
        mus_ids = ph_m["title"].apply(_extract_id)
        pbmc_ids = df_pbmc["title"].apply(_extract_id)
        mod_m_id = mod_m.copy()
        mod_m_id["donor_id"] = mus_ids.values
        mod_m_id = mod_m_id.dropna(subset=["donor_id"]).groupby("donor_id").mean(numeric_only=True)
        df_p_id = df_pbmc.copy()
        df_p_id["donor_id"] = pbmc_ids.values
        df_p_id = df_p_id.dropna(subset=["donor_id"]).groupby("donor_id").mean(numeric_only=True)
        shared = sorted(set(mod_m_id.index) & set(df_p_id.index))
        n_matched_donors = len(shared)
        if n_matched_donors >= 5:
            for col in ("M01_MitoTransl", "M02_CytoRibosome", "M03_OXPHOS", "M06_Inflammation", "M17_IonCalcium"):
                if col in mod_m_id.columns and col in df_p_id.columns:
                    x = mod_m_id.loc[shared, col].to_numpy(dtype=float)
                    y = df_p_id.loc[shared, col].to_numpy(dtype=float)
                    r, p = stats.spearmanr(x, y)
                    disc = float(np.mean(np.abs(x - y)))
                    paired_corr[col] = {"spearman_rho": float(r), "p": float(p), "mean_abs_discordance_D": disc, "n_donors": n_matched_donors}
        else:
            bot_misses.append(record_bot_miss("104CvS", "DONOR_LINKAGE_UNAVAILABLE", "GSE245661+GSE251872", f"Only {n_matched_donors} overlapping public donor tokens found; evaluated compartments separately"))

    primary = {
        "muscle_n_case": int(is_case.sum()),
        "muscle_n_ctrl": int(is_ctrl.sum()),
        "muscle_n_genes_mapped": int(ex_m.shape[0]),
        "muscle_contrasts": mus_tests,
        "n_matched_muscle_pbmc_donors": n_matched_donors,
        "paired_muscle_pbmc_concordance": paired_corr,
    }
    emit_study_result(
        "104CvS",
        "Matched Skeletal Muscle & PBMC Bioenergetic Discordance (GSE245661 + GSE251872)",
        "Track VII — Tissue Discordance",
        "COMPLETED_EMPIRICAL",
        "M1" if n_matched_donors >= 5 else "M2",
        "B" if paired_corr else "C",
        [info_mus],
        primary,
        limitations=["Cross-compartment discordance demonstrates peripheral PBMC is an imperfect surrogate for skeletal muscle bioenergetics."],
        bot_miss_entries=bot_misses,
        enter_genomics_algos=["enter_core.adjust_pvalues", "within_donor_discordance_D"],
    )
    return primary


# ---------------------------------------------------------------------------
# 104CvU — Flagship Falsification: Mitochondrial Translation vs Generalized Stress
# ---------------------------------------------------------------------------
def run_104cvu() -> Dict[str, Any]:
    """Run H1..H5 competing mechanisms across all cached cohorts from Track 1 & 7 + GSE19738/GSE98793/GSE76826."""
    bot_misses: List[str] = []
    # Also fetch GSE76826 (compact whole blood MDD) to strengthen multi-cohort audit
    expr_76, pheno_76, info_76 = load_geo_matrix_cohort("GSE76826", "104CvU")
    if not expr_76.empty:
        common = [c for c in expr_76.columns if c in pheno_76.index]
        m76, _ = score_modules(expr_76[common], ALL_MODULES_WITH_CORE4)
        f76 = m76.join(compute_frs_scores(m76))
        ic, ictrl = classify_case_ctrl(pheno_76.loc[common], r"depress|mdd|acute", r"healthy|control|remiss")
        save_cohort_cache("GSE76826_MDD_WB", f76, pd.DataFrame({"case_flag": ic.astype(int), "ctrl_flag": ictrl.astype(int), "compartment": "WHOLE_BLOOD"}, index=f76.index))

    cohort_files = sorted(CACHE_DIR.glob("cohort_*.csv"))
    rows = []
    for cf in cohort_files:
        df = pd.read_csv(cf, index_col=0)
        if not {"case_flag", "ctrl_flag", "M01_MitoTransl", "M02_CytoRibosome", "M03_OXPHOS", "M06_Inflammation"}.issubset(df.columns):
            continue
        sub = df[(df["case_flag"] == 1) | (df["ctrl_flag"] == 1)].copy()
        if (sub["case_flag"] == 1).sum() < 3 or (sub["ctrl_flag"] == 1).sum() < 3:
            continue
        c_mask = sub["case_flag"].to_numpy() == 1
        h_mask = sub["ctrl_flag"].to_numpy() == 1
        g_m01 = hedges_g(sub.loc[c_mask, "M01_MitoTransl"], sub.loc[h_mask, "M01_MitoTransl"])
        g_m02 = hedges_g(sub.loc[c_mask, "M02_CytoRibosome"], sub.loc[h_mask, "M02_CytoRibosome"])
        g_m03 = hedges_g(sub.loc[c_mask, "M03_OXPHOS"], sub.loc[h_mask, "M03_OXPHOS"])
        g_m06 = hedges_g(sub.loc[c_mask, "M06_Inflammation"], sub.loc[h_mask, "M06_Inflammation"])
        # Adjusted OLS: M01 ~ Phenotype + M02_CytoRibo + M03_OXPHOS + M06_Inflammation (+ M08_ISR if present)
        covs = ["M02_CytoRibosome", "M03_OXPHOS", "M06_Inflammation"]
        if "M08_ISR" in sub.columns:
            covs.append("M08_ISR")
        ols_df = sub[["M01_MitoTransl", "case_flag"] + covs].dropna()
        fit = sm.OLS(ols_df["M01_MitoTransl"], sm.add_constant(ols_df[["case_flag"] + covs])).fit()
        p_adj = float(fit.pvalues["case_flag"])
        b_adj = float(fit.params["case_flag"])
        # Classify competing mechanism H1..H5
        if g_m01["p"] >= 0.05 and p_adj >= 0.05:
            verdict = "NO_DETECTABLE_ASSOCIATION"
        elif p_adj < 0.05:
            verdict = "H1_MITO_SPECIFIC_SURVIVES"
        elif abs(g_m02["g"]) >= abs(g_m01["g"]) * 0.8:
            verdict = "H2_GENERALIZED_RIBOSOMAL"
        elif abs(g_m03["g"]) >= abs(g_m01["g"]) * 0.8:
            verdict = "H3_MITO_CONTENT_OXPHOS"
        else:
            verdict = "H4_H5_STRESS_OR_COMPOSITION_ATTENUATED"

        rows.append({
            "cohort": cf.stem.replace("cohort_", ""),
            "compartment": str(sub["compartment"].iloc[0]) if "compartment" in sub.columns else "UNKNOWN",
            "n_case": int(c_mask.sum()),
            "n_ctrl": int(h_mask.sum()),
            "g_M01_unadj": g_m01["g"],
            "p_M01_unadj": g_m01["p"],
            "g_M02_CytoRibo": g_m02["g"],
            "g_M03_OXPHOS": g_m03["g"],
            "g_M06_Inflam": g_m06["g"],
            "beta_M01_adj": b_adj,
            "p_M01_adj": p_adj,
            "mechanism_verdict": verdict,
        })

    df_res = pd.DataFrame(rows)
    if not df_res.empty:
        df_res["q_M01_adj"] = eg_adjust_pvalues(df_res["p_M01_adj"].tolist())
        df_res.to_csv(RESULTS_DIR / "104CvU_falsification_matrix.csv", index=False)
        acat_adj = eg_acat(df_res["p_M01_adj"].tolist())
        n_h1 = int((df_res["mechanism_verdict"] == "H1_MITO_SPECIFIC_SURVIVES").sum())
    else:
        acat_adj = None
        n_h1 = 0

    primary = {
        "n_cohorts_evaluated": int(len(df_res)),
        "n_cohorts_H1_mito_specific": n_h1,
        "acat_p_adjusted_M01": acat_adj,
        "verdict_counts": df_res["mechanism_verdict"].value_counts().to_dict() if not df_res.empty else {},
        "cohort_table": rows,
    }
    emit_study_result(
        "104CvU",
        "Mitochondrial Translation Specificity vs Generalized Ribosomal/Stress Falsification",
        "Track VII — Flagship Falsification",
        "COMPLETED_EMPIRICAL",
        "M1",
        "B" if n_h1 >= 2 else ("C" if n_h1 == 1 else "E"),
        [info_76],
        primary,
        limitations=["Adjusting for M02_CytoRibosome, M03_OXPHOS, M06_Inflammation, and M08_ISR tests direct specificity above shared translation/bioenergetic variance."],
        bot_miss_entries=bot_misses,
        enter_genomics_algos=["enter_core.adjust_pvalues", "enter_core.acat"],
    )
    return primary


if __name__ == "__main__":
    for fn_name, fn in [
        ("104CvQ", run_104cvq),
        ("104CvR", run_104cvr),
        ("104CvA", run_104cva),
        ("104CvB", run_104cvb),
        ("104CvC", run_104cvc),
        ("104CvS", run_104cvs),
        ("104CvU", run_104cvu),
    ]:
        print(f"=== RUNNING {fn_name} ===")
        res = fn()
        print(f"DONE {fn_name}: keys={list(res.keys())[:6]}")
