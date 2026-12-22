"""102CvG v6.0: Strict FEP Multi-Cohort Blood Methylation Meta-Analysis & Smoking/Cell-Type Confounder Audit."""
from __future__ import annotations

import gzip
import json
import pathlib
import re
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

from .governance import GOVERNANCE, bh_fdr, compute_lambda_gc, dersimonian_laird

MHC_CHR = "6"
MHC_START = 25_000_000
MHC_END = 34_000_000
DMR_MAX_GAP_BP = 2000
DMR_MIN_CPGS = 3
DMR_SEED_P = 0.01

SMOKING_CPGS = ["cg05575921", "cg03636183", "cg19859270", "cg21566642", "cg05951221", "cg01940273"]

LEUKOCYTE_LINEAGES: Dict[str, List[str]] = {
    "CD4T": ["cg07728874", "cg05044173", "cg25939861", "cg00219921", "cg01798813"],
    "CD8T": ["cg23180938", "cg04468741", "cg10480329", "cg17078393", "cg07545925"],
    "NK": ["cg25600606", "cg02508743", "cg03753191", "cg12799895", "cg22381196"],
    "Bcell": ["cg16867657", "cg07553761", "cg11807280", "cg08234504", "cg13525276"],
    "Mono": ["cg19814518", "cg23244761", "cg01620164", "cg10488260", "cg04955333"],
    "Gran": ["cg05398700", "cg09792881", "cg17605084", "cg25838968", "cg03693099"],
}

HEADLINE_DMR_GENES = {"CHKB", "CPT1B", "CHKB-CPT1B", "SLC44A4", "BHMT2", "DMGDH", "SDHAF1"}
PANEL_NON_MHC_GENES = ["CHKB", "CPT1B", "BHMT2", "DMGDH", "SDHAF1", "CACNA1C", "TRPM2", "SLC12A5"]
PANEL_MHC_GENES = ["GABBR1", "SLC44A4"]

MODULES: Dict[str, List[str]] = {
    "ClassA_Risk24": [
        "ANO6", "CACNB2", "GRM3", "PDLIM4", "NKX3-1", "MCOLN3", "MCOLN2",
        "KCND3", "TPT1", "TRPM2", "PSEN2", "EZR", "ATP2B2", "CPEB4", "CCR5",
        "ATP2C1", "P2RY6", "NMUR2", "ISCU", "SLC1A7", "TIPARP", "PLEKHA1",
        "SH2B3", "SYNGR1",
    ],
    "ClassB_Resil18": [
        "CFTR", "DHX8", "ZC3H12A", "DRD5", "HSPA1B", "TRPM6", "ZFP36L1",
        "ARL6IP5", "FGB", "FES", "P2RX4", "NCOA4", "NCOA3", "PSMD9", "TRPC6",
        "SIRT6", "NCDN", "SFRP5",
    ],
    "CGR_M1_LTP_Init": [
        "GRIN1", "GRIN2A", "GRIN2B", "GRIN2C", "GRIA1", "GRIA2", "GRIA3", "GRIA4",
        "CAMK2A", "CAMK2B", "CACNA1C", "CACNA1D", "PRKCA", "PRKCB", "CALM1",
        "CALM2", "CALM3", "CREB1", "GRM3", "GRM5", "CACNB2", "ORAI1",
    ],
    "CGR_M2_TrkB_mTOR_eEF2": [
        "BDNF", "NTRK2", "AKT1", "AKT2", "MTOR", "RPTOR", "RICTOR", "RPS6KB1",
        "EIF4EBP1", "EEF2", "EEF2K", "RHEB", "RHEBL1", "TSC1", "TSC2", "MAPK1",
        "MAPK3", "GSK3B", "PIK3CA", "PIK3R1", "ULK1",
    ],
    "CGR_M3_Actin_Spine": [
        "ACTB", "ACTG1", "RAC1", "CDC42", "RHOA", "PAK1", "PAK3", "LIMK1",
        "CFL1", "ARPC2", "ARPC3", "WASF1", "CYFIP1", "CYFIP2", "CTTN", "DBN1",
        "KALRN", "TIAM1", "ROCK1", "ROCK2", "EZR",
    ],
    "CGR_M4_Adhesion_PSD": [
        "DLG4", "DLG3", "SHANK1", "SHANK2", "SHANK3", "HOMER1", "HOMER2",
        "NLGN1", "NLGN2", "NLGN3", "NRXN1", "NRXN3", "CDH2", "NCAM1",
        "SYNGAP1", "GRIP1", "PICK1", "SLC12A5", "NCDN", "GABBR1",
    ],
    "CGR_M5_Vesicle_VATPase": [
        "SYN1", "SYN2", "SYT1", "SNAP25", "VAMP2", "STX1A", "STXBP1", "SYNGR1",
        "SV2A", "SV2B", "RAB3A", "ATP6V0D1", "ATP6V1C1", "ATP6V1D", "ATP6V1E2",
        "ATP6V0A1", "ATP6V1A", "SLC17A7", "P2RX4",
    ],
    "CGR_M6_Astro_Redox": [
        "SLC1A2", "SLC1A3", "SLC1A7", "GLUL", "GLS", "SLC38A3", "SLC7A11",
        "GCLC", "GCLM", "GSS", "GSR", "GPX1", "GPX4", "NFE2L2", "HMOX1",
        "SOD2", "AQP4", "GJA1", "HSPA1B", "SIRT6",
    ],
    "CGR_M7_Bioenergetic_ZnCu_Lipid": [
        "PPARA", "PPARG", "PPARD", "PPARGC1A", "CPT1A", "CPT1B", "ACADM",
        "ACADVL", "HADHA", "ACOX1", "MRPL12", "MRPS12", "TUFM", "GFM1",
        "OPA1", "MFN1", "MFN2", "DNM1L", "ATP7A", "ATP7B", "MT1A", "MT1E",
        "MT1F", "MT1G", "MT1X", "MT2A", "SOD1", "ATOX1", "PSMD9", "ISCU",
        "PRKAG3", "SLC30A1", "SLC39A1", "SLC39A8",
    ],
}


def _parse_series_manifest(series_gz: pathlib.Path, gse_id: str) -> pd.DataFrame:
    gsm_ids: List[str] = []
    titles: List[str] = []
    char_rows: List[List[str]] = []
    with gzip.open(series_gz, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                gsm_ids = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_rows.append([x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]])

    recs = []
    for i, gsm in enumerate(gsm_ids):
        title = titles[i] if i < len(titles) else gsm
        m_sent = re.search(r"(\d{9,}_R\d{2}C\d{2})", title)
        sentrix = m_sent.group(1) if m_sent else title.split()[0]
        kv: Dict[str, str] = {}
        for row in char_rows:
            if i < len(row) and ":" in row[i]:
                k, v = row[i].split(":", 1)
                kv[k.strip().lower()] = v.strip()
        raw_st = (kv.get("status") or kv.get("phenotype") or "").strip().upper()
        if raw_st in ("FEP", "CASE"):
            status = "FEP"
        elif raw_st in ("CON", "CONTROL", "CTRL"):
            status = "CTRL"
        elif raw_st in ("SCZ", "CHRONIC", "SCHIZOPHRENIA"):
            status = "SCZ_CHRONIC"
        else:
            status = "OTHER"
        raw_sex = (kv.get("sex") or kv.get("gender") or "").strip().lower()
        sex = 1.0 if raw_sex.startswith("m") else (0.0 if raw_sex.startswith("f") else np.nan)
        raw_age = kv.get("age") or kv.get("ageatbloodcollection") or ""
        m_age = re.search(r"\d+(\.\d+)?", raw_age)
        age = float(m_age.group(0)) if m_age else np.nan
        recs.append({"sentrix": sentrix, "gsm": gsm, "gse": gse_id, "status": status, "sex": sex, "age": age})
    return pd.DataFrame(recs).drop_duplicates("sentrix").set_index("sentrix")


def _load_beta_matrix(tsv_gz: pathlib.Path, manifest: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
    df = pd.read_csv(tsv_gz, sep="\t", index_col=0, low_memory=False)
    df.columns = [c.strip().strip('"') for c in df.columns]
    common = [c for c in df.columns if c in manifest.index]
    df = df[common].apply(pd.to_numeric, errors="coerce")
    meta = manifest.loc[common].copy()
    return df, meta


def _build_deep_covariates(beta_df: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    cov = pd.DataFrame(index=meta.index)
    cov["age"] = meta["age"]
    cov["sex"] = meta["sex"]
    # Smoking score: mean inverted beta across 6 canonical hypomethylation smoking CpGs (higher = heavier smoking)
    smk_present = [c for c in SMOKING_CPGS if c in beta_df.index]
    if smk_present:
        # Standardize each probe then invert so higher score = stronger smoking hypomethylation
        sub_s = beta_df.loc[smk_present]
        z_s = sub_s.sub(sub_s.mean(axis=1), axis=0).div(sub_s.std(axis=1).replace(0, np.nan), axis=0)
        cov["smoking_score"] = -z_s.mean(axis=0)
        if "cg05575921" in beta_df.index:
            cov["ahrr_cg05575921"] = beta_df.loc["cg05575921"]
    else:
        cov["smoking_score"] = np.nan
    for lin, probes in LEUKOCYTE_LINEAGES.items():
        pr = [c for c in probes if c in beta_df.index]
        if pr:
            cov[f"leuk_{lin}"] = beta_df.loc[pr].mean(axis=0)
    return cov


def _vectorized_ewas(beta_df: pd.DataFrame, y_case: np.ndarray, cov_df: pd.DataFrame, cov_cols: List[str]) -> pd.DataFrame:
    """Vectorized OLS EWAS across all probes using complete-case covariates (no silent imputation)."""
    keep = np.isfinite(y_case)
    usable_covs = []
    for c in cov_cols:
        if c in cov_df.columns:
            v = cov_df[c].to_numpy(dtype=float)
            # Only include covariate if >=75% non-missing (e.g. GSE152027 has some NA ages)
            if np.isfinite(v).mean() >= 0.75 and np.nanstd(v) > 1e-8:
                keep &= np.isfinite(v)
                usable_covs.append(c)
    idx = np.where(keep)[0]
    n = len(idx)
    X_cols = [np.ones(n, dtype=float), y_case[idx].astype(float)]
    for c in usable_covs:
        v = cov_df[c].to_numpy(dtype=float)[idx]
        X_cols.append((v - np.mean(v)) / np.std(v))
    X = np.column_stack(X_cols)
    p = X.shape[1]
    df_res = n - p
    XtX_inv = np.linalg.pinv(X.T @ X)
    c11 = XtX_inv[1, 1]

    Y = beta_df.iloc[:, idx].to_numpy(dtype=float)
    # Drop probes with any NaN in kept samples (strict MISSING_AS_ZERO=False, SILENT_IMPUTATION=False)
    valid_probe = np.isfinite(Y).all(axis=1)
    Y_v = Y[valid_probe]
    coef = (Y_v @ X) @ XtX_inv.T
    resid = Y_v - coef @ X.T
    s2 = np.sum(resid ** 2, axis=1) / max(df_res, 1)
    se = np.sqrt(np.maximum(s2 * c11, 1e-18))
    t_val = coef[:, 1] / se
    p_val = 2.0 * stats.t.sf(np.abs(t_val), df=max(df_res, 1))

    out = pd.DataFrame({
        "cpg": beta_df.index[valid_probe],
        "beta": coef[:, 1],
        "se": se,
        "t": t_val,
        "p": p_val,
        "n_samples": n,
        "n_case": int(y_case[idx].sum()),
        "n_ctrl": int((1 - y_case[idx]).sum()),
    }).set_index("cpg")
    return out


def _call_spatial_dmrs(meta_df: pd.DataFrame) -> List[Dict[str, Any]]:
    dmrs = []
    sub = meta_df[(meta_df["chr"].isin([str(i) for i in range(1, 23)])) & (meta_df["pos"] > 0)].copy()
    sub = sub.sort_values(["chr", "pos"])
    for chrom, g in sub.groupby("chr"):
        sig = g[g["p_fe"] < DMR_SEED_P]
        if len(sig) < DMR_MIN_CPGS:
            continue
        positions = sig["pos"].to_numpy()
        cpgs = sig.index.to_numpy()
        betas = sig["beta_fe"].to_numpy()
        pvals = sig["p_fe"].to_numpy()
        genes_col = sig["primary_gene"].to_numpy()
        cluster = [0]
        for k in range(1, len(positions)):
            if positions[k] - positions[k - 1] <= DMR_MAX_GAP_BP:
                cluster.append(k)
            else:
                if len(cluster) >= DMR_MIN_CPGS:
                    idx = np.array(cluster)
                    g_set = sorted({x for x in genes_col[idx] if x})
                    st = int(positions[idx[0]])
                    en = int(positions[idx[-1]])
                    is_mhc = (str(chrom) == MHC_CHR) and (en >= MHC_START) and (st <= MHC_END)
                    dmrs.append({
                        "chr": str(chrom), "start": st, "end": en,
                        "n_cpgs": int(len(idx)),
                        "mean_beta": round(float(np.mean(betas[idx])), 5),
                        "min_p": float(np.min(pvals[idx])),
                        "sign_consistency": round(float(max(np.mean(betas[idx] > 0), np.mean(betas[idx] < 0))), 3),
                        "is_mhc": is_mhc,
                        "genes": g_set,
                        "lead_cpg": str(cpgs[idx[int(np.argmin(pvals[idx]))]]),
                    })
                cluster = [k]
        if len(cluster) >= DMR_MIN_CPGS:
            idx = np.array(cluster)
            g_set = sorted({x for x in genes_col[idx] if x})
            st = int(positions[idx[0]])
            en = int(positions[idx[-1]])
            is_mhc = (str(chrom) == MHC_CHR) and (en >= MHC_START) and (st <= MHC_END)
            dmrs.append({
                "chr": str(chrom), "start": st, "end": en,
                "n_cpgs": int(len(idx)),
                "mean_beta": round(float(np.mean(betas[idx])), 5),
                "min_p": float(np.min(pvals[idx])),
                "sign_consistency": round(float(max(np.mean(betas[idx] > 0), np.mean(betas[idx] < 0))), 3),
                "is_mhc": is_mhc,
                "genes": g_set,
                "lead_cpg": str(cpgs[idx[int(np.argmin(pvals[idx]))]]),
            })
    dmrs.sort(key=lambda d: d["min_p"])
    return dmrs


def _cross_cohort_classifier(
    df26: pd.DataFrame, cov26: pd.DataFrame, y26: np.ndarray,
    df27: pd.DataFrame, cov27: pd.DataFrame, y27: np.ndarray,
    meta_df: pd.DataFrame, rng: np.random.Generator,
) -> Dict[str, Any]:
    """Strict cross-cohort classifier: Train GSE152026 -> Test GSE152027 (and reverse)."""
    cov_cols = ["sex", "smoking_score"] + [f"leuk_{k}" for k in LEUKOCYTE_LINEAGES]

    def _locus_matrix(beta_df: pd.DataFrame, genes: List[str]) -> pd.DataFrame:
        out = pd.DataFrame(index=beta_df.columns)
        for g in genes:
            cpgs = [c for c in meta_df[meta_df["primary_gene"] == g].sort_values("p_fe").index[:3] if c in beta_df.index]
            if cpgs:
                out[f"loc_{g}"] = beta_df.loc[cpgs].mean(axis=0)
        return out

    non_mhc_26 = _locus_matrix(df26, PANEL_NON_MHC_GENES)
    non_mhc_27 = _locus_matrix(df27, PANEL_NON_MHC_GENES)
    mhc_26 = _locus_matrix(df26, PANEL_MHC_GENES)
    mhc_27 = _locus_matrix(df27, PANEL_MHC_GENES)
    shared_non_mhc = sorted(set(non_mhc_26.columns) & set(non_mhc_27.columns))
    shared_mhc = sorted(set(mhc_26.columns) & set(mhc_27.columns))

    def _eval_dir(Xtr_base, Xtr_nm, Xtr_mhc, y_tr, Xte_base, Xte_nm, Xte_mhc, y_te):
        tr_df = pd.concat([Xtr_base, Xtr_nm, Xtr_mhc], axis=1)
        te_df = pd.concat([Xte_base, Xte_nm, Xte_mhc], axis=1)
        ok_tr = tr_df.notna().all(axis=1).to_numpy() & np.isfinite(y_tr)
        ok_te = te_df.notna().all(axis=1).to_numpy() & np.isfinite(y_te)
        y_tr_c, y_te_c = y_tr[ok_tr].astype(int), y_te[ok_te].astype(int)

        def _fit_prob(cols):
            sc = StandardScaler()
            Xtr = sc.fit_transform(tr_df.loc[ok_tr, cols].to_numpy())
            Xte = sc.transform(te_df.loc[ok_te, cols].to_numpy())
            clf = LogisticRegression(C=0.5, max_iter=1000, random_state=10208)
            clf.fit(Xtr, y_tr_c)
            return clf.predict_proba(Xte)[:, 1]

        c_base = list(Xtr_base.columns)
        p_base = _fit_prob(c_base)
        p_nm = _fit_prob(c_base + shared_non_mhc)
        p_all = _fit_prob(c_base + shared_non_mhc + shared_mhc)
        auc_base = float(roc_auc_score(y_te_c, p_base))
        auc_nm = float(roc_auc_score(y_te_c, p_nm))
        auc_all = float(roc_auc_score(y_te_c, p_all))

        # 500x bootstrap for delta AUC (Full vs Base)
        deltas = []
        n_te = len(y_te_c)
        for _ in range(500):
            bi = rng.integers(0, n_te, size=n_te)
            if len(np.unique(y_te_c[bi])) < 2:
                continue
            deltas.append(float(roc_auc_score(y_te_c[bi], p_all[bi]) - roc_auc_score(y_te_c[bi], p_base[bi])))
        return {
            "n_train": int(len(y_tr_c)),
            "n_test": int(len(y_te_c)),
            "auc_base_cov_only": round(auc_base, 4),
            "auc_plus_non_mhc": round(auc_nm, 4),
            "auc_plus_full_panel": round(auc_all, 4),
            "delta_auc_full_vs_base": round(auc_all - auc_base, 4),
            "delta_auc_ci95": [round(float(np.percentile(deltas, 2.5)), 4), round(float(np.percentile(deltas, 97.5)), 4)] if deltas else None,
        }

    return {
        "shared_non_mhc_loci": [c.replace("loc_", "") for c in shared_non_mhc],
        "shared_mhc_loci": [c.replace("loc_", "") for c in shared_mhc],
        "train_GSE152026_test_GSE152027": _eval_dir(
            cov26[cov_cols], non_mhc_26[shared_non_mhc], mhc_26[shared_mhc], y26,
            cov27[cov_cols], non_mhc_27[shared_non_mhc], mhc_27[shared_mhc], y27,
        ),
        "train_GSE152027_test_GSE152026": _eval_dir(
            cov27[cov_cols], non_mhc_27[shared_non_mhc], mhc_27[shared_mhc], y27,
            cov26[cov_cols], non_mhc_26[shared_non_mhc], mhc_26[shared_mhc], y26,
        ),
    }


def run_102cvg(cache_102c: pathlib.Path, seed: int = 10208) -> Dict[str, Any]:
    rng = np.random.default_rng(seed)

    with open(cache_102c / "gpl13534_target_annot.json") as f:
        annot = json.load(f)

    # 1. Load live GSE152026 (EU-GEI EPIC) & GSE152027 (IoPPN 450K)
    man26 = _parse_series_manifest(cache_102c / "GSE152026_series_matrix.txt.gz", "GSE152026")
    man27 = _parse_series_manifest(cache_102c / "GSE152027_series_matrix.txt.gz", "GSE152027")
    beta26_all, meta26_all = _load_beta_matrix(cache_102c / "GSE152026_extracted.tsv.gz", man26)
    beta27_all, meta27_all = _load_beta_matrix(cache_102c / "GSE152027_extracted.tsv.gz", man27)

    # Filter strict FEP vs CTRL
    m26_fep = meta26_all[meta26_all["status"].isin(["FEP", "CTRL"])]
    b26_fep = beta26_all[m26_fep.index]
    y26_fep = (m26_fep["status"] == "FEP").to_numpy(dtype=float)
    cov26 = _build_deep_covariates(b26_fep, m26_fep)

    m27_fep = meta27_all[meta27_all["status"].isin(["FEP", "CTRL"])]
    b27_fep = beta27_all[m27_fep.index]
    y27_fep = (m27_fep["status"] == "FEP").to_numpy(dtype=float)
    cov27 = _build_deep_covariates(b27_fep, m27_fep)

    # 2. Smoking & Leukocyte Confounder Audit (FEP vs CTRL differences)
    confounder_audit = {}
    for cid, cov_d, y_v in [("GSE152026", cov26, y26_fep), ("GSE152027", cov27, y27_fep)]:
        c_rows = {}
        for col in ["smoking_score", "ahrr_cg05575921"] + [f"leuk_{k}" for k in LEUKOCYTE_LINEAGES]:
            if col not in cov_d.columns:
                continue
            v = cov_d[col].to_numpy(dtype=float)
            v1 = v[(y_v == 1) & np.isfinite(v)]
            v0 = v[(y_v == 0) & np.isfinite(v)]
            if len(v1) >= 5 and len(v0) >= 5:
                t_st, p_st = stats.ttest_ind(v1, v0, equal_var=False)
                c_rows[col] = {
                    "fep_mean": round(float(np.mean(v1)), 4),
                    "ctrl_mean": round(float(np.mean(v0)), 4),
                    "diff": round(float(np.mean(v1) - np.mean(v0)), 4),
                    "welch_t": round(float(t_st), 3),
                    "p": float(p_st),
                }
        confounder_audit[cid] = c_rows

    # 3. 3-Model EWAS + Genomic Inflation Lambda_GC on background probes
    deep_covs = ["age", "sex", "smoking_score"] + [f"leuk_{k}" for k in LEUKOCYTE_LINEAGES]
    bg_probes = {c for c, v in annot.items() if v.get("is_bg")}

    ewas26_m0 = _vectorized_ewas(b26_fep, y26_fep, cov26, [])
    ewas26_m2 = _vectorized_ewas(b26_fep, y26_fep, cov26, deep_covs)
    ewas27_m0 = _vectorized_ewas(b27_fep, y27_fep, cov27, [])
    ewas27_m2 = _vectorized_ewas(b27_fep, y27_fep, cov27, deep_covs)

    lambda_audit = {
        "GSE152026_M0_unadjusted_lambda_bg": round(compute_lambda_gc(ewas26_m0.loc[ewas26_m0.index.isin(bg_probes), "p"]) or 0.0, 4),
        "GSE152026_M2_deep_adj_lambda_bg": round(compute_lambda_gc(ewas26_m2.loc[ewas26_m2.index.isin(bg_probes), "p"]) or 0.0, 4),
        "GSE152027_M0_unadjusted_lambda_bg": round(compute_lambda_gc(ewas27_m0.loc[ewas27_m0.index.isin(bg_probes), "p"]) or 0.0, 4),
        "GSE152027_M2_deep_adj_lambda_bg": round(compute_lambda_gc(ewas27_m2.loc[ewas27_m2.index.isin(bg_probes), "p"]) or 0.0, 4),
    }

    # 4. Fixed-Effect (IVW) & Random-Effect (DerSimonian-Laird) Meta-Analysis across shared CpGs
    shared_cpgs = sorted(set(ewas26_m2.index) & set(ewas27_m2.index))
    meta_recs = []
    for cpg in shared_cpgs:
        r26 = ewas26_m2.loc[cpg]
        r27 = ewas27_m2.loc[cpg]
        dl = dersimonian_laird([r26["beta"], r27["beta"]], [r26["se"], r27["se"]])
        info = annot.get(cpg, {})
        genes = info.get("genes", [])
        chrom = str(info.get("chr", ""))
        pos = int(info.get("pos", -1))
        is_mhc = (chrom == MHC_CHR) and (MHC_START <= pos <= MHC_END)
        meta_recs.append({
            "cpg": cpg,
            "chr": chrom,
            "pos": pos,
            "primary_gene": genes[0] if genes else "",
            "all_genes": ";".join(genes),
            "is_mhc": is_mhc,
            "is_target": bool(info.get("is_target")),
            "is_bg": bool(info.get("is_bg")),
            "beta_26": float(r26["beta"]),
            "p_26": float(r26["p"]),
            "beta_27": float(r27["beta"]),
            "p_27": float(r27["p"]),
            "same_sign": bool(np.sign(r26["beta"]) == np.sign(r27["beta"])),
            "beta_fe": dl["beta_fe"],
            "se_fe": dl["se_fe"],
            "z_fe": dl["z_fe"],
            "p_fe": dl["p_fe"],
            "beta_re": dl["beta_re"],
            "p_re": dl["p_re"],
            "I2": dl["I2"],
        })
    meta_df = pd.DataFrame(meta_recs).set_index("cpg")
    meta_df["q_bh_fe"] = bh_fdr(meta_df["p_fe"].to_numpy(dtype=float))
    lambda_audit["Meta_M2_FE_lambda_bg"] = round(
        compute_lambda_gc(meta_df.loc[meta_df["is_bg"], "p_fe"]) or 0.0, 4
    )

    # 5. Spatial DMRs & MHC Exclusion Audit
    dmrs = _call_spatial_dmrs(meta_df)
    n_fdr05_all = int((meta_df["q_bh_fe"] < 0.05).sum())
    n_fdr05_nomhc = int(((meta_df["q_bh_fe"] < 0.05) & (~meta_df["is_mhc"])).sum())

    # 6. CGR 9-Module Enrichment (Full vs No-MHC vs Leave-DMR-Out, 1000x permutation on gene-level max |Z|)
    def _gene_table(df_in: pd.DataFrame, exclude_mhc: bool = False, exclude_dmr: bool = False) -> pd.DataFrame:
        sub = df_in[df_in["primary_gene"] != ""].copy()
        if exclude_mhc:
            sub = sub[~sub["is_mhc"]]
        if exclude_dmr:
            sub = sub[~sub["primary_gene"].isin(HEADLINE_DMR_GENES)]
        sub["abs_z"] = sub["z_fe"].abs()
        g = sub.groupby("primary_gene").agg(
            n_cpgs=("abs_z", "size"),
            max_abs_z=("abs_z", "max"),
            mean_abs_z=("abs_z", "mean"),
            min_p=("p_fe", "min"),
        )
        return g

    g_full = _gene_table(meta_df, False, False)
    g_nomhc = _gene_table(meta_df, True, False)
    g_ldo = _gene_table(meta_df, True, True)

    mod_audit = []
    for mname, glist in MODULES.items():
        row_m = {"module": mname, "n_defined": len(glist)}
        for tag, gdf in [("full", g_full), ("no_mhc", g_nomhc), ("no_mhc_ldo", g_ldo)]:
            present = [g for g in glist if g in gdf.index]
            if len(present) < 3:
                row_m[f"{tag}_n"] = len(present)
                row_m[f"{tag}_mean_abs_z"] = None
                row_m[f"{tag}_p_perm"] = None
                continue
            obs = float(gdf.loc[present, "mean_abs_z"].mean())
            bg_vals = gdf["mean_abs_z"].to_numpy(dtype=float)
            n_bg = len(bg_vals)
            k = len(present)
            idx_p = rng.integers(0, n_bg, size=(1000, k))
            perm_means = bg_vals[idx_p].mean(axis=1)
            p_p = float((np.sum(perm_means >= obs) + 1.0) / 1001.0)
            row_m[f"{tag}_n"] = len(present)
            row_m[f"{tag}_mean_abs_z"] = round(obs, 4)
            row_m[f"{tag}_p_perm"] = round(p_p, 5)
        mod_audit.append(row_m)
    # Apply BH-FDR across modules for full and no_mhc
    for tag in ["full", "no_mhc", "no_mhc_ldo"]:
        ps = [r[f"{tag}_p_perm"] if r[f"{tag}_p_perm"] is not None else np.nan for r in mod_audit]
        qs = bh_fdr(ps)
        for r, q in zip(mod_audit, qs):
            r[f"{tag}_q_bh"] = round(float(q), 5) if np.isfinite(q) else None

    # 7. Chronic SCZ vs FEP Progression Check in GSE152027
    m27_chr = meta27_all[meta27_all["status"].isin(["SCZ_CHRONIC", "CTRL"])]
    prog_summary = {}
    if int((m27_chr["status"] == "SCZ_CHRONIC").sum()) >= 10:
        b27_chr = beta27_all[m27_chr.index]
        y27_chr = (m27_chr["status"] == "SCZ_CHRONIC").to_numpy(dtype=float)
        cov27_chr = _build_deep_covariates(b27_chr, m27_chr)
        ewas27_chr = _vectorized_ewas(b27_chr, y27_chr, cov27_chr, deep_covs)
        top_fep_cpgs = meta_df[meta_df["p_fe"] < 0.01].index.intersection(ewas27_chr.index)
        if len(top_fep_cpgs) >= 10:
            r_pr, p_pr = stats.pearsonr(meta_df.loc[top_fep_cpgs, "beta_fe"], ewas27_chr.loc[top_fep_cpgs, "beta"])
            sign_pr = float(np.mean(np.sign(meta_df.loc[top_fep_cpgs, "beta_fe"]) == np.sign(ewas27_chr.loc[top_fep_cpgs, "beta"])))
            prog_summary = {
                "n_chronic_scz": int((m27_chr["status"] == "SCZ_CHRONIC").sum()),
                "n_ctrl": int((m27_chr["status"] == "CTRL").sum()),
                "n_fep_p01_cpgs_tested": int(len(top_fep_cpgs)),
                "pearson_r_fep_vs_chronic": round(float(r_pr), 4),
                "pearson_p": float(p_pr),
                "sign_concordance": round(sign_pr, 4),
            }

    # 8. Strict Cross-Cohort FEP Classifier
    clf_res = _cross_cohort_classifier(b26_fep, cov26, y26_fep, b27_fep, cov27, y27_fep, meta_df, rng)

    top_cpgs = meta_df.sort_values("p_fe").head(20).reset_index().to_dict(orient="records")

    return {
        "arm": "102CvG",
        "version": "v6.0",
        "governance": GOVERNANCE,
        "cohorts": {
            "GSE152026_EUGEI_EPIC": {
                "n_total": int(len(meta26_all)),
                "status_counts": meta26_all["status"].value_counts().to_dict(),
                "n_cpgs_extracted": int(len(beta26_all)),
            },
            "GSE152027_IoPPN_450K": {
                "n_total": int(len(meta27_all)),
                "status_counts": meta27_all["status"].value_counts().to_dict(),
                "n_cpgs_extracted": int(len(beta27_all)),
            },
            "shared_cpgs_meta_analyzed": int(len(meta_df)),
        },
        "confounder_audit": confounder_audit,
        "lambda_gc_audit": lambda_audit,
        "meta_summary": {
            "n_fdr05_all": n_fdr05_all,
            "n_fdr05_non_mhc": n_fdr05_nomhc,
            "n_p001_all": int((meta_df["p_fe"] < 0.001).sum()),
            "n_spatial_dmrs": len(dmrs),
            "n_non_mhc_dmrs": sum(1 for d in dmrs if not d["is_mhc"]),
        },
        "top_meta_cpgs": top_cpgs,
        "spatial_dmrs": dmrs[:25],
        "cgr_module_enrichment": mod_audit,
        "fep_to_chronic_progression": prog_summary,
        "cross_cohort_classifier": clf_res,
    }
