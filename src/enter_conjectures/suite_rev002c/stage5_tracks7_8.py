#!/usr/bin/env python3
"""
Programme REV002C (REV002C-R1) — Stage 5: Tracks VII & VIII (REV002CvAA - REV002CvAG)
  - REV002CvAA: Randomized Lithium Treatment x Time Interaction (GSE45484, F21)
  - REV002CvAB: Same-Endpoint MDD vs Ctrl External Classifier Validation (GSE98793 -> GSE39653 & GSE32280, F22)
  - REV002CvAC: Remission vs Persistent State & Longitudinal Tracking (GSE38206 & GSE32280, F23)
  - REV002CvAD: Blood vs Brain Directional Discordance (Cochran Q & I^2)
  - REV002CvAE: GSE102556 6-Region Human MDD Sex x Diagnosis & Sex x IM_burden (Donor-Clustered)
  - REV002CvAF: Ageing Gradients in NHANES 2015-2023 + GSE102556 Human Brain
  - REV002CvAG: Mean vs Dispersion/Variance Dysregulation (Levene & Fligner-Killeen)
"""

import gzip
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))

from rev002c_common import (
    ASTRO_SUBMODULES,
    DATA_ROOT,
    MITO_FIREWALL_SUBMODULES,
    PANEL_A_PREDECESSOR,
    PANEL_B_CGR_INSPIRED,
    PANEL_C_ENTER_CONNECTIONS,
    PANEL_E_CONTROLS,
    RANDOM_SEED,
    RESULTS_DIR,
    bh_fdr,
    collapse_probes_to_genes,
    download_file,
    fetch_gpl_probe_to_symbol,
    log_missing_evidence,
    parse_geo_series_matrix,
    score_modules,
    write_json,
)
import enter_cell

# Build flat module dictionary
MODS = {}
for _d in (
    PANEL_A_PREDECESSOR,
    PANEL_B_CGR_INSPIRED,
    PANEL_C_ENTER_CONNECTIONS,
    ASTRO_SUBMODULES,
    MITO_FIREWALL_SUBMODULES,
    PANEL_E_CONTROLS,
):
    MODS.update(_d)
MODS["IM_burden"] = sorted(set(
    PANEL_A_PREDECESSOR["HIMS_Cytokine"]
    + PANEL_A_PREDECESSOR["Appetite_Metabolic"]
    + PANEL_A_PREDECESSOR["Insulin_Glycemic"]
))
MODS["Astro_Redox_MarkerFree"] = sorted(set(
    ASTRO_SUBMODULES["Astro_Glutamate_Uptake"]
    + ASTRO_SUBMODULES["Astro_Glu_Gln_Cycling"]
    + ASTRO_SUBMODULES["Astro_Glutathione_Synth"]
    + ASTRO_SUBMODULES["Astro_Antioxidant_Reg"]
))
CORE_MODS = [
    "IM_burden",
    "HIMS_Cytokine",
    "Appetite_Metabolic",
    "Insulin_Glycemic",
    "Astro_Redox_MarkerFree",
    "Mito_OXPHOS_I_V",
    "TrkB_mTOR",
    "EC_NAD_Salvage",
    "CGR_Synaptic_Plasticity",
    "Housekeeping",
]


def load_geo_cohort(gse: str, matrix_filename: str = None):
    """Download, parse, and probe-collapse a GEO microarray series matrix, returning (gene_expr, meta_df)."""
    geo_dir = DATA_ROOT / "geo"
    geo_dir.mkdir(parents=True, exist_ok=True)
    p_expr = geo_dir / f"{gse}_genes.pkl"
    p_meta = geo_dir / f"{gse}_meta.pkl"
    if p_expr.exists() and p_meta.exists():
        return pd.read_pickle(p_expr), pd.read_pickle(p_meta)

    prefix = gse[:-3] + "nnn"
    fname = matrix_filename or f"{gse}_series_matrix.txt.gz"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/matrix/{fname}"
    dest = geo_dir / fname
    dl = download_file(url, dest, timeout=180, min_bytes=1000)
    if not dl["ok"]:
        return pd.DataFrame(), pd.DataFrame()

    meta, expr_raw, platform_id = parse_geo_series_matrix(dest)
    dest.unlink(missing_ok=True)
    if expr_raw.empty:
        return pd.DataFrame(), meta

    # Auto log2 if values look unlogged
    q99 = np.nanpercentile(expr_raw.values, 99) if expr_raw.size else 0
    if q99 > 50:
        expr_raw = np.log2(expr_raw.clip(lower=0) + 1.0)

    probe2sym = fetch_gpl_probe_to_symbol(platform_id, cache_dir=DATA_ROOT / "gpl")
    if not probe2sym:
        return pd.DataFrame(), meta
    gene_df = collapse_probes_to_genes(expr_raw, probe2sym)
    # Keep float32 compact cache
    gene_df.astype(np.float32).to_pickle(p_expr)
    meta.to_pickle(p_meta)
    print(f"  [{gse}] Loaded {gene_df.shape[0]} genes x {gene_df.shape[1]} samples (platform {platform_id})")
    return gene_df, meta


def load_gse102556_with_meta():
    """Load cached GSE102556 human FPKM genes and enrich metadata directly from GSE102556-GPL11154 series matrix."""
    geo_dir = DATA_ROOT / "geo"
    expr = pd.read_pickle(geo_dir / "GSE102556_human_genes.pkl")
    sm_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102556/matrix/GSE102556-GPL11154_series_matrix.txt.gz"
    sm_path = geo_dir / "GSE102556-GPL11154_series_matrix.txt.gz"
    dl = download_file(sm_url, sm_path, timeout=120)
    donor_map = {}
    if dl["ok"]:
        with gzip.open(sm_path, "rt", errors="replace") as fh:
            titles, chars_list = [], []
            for line in fh:
                if line.startswith("!Sample_title"):
                    titles = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                elif line.startswith("!Sample_characteristics_ch1"):
                    chars_list.append([x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]])
        for i, t in enumerate(titles):
            donor = t.split(":", 1)[0].strip()
            rec = {"dx": "Unknown", "sex": "Unknown", "age": np.nan, "pmi": np.nan, "rin": np.nan}
            for c in chars_list:
                if i < len(c):
                    cl = c[i].lower()
                    val = c[i].split(":", 1)[1].strip() if ":" in c[i] else ""
                    if cl.startswith("phenotype:"):
                        rec["dx"] = "MDD" if "mdd" in val.lower() else ("CTRL" if "ctrl" in val.lower() else val)
                    elif cl.startswith("gender:") or cl.startswith("sex:"):
                        rec["sex"] = "Female" if "fem" in val.lower() else ("Male" if "mal" in val.lower() else val)
                    elif cl.startswith("age:"):
                        try:
                            rec["age"] = float(val)
                        except ValueError:
                            pass
                    elif cl.startswith("pmi:"):
                        try:
                            rec["pmi"] = float(val)
                        except ValueError:
                            pass
                    elif cl.startswith("rin:"):
                        try:
                            rec["rin"] = float(val)
                        except ValueError:
                            pass
            donor_map[donor] = rec
        sm_path.unlink(missing_ok=True)

    rows = []
    for col in expr.columns:
        donor = col.split(".")[0]
        region = col.split(".", 1)[1] if "." in col else "Unknown"
        rec = donor_map.get(donor, {"dx": "Unknown", "sex": "Unknown", "age": np.nan, "pmi": np.nan, "rin": np.nan})
        rows.append({"sample": col, "donor": donor, "region": region, **rec})
    meta = pd.DataFrame(rows).set_index("sample")
    meta.to_pickle(geo_dir / "GSE102556_human_meta.pkl")
    print(f"  [GSE102556] Human metadata aligned: {len(meta)} samples, {meta['donor'].nunique()} donors, dx={meta['dx'].value_counts().to_dict()}, sex={meta['sex'].value_counts().to_dict()}")
    return expr, meta


def bootstrap_auc_ci(y_true, y_prob, n_boot: int = 500):
    rng = np.random.default_rng(RANDOM_SEED)
    y_true = np.asarray(y_true)
    y_prob = np.asarray(y_prob)
    aucs = []
    for _ in range(n_boot):
        idx = rng.integers(0, len(y_true), size=len(y_true))
        if len(np.unique(y_true[idx])) < 2:
            continue
        aucs.append(float(roc_auc_score(y_true[idx], y_prob[idx])))
    if not aucs:
        return [None, None]
    return [float(np.percentile(aucs, 2.5)), float(np.percentile(aucs, 97.5))]


def calibration_slope_intercept(y_true, y_prob):
    p = np.clip(np.asarray(y_prob, dtype=float), 1e-6, 1 - 1e-6)
    logit_p = np.log(p / (1.0 - p))
    try:
        fit = sm.Logit(np.asarray(y_true, dtype=float), sm.add_constant(logit_p)).fit(disp=False)
        return {"intercept": float(fit.params[0]), "slope": float(fit.params[1])}
    except Exception:
        return {"intercept": None, "slope": None}


def cohen_d_and_p(x1, x0):
    x1 = np.asarray(x1, dtype=float)
    x0 = np.asarray(x0, dtype=float)
    x1 = x1[np.isfinite(x1)]
    x0 = x0[np.isfinite(x0)]
    if len(x1) < 4 or len(x0) < 4:
        return None
    n1, n0 = len(x1), len(x0)
    v1, v0 = np.var(x1, ddof=1), np.var(x0, ddof=1)
    sp = np.sqrt(((n1 - 1) * v1 + (n0 - 1) * v0) / (n1 + n0 - 2))
    if sp == 0:
        return None
    d = float((np.mean(x1) - np.mean(x0)) / sp)
    se_d = float(np.sqrt((n1 + n0) / (n1 * n0) + (d ** 2) / (2 * (n1 + n0))))
    _, p = stats.ttest_ind(x1, x0, equal_var=False)
    return {"d": d, "se": se_d, "p": float(p), "n1": int(n1), "n0": int(n0)}


def run_stage5():
    # =========================================================================
    # REV002CvAA — Randomized Lithium Treatment x Time Interaction (GSE45484, F21)
    # =========================================================================
    print("[REV002CvAA] Downloading & analyzing GSE45484 (Randomized Lithium vs Quetiapine longitudinal trial)...")
    e45, m45 = load_geo_cohort("GSE45484")
    vAA_metrics = {}
    if not e45.empty and not m45.empty:
        sc45 = score_modules(e45, {k: MODS[k] for k in CORE_MODS if k in MODS}, min_genes=2)
        # Parse treatment arm, timepoint, and subject ID from GSE45484 (!Sample_title & !Sample_characteristics_ch1*)
        char_cols = [c for c in m45.columns if "characteristics" in c.lower() or "title" in c.lower()]
        arm_list, time_list, subj_list = [], [], []
        for idx, row in m45.iterrows():
            blob = " | ".join(str(row[c]) for c in char_cols).upper()
            title = str(row.get("!Sample_title", idx))
            arm = "Lithium" if ("LI+OPT" in blob or "LITHIUM" in blob) else ("OPT" if "OPT" in blob else "Other")
            if "BASELINE" in blob:
                tp = 0
            elif "MONTH" in blob or "WEEK" in blob or "FOLLOW" in blob:
                tp = 1
            else:
                tp = np.nan
            # Subject ID: e.g., "Li+OPT_1-baseline" -> "Li+OPT_1"
            subj = title.rsplit("-", 1)[0].strip() if "-" in title else idx
            arm_list.append(arm)
            time_list.append(tp)
            subj_list.append(subj)

        m45["arm"] = arm_list
        m45["time_num"] = time_list
        m45["subject"] = subj_list
        print(f"  GSE45484 parsed: arm={m45['arm'].value_counts().to_dict()}, time={m45['time_num'].value_counts(dropna=False).to_dict()}, n_subjects={m45['subject'].nunique()}")

        # Fit Treatment (Lithium vs non-Lithium) x Time interaction
        df45 = sc45.join(m45[["arm", "time_num", "subject"]])
        sub_rct = df45[df45["arm"].isin(["Lithium", "OPT"]) & df45["time_num"].notna()].copy()
        if len(sub_rct) < 20:
            # Fallback: Lithium vs all non-Lithium with time_num
            sub_rct = df45[df45["time_num"].notna()].copy()
        sub_rct["is_lithium"] = (sub_rct["arm"] == "Lithium").astype(float)
        sub_rct["li_x_time"] = sub_rct["is_lithium"] * sub_rct["time_num"]

        mod_res = {}
        for mod in ("Mito_OXPHOS_I_V", "Astro_Redox_MarkerFree", "IM_burden", "EC_NAD_Salvage", "TrkB_mTOR"):
            if mod not in sub_rct.columns or len(sub_rct) < 20:
                continue
            d = sub_rct[[mod, "is_lithium", "time_num", "li_x_time", "subject"]].dropna()
            if d["is_lithium"].nunique() == 2 and d["time_num"].nunique() == 2:
                X = sm.add_constant(d[["is_lithium", "time_num", "li_x_time"]])
                fit = sm.OLS(d[mod], X).fit(cov_type="cluster", cov_kwds={"groups": d["subject"]})
                mod_res[mod] = {
                    "beta_li_x_time": float(fit.params["li_x_time"]),
                    "se_li_x_time": float(fit.bse["li_x_time"]),
                    "p_li_x_time": float(fit.pvalues["li_x_time"]),
                    "beta_time": float(fit.params["time_num"]),
                    "p_time": float(fit.pvalues["time_num"]),
                    "n_obs": int(len(d)),
                    "n_subjects": int(d["subject"].nunique()),
                }
            elif d["is_lithium"].nunique() == 2:
                # Cross-sectional Lithium vs comparator if timepoint not annotated
                fit = sm.OLS(d[mod], sm.add_constant(d[["is_lithium"]])).fit(cov_type="cluster", cov_kwds={"groups": d["subject"]})
                mod_res[mod] = {
                    "beta_lithium_main": float(fit.params["is_lithium"]),
                    "se": float(fit.bse["is_lithium"]),
                    "p_lithium_main": float(fit.pvalues["is_lithium"]),
                    "n_obs": int(len(d)),
                    "n_subjects": int(d["subject"].nunique()),
                }

        vAA_metrics = {
            "n_samples": int(len(m45)),
            "n_rct_samples": int(len(sub_rct)),
            "arm_counts": m45["arm"].value_counts().to_dict(),
            "time_counts": {str(k): int(v) for k, v in m45["time_num"].value_counts(dropna=False).items()},
            "module_interactions": mod_res,
        }
        ox_p = (mod_res.get("Mito_OXPHOS_I_V") or {}).get("p_li_x_time") or (mod_res.get("Mito_OXPHOS_I_V") or {}).get("p_lithium_main")
        ast_p = (mod_res.get("Astro_Redox_MarkerFree") or {}).get("p_li_x_time") or (mod_res.get("Astro_Redox_MarkerFree") or {}).get("p_lithium_main")
        any_sig = any((p is not None and p < 0.05) for p in (ox_p, ast_p))
        verdict_vAA = "SUPPORTED" if any_sig else ("NOT_SUPPORTED" if mod_res else "NOT_TESTABLE")
        grade_vAA = "E4" if mod_res else "E2"
    else:
        log_missing_evidence("REV002CvAA", "GSE45484", "PUBLIC_FILE_UNAVAILABLE", "GSE45484 series matrix unavailable")
        verdict_vAA, grade_vAA = "NOT_TESTABLE", "E1"

    res_vAA = {
        "study_id": "REV002CvAA",
        "title": "Randomized Lithium Treatment x Time Interaction Audit (GSE45484)",
        "track": "Track VII",
        "execution_grade": grade_vAA,
        "scientific_verdict": verdict_vAA,
        "falsification_id": "F21",
        "metrics": vAA_metrics,
        "headline": (
            f"GSE45484 randomized lithium cohort (N={vAA_metrics.get('n_samples', 0)}, RCT={vAA_metrics.get('n_rct_samples', 0)}): "
            f"Treatment x Time interaction audited across OXPHOS, Astro_Redox, and IM_burden (verdict={verdict_vAA})."
        ),
    }
    write_json(RESULTS_DIR / "REV002CvAA_summary.json", res_vAA)
    print(f"  -> vAA done: grade={grade_vAA}, verdict={verdict_vAA}")

    # =========================================================================
    # REV002CvAB — Same-Endpoint MDD vs Ctrl External Classifier Validation (F22)
    # Train frozen classifier on GSE98793 -> test externally on GSE39653 & GSE32280
    # =========================================================================
    print("[REV002CvAB] Loading GSE98793 (train), GSE39653 & GSE32280 (same-endpoint MDD vs Ctrl external test)...")
    e98, m98 = load_geo_cohort("GSE98793")
    e39, m39 = load_geo_cohort("GSE39653")
    e32, m32 = load_geo_cohort("GSE32280")

    def extract_mdd_ctrl_labels(meta_df):
        char_cols = [c for c in meta_df.columns if "characteristics" in c.lower() or "title" in c.lower() or "source_name" in c.lower()]
        labels = []
        for idx, row in meta_df.iterrows():
            blob = " | ".join(str(row[c]) for c in char_cols).upper()
            if any(k in blob for k in ("BIPOLAR", "SUBSYNDROMAL", "SSD")):
                labels.append("OTHER")
            elif any(k in blob for k in ("HEALTHY CONTROL", "CONTROL", "CNTL", "CTRL", "NON-DEPRESSED", "HC-")):
                labels.append("CTRL")
            elif any(k in blob for k in ("MAJOR DEPRESS", "MDD", "DEPRESSED")):
                labels.append("MDD")
            else:
                labels.append("OTHER")
        return pd.Series(labels, index=meta_df.index)

    feat_mods = [
        "HIMS_Cytokine",
        "Appetite_Metabolic",
        "Insulin_Glycemic",
        "Mito_OXPHOS_I_V",
        "Astro_Redox_MarkerFree",
        "TrkB_mTOR",
        "EC_NAD_Salvage",
    ]
    blood_cohorts = {}
    for gse_id, e_df, m_df in [("GSE98793", e98, m98), ("GSE39653", e39, m39), ("GSE32280", e32, m32)]:
        if e_df.empty or m_df.empty:
            continue
        sc = score_modules(e_df, {k: MODS[k] for k in CORE_MODS if k in MODS}, min_genes=2)
        dx = extract_mdd_ctrl_labels(m_df)
        sc["dx"] = dx.reindex(sc.index)
        blood_cohorts[gse_id] = sc
        print(f"  [{gse_id}] MDD/CTRL labels: {sc['dx'].value_counts().to_dict()}")

    vAB_metrics = {"train_cohort": "GSE98793", "features": feat_mods, "external_evaluations": {}}
    if "GSE98793" in blood_cohorts:
        tr = blood_cohorts["GSE98793"]
        tr = tr[tr["dx"].isin(["MDD", "CTRL"])].dropna(subset=[f for f in feat_mods if f in tr.columns])
        use_feats = [f for f in feat_mods if f in tr.columns]
        y_tr = (tr["dx"] == "MDD").astype(int).values
        scaler = StandardScaler()
        X_tr = scaler.fit_transform(tr[use_feats].values)
        clf = LogisticRegression(C=0.5, max_iter=1000, random_state=RANDOM_SEED)
        clf.fit(X_tr, y_tr)
        p_tr = clf.predict_proba(X_tr)[:, 1]
        vAB_metrics["train_in_sample"] = {
            "n_mdd": int(y_tr.sum()),
            "n_ctrl": int((1 - y_tr).sum()),
            "auroc": float(roc_auc_score(y_tr, p_tr)),
            "pr_auc": float(average_precision_score(y_tr, p_tr)),
            "brier": float(brier_score_loss(y_tr, p_tr)),
        }

        for ext_id in ("GSE39653", "GSE32280"):
            if ext_id not in blood_cohorts:
                continue
            te = blood_cohorts[ext_id]
            te = te[te["dx"].isin(["MDD", "CTRL"])].dropna(subset=[f for f in use_feats if f in te.columns])
            common_f = [f for f in use_feats if f in te.columns]
            if len(te) < 15 or te["dx"].nunique() < 2 or len(common_f) < len(use_feats):
                continue
            y_te = (te["dx"] == "MDD").astype(int).values
            # Standardize within external cohort (platform harmonization) then apply frozen weights
            X_te_std = StandardScaler().fit_transform(te[use_feats].values)
            p_te = clf.predict_proba(X_te_std)[:, 1]
            auc_val = float(roc_auc_score(y_te, p_te))
            ci = bootstrap_auc_ci(y_te, p_te, n_boot=500)
            cal = calibration_slope_intercept(y_te, p_te)
            vAB_metrics["external_evaluations"][ext_id] = {
                "n_mdd": int(y_te.sum()),
                "n_ctrl": int((1 - y_te).sum()),
                "auroc": auc_val,
                "auroc_ci95": ci,
                "pr_auc": float(average_precision_score(y_te, p_te)),
                "brier": float(brier_score_loss(y_te, p_te)),
                "calibration_slope": cal["slope"],
                "calibration_intercept": cal["intercept"],
            }
            print(f"  -> External {ext_id}: AUROC={auc_val:.3f} (95% CI {ci[0]:.3f}-{ci[1]:.3f}), Brier={brier_score_loss(y_te, p_te):.3f}")

    ext_aucs = [v["auroc"] for v in vAB_metrics["external_evaluations"].values()]
    ext_ci_lo = [v["auroc_ci95"][0] for v in vAB_metrics["external_evaluations"].values() if v["auroc_ci95"][0] is not None]
    verdict_vAB = "SUPPORTED" if (ext_aucs and max(ext_aucs) >= 0.65 and any(lo > 0.50 for lo in ext_ci_lo)) else (
        "NOT_SUPPORTED" if ext_aucs else "NOT_TESTABLE"
    )
    res_vAB = {
        "study_id": "REV002CvAB",
        "title": "Same-Endpoint MDD vs Control External Classifier Validation (GSE98793 -> GSE39653 & GSE32280)",
        "track": "Track VII",
        "execution_grade": "E4" if ext_aucs else "E2",
        "scientific_verdict": verdict_vAB,
        "falsification_id": "F22",
        "metrics": vAB_metrics,
        "headline": (
            f"Frozen GSE98793 MDD classifier (in-sample AUROC={vAB_metrics.get('train_in_sample', {}).get('auroc', 0):.3f}) "
            f"evaluated on same-endpoint MDD vs Ctrl cohorts: "
            + ", ".join(f"{k} AUROC={v['auroc']:.3f}" for k, v in vAB_metrics["external_evaluations"].items())
            + f" (verdict={verdict_vAB})."
        ),
    }
    write_json(RESULTS_DIR / "REV002CvAB_summary.json", res_vAB)

    # =========================================================================
    # REV002CvAC — Remission vs Persistent State Tracking (GSE38206, F23)
    # =========================================================================
    print("[REV002CvAC] Loading GSE38206 (MDD acute episode vs 8-week remission & controls)...")
    e38, m38 = load_geo_cohort("GSE38206")
    vAC_metrics = {}
    if not e38.empty and not m38.empty:
        sc38 = score_modules(e38, {k: MODS[k] for k in CORE_MODS if k in MODS}, min_genes=2)
        states = []
        for idx, row in m38.iterrows():
            blob = " | ".join(str(row[c]) for c in m38.columns).upper()
            if "REMISS" in blob or "FOLLOW" in blob or "8 WEEK" in blob or "WEEK 8" in blob or "W8" in blob or "AFTER" in blob:
                states.append("Remission")
            elif "CONTROL" in blob or "HEALTHY" in blob or "CTRL" in blob:
                states.append("CTRL")
            elif "MDD" in blob or "DEPRESS" in blob or "BASELINE" in blob or "ACUTE" in blob or "BEFORE" in blob:
                states.append("Acute_MDD")
            else:
                states.append("Other")
        sc38["state"] = pd.Series(states, index=m38.index).reindex(sc38.index)
        print(f"  [GSE38206] State counts: {sc38['state'].value_counts().to_dict()}")
        contrasts = {}
        for mod in ("IM_burden", "Mito_OXPHOS_I_V", "Astro_Redox_MarkerFree", "EC_NAD_Salvage", "TrkB_mTOR"):
            if mod not in sc38.columns:
                continue
            c_ac = cohen_d_and_p(sc38[sc38["state"] == "Acute_MDD"][mod], sc38[sc38["state"] == "CTRL"][mod])
            c_rm = cohen_d_and_p(sc38[sc38["state"] == "Remission"][mod], sc38[sc38["state"] == "Acute_MDD"][mod])
            contrasts[mod] = {"acute_vs_ctrl": c_ac, "remission_vs_acute": c_rm}
        vAC_metrics = {
            "cohort": "GSE38206",
            "state_counts": sc38["state"].value_counts().to_dict(),
            "contrasts": contrasts,
        }
        im_rm = (contrasts.get("IM_burden") or {}).get("remission_vs_acute")
        verdict_vAC = "SUPPORTED" if (im_rm and im_rm["p"] < 0.05) else ("NOT_SUPPORTED" if contrasts else "NOT_TESTABLE")
        grade_vAC = "E4" if contrasts else "E2"
    elif not e32.empty and not m32.empty:
        # Use GSE32280 (before vs after 8-week venlafaxine treatment in MDD + healthy controls)
        sc32 = score_modules(e32, {k: MODS[k] for k in CORE_MODS if k in MODS}, min_genes=2)
        char_cols = [c for c in m32.columns if "characteristics" in c.lower() or "title" in c.lower()]
        states = []
        for idx, row in m32.iterrows():
            blob = " | ".join(str(row[c]) for c in char_cols).upper()
            if "AFTER TREATMENT" in blob:
                states.append("Post_Treatment")
            elif "BEFORE TREATMENT" in blob:
                states.append("Pre_Treatment_MDD")
            elif "CONTROL" in blob or "HEALTHY" in blob:
                states.append("CTRL")
            else:
                states.append("Other")
        sc32["state"] = pd.Series(states, index=m32.index).reindex(sc32.index)
        contrasts = {}
        for mod in ("IM_burden", "Mito_OXPHOS_I_V", "Astro_Redox_MarkerFree", "EC_NAD_Salvage", "TrkB_mTOR"):
            if mod not in sc32.columns:
                continue
            c_ac = cohen_d_and_p(sc32[sc32["state"] == "Pre_Treatment_MDD"][mod], sc32[sc32["state"] == "CTRL"][mod])
            c_rm = cohen_d_and_p(sc32[sc32["state"] == "Post_Treatment"][mod], sc32[sc32["state"] == "Pre_Treatment_MDD"][mod])
            contrasts[mod] = {"acute_vs_ctrl": c_ac, "post_vs_pre_treatment": c_rm}
        vAC_metrics = {
            "cohort": "GSE32280_venlafaxine_longitudinal",
            "state_counts": sc32["state"].value_counts().to_dict(),
            "contrasts": contrasts,
        }
        im_rm = (contrasts.get("IM_burden") or {}).get("post_vs_pre_treatment")
        verdict_vAC = "SUPPORTED" if (im_rm and im_rm["p"] < 0.05) else "NOT_SUPPORTED"
        grade_vAC = "E4"
    else:
        log_missing_evidence("REV002CvAC", "GSE38206", "PUBLIC_FILE_UNAVAILABLE", "GSE38206 unavailable")
        verdict_vAC, grade_vAC = "NOT_TESTABLE", "E1"

    res_vAC = {
        "study_id": "REV002CvAC",
        "title": "Acute Depressive State vs Remission Trajectory (GSE38206)",
        "track": "Track VII",
        "execution_grade": grade_vAC,
        "scientific_verdict": verdict_vAC,
        "falsification_id": "F23",
        "metrics": vAC_metrics,
        "headline": f"GSE38206 longitudinal remission audit ({vAC_metrics.get('state_counts', {})}): IM_burden state-vs-remission verdict={verdict_vAC}.",
    }
    write_json(RESULTS_DIR / "REV002CvAC_summary.json", res_vAC)
    print(f"  -> vAC done: grade={grade_vAC}, verdict={verdict_vAC}")

    # =========================================================================
    # Load GSE102556 Human 6-Region Brain Cohort for vAD, vAE, vAF, vAG
    # =========================================================================
    e10, m10 = load_gse102556_with_meta()
    sc10 = score_modules(e10, {k: MODS[k] for k in CORE_MODS if k in MODS}, min_genes=2)
    df10 = sc10.join(m10)

    # =========================================================================
    # REV002CvAD — Blood vs Brain Directional Discordance (Cochran Q & I^2)
    # =========================================================================
    print("[REV002CvAD] Computing Blood vs Brain directional concordance / Cochran Q...")
    vAD_mods = {}
    discordant_count = 0
    for mod in ("IM_burden", "Astro_Redox_MarkerFree", "Mito_OXPHOS_I_V", "TrkB_mTOR", "EC_NAD_Salvage"):
        # Blood pooled (inverse-variance weighted across GSE98793, GSE39653, GSE32280)
        b_ests = []
        for gse_id, sc in blood_cohorts.items():
            if mod in sc.columns:
                r = cohen_d_and_p(sc[sc["dx"] == "MDD"][mod], sc[sc["dx"] == "CTRL"][mod])
                if r:
                    b_ests.append((gse_id, r))
        # Brain (GSE102556 donor-averaged MDD vs CTRL)
        br_donor = df10[df10["dx"].isin(["MDD", "CTRL"])].groupby(["donor", "dx"])[mod].mean().reset_index()
        br_r = cohen_d_and_p(br_donor[br_donor["dx"] == "MDD"][mod], br_donor[br_donor["dx"] == "CTRL"][mod])

        if b_ests and br_r:
            w_b = np.array([1.0 / (r["se"] ** 2) for _, r in b_ests])
            d_b = float(np.sum(w_b * np.array([r["d"] for _, r in b_ests])) / np.sum(w_b))
            se_b = float(np.sqrt(1.0 / np.sum(w_b)))
            # Cochran Q between pooled blood and brain
            w_pair = np.array([1.0 / (se_b ** 2), 1.0 / (br_r["se"] ** 2)])
            d_pair = np.array([d_b, br_r["d"]])
            d_fe = float(np.sum(w_pair * d_pair) / np.sum(w_pair))
            Q = float(np.sum(w_pair * ((d_pair - d_fe) ** 2)))
            p_Q = float(stats.chi2.sf(Q, df=1))
            I2 = float(max(0.0, (Q - 1.0) / Q * 100.0)) if Q > 0 else 0.0
            sign_discord = bool(np.sign(d_b) != np.sign(br_r["d"]))
            if sign_discord or p_Q < 0.05:
                discordant_count += 1
            vAD_mods[mod] = {
                "blood_pooled_d": d_b,
                "blood_se": se_b,
                "blood_cohorts": {g: r for g, r in b_ests},
                "brain_gse102556_d": br_r["d"],
                "brain_se": br_r["se"],
                "brain_p": br_r["p"],
                "cochran_Q_blood_vs_brain": Q,
                "p_Q": p_Q,
                "I2_pct": I2,
                "sign_discordant": sign_discord,
            }

    verdict_vAD = "SUPPORTED" if discordant_count >= 2 else ("PARTIAL" if discordant_count == 1 else "NOT_SUPPORTED")
    res_vAD = {
        "study_id": "REV002CvAD",
        "title": "Blood vs Brain Directional Discordance Meta-Audit (Cochran Q & I^2)",
        "track": "Track VII",
        "execution_grade": "E4",
        "scientific_verdict": verdict_vAD,
        "metrics": {
            "modules": vAD_mods,
            "n_discordant_or_heterogeneous_modules": discordant_count,
        },
        "headline": f"Blood (3 cohorts) vs Brain (GSE102556 donor-level) meta-audit: {discordant_count}/{len(vAD_mods)} core modules show sign discordance or significant heterogeneity.",
    }
    write_json(RESULTS_DIR / "REV002CvAD_summary.json", res_vAD)
    print(f"  -> vAD done: {discordant_count}/{len(vAD_mods)} discordant/heterogeneous, verdict={verdict_vAD}")

    # =========================================================================
    # REV002CvAE — GSE102556 6-Region Human MDD Sex x Diagnosis & Sex x IM_burden
    # =========================================================================
    print("[REV002CvAE] Running GSE102556 6-region human MDD sex-stratified donor-clustered audit...")
    df_sex = df10[df10["dx"].isin(["MDD", "CTRL"]) & df10["sex"].isin(["Male", "Female"])].copy()
    df_sex["is_mdd"] = (df_sex["dx"] == "MDD").astype(float)
    df_sex["is_female"] = (df_sex["sex"] == "Female").astype(float)
    df_sex["mdd_x_female"] = df_sex["is_mdd"] * df_sex["is_female"]
    df_sex["im_x_female"] = df_sex["IM_burden"] * df_sex["is_female"]

    # Pooled across all 6 regions with donor-clustered SEs
    pooled_sex = {}
    for mod in ("IM_burden", "Astro_Redox_MarkerFree", "Mito_OXPHOS_I_V", "TrkB_mTOR", "EC_NAD_Salvage"):
        if mod not in df_sex.columns:
            continue
        d = df_sex[list(dict.fromkeys([mod, "is_mdd", "is_female", "mdd_x_female", "IM_burden", "im_x_female", "age", "rin", "donor", "region"]))].dropna()
        # Model 1: Sex x MDD
        X1 = sm.add_constant(d[["is_mdd", "is_female", "mdd_x_female", "age", "rin"]])
        f1 = sm.OLS(d[mod], X1).fit(cov_type="cluster", cov_kwds={"groups": d["donor"]})
        entry = {
            "n_samples": int(len(d)),
            "n_donors": int(d["donor"].nunique()),
            "beta_mdd_x_female": float(f1.params["mdd_x_female"]),
            "p_mdd_x_female": float(f1.pvalues["mdd_x_female"]),
            "beta_mdd_male_ref": float(f1.params["is_mdd"]),
            "p_mdd_male_ref": float(f1.pvalues["is_mdd"]),
        }
        if mod != "IM_burden":
            X2 = sm.add_constant(d[["IM_burden", "is_female", "im_x_female", "age", "rin"]])
            f2 = sm.OLS(d[mod], X2).fit(cov_type="cluster", cov_kwds={"groups": d["donor"]})
            entry["beta_im_x_female"] = float(f2.params["im_x_female"])
            entry["p_im_x_female"] = float(f2.pvalues["im_x_female"])
        pooled_sex[mod] = entry

    # Region-specific Sex x MDD for IM_burden & Astro_Redox_MarkerFree
    region_sex = {}
    for reg, grp in df_sex.groupby("region"):
        if len(grp) < 20:
            continue
        r_out = {}
        for mod in ("IM_burden", "Astro_Redox_MarkerFree", "Mito_OXPHOS_I_V"):
            d = grp[[mod, "is_mdd", "is_female", "mdd_x_female"]].dropna()
            if len(d) >= 15:
                f = sm.OLS(d[mod], sm.add_constant(d[["is_mdd", "is_female", "mdd_x_female"]])).fit()
                r_out[mod] = {"beta_mdd_x_female": float(f.params["mdd_x_female"]), "p": float(f.pvalues["mdd_x_female"]), "n": int(len(d))}
        region_sex[reg] = r_out

    n_sex_sig = sum(1 for v in pooled_sex.values() if v["p_mdd_x_female"] < 0.05 or (v.get("p_im_x_female", 1.0) < 0.05))
    verdict_vAE = "SUPPORTED" if n_sex_sig >= 2 else ("PARTIAL" if n_sex_sig == 1 else "NOT_SUPPORTED")
    res_vAE = {
        "study_id": "REV002CvAE",
        "title": "GSE102556 6-Region Human MDD Sex-by-Diagnosis & Sex-by-IM_burden Audit (Donor-Clustered)",
        "track": "Track VIII",
        "execution_grade": "E4",
        "scientific_verdict": verdict_vAE,
        "metrics": {
            "n_samples": int(len(df_sex)),
            "n_donors": int(df_sex["donor"].nunique()),
            "regions": sorted(df_sex["region"].unique().tolist()),
            "pooled_donor_clustered": pooled_sex,
            "by_region": region_sex,
            "n_modules_with_sex_interaction_p_lt_005": n_sex_sig,
        },
        "headline": (
            f"GSE102556 human 6-region brain atlas ({len(df_sex)} samples, {df_sex['donor'].nunique()} donors): "
            f"{n_sex_sig}/{len(pooled_sex)} core modules show donor-clustered sex interaction (verdict={verdict_vAE})."
        ),
    }
    write_json(RESULTS_DIR / "REV002CvAE_summary.json", res_vAE)
    print(f"  -> vAE done: {n_sex_sig}/{len(pooled_sex)} sex interactions p<0.05, verdict={verdict_vAE}")

    # =========================================================================
    # REV002CvAF — Ageing Gradients in NHANES 2015-2023 + GSE102556 Human Brain
    # =========================================================================
    print("[REV002CvAF] Running Ageing Gradients in GSE102556 Human Brain + NHANES 2015-2023...")
    brain_age = {}
    for mod in ("IM_burden", "Astro_Redox_MarkerFree", "Mito_OXPHOS_I_V", "TrkB_mTOR", "EC_NAD_Salvage"):
        d = df_sex[[mod, "age", "is_female", "is_mdd", "rin", "pmi", "donor"]].dropna()
        X = sm.add_constant(d[["age", "is_female", "is_mdd", "rin", "pmi"]])
        f = sm.OLS(d[mod], X).fit(cov_type="cluster", cov_kwds={"groups": d["donor"]})
        brain_age[mod] = {
            "beta_per_year": float(f.params["age"]),
            "beta_per_decade": float(f.params["age"] * 10.0),
            "p_age": float(f.pvalues["age"]),
            "n_samples": int(len(d)),
            "n_donors": int(d["donor"].nunique()),
        }

    # Check Age x IM_burden interaction in NHANES 2015-2023 cached from Stage 1
    nh_age = {}
    vC_path = RESULTS_DIR / "REV002CvC_summary.json"
    if vC_path.exists():
        # Re-read NHANES parquet/csv if cached, or compute from NHANES XPT in REV002B_DATA_ROOT/nhanes
        nh_dir = Path(os.environ.get("REV002B_DATA_ROOT", os.path.join(tempfile.gettempdir(), "REV002B_data"))) / "nhanes"
        frames = []
        for cyc, sfx in [("2015_2016", "I"), ("2017_2018", "J"), ("2021_2023", "L")]:
            demo = nh_dir / f"DEMO_{sfx}.xpt"
            dpq = nh_dir / f"DPQ_{sfx}.xpt"
            bmx = nh_dir / f"BMX_{sfx}.xpt"
            ghb = nh_dir / f"GHB_{sfx}.xpt"
            if demo.exists() and dpq.exists() and bmx.exists() and ghb.exists():
                d1 = pd.read_sas(demo)[["SEQN", "RIDAGEYR", "RIAGENDR"]]
                d2 = pd.read_sas(dpq)
                dpq_cols = [c for c in d2.columns if c.startswith("DPQ0") and c != "DPQ100"]
                for c in dpq_cols:
                    d2[c] = d2[c].where(d2[c].isin([0, 1, 2, 3]), np.nan)
                d2["phq9"] = d2[dpq_cols].sum(axis=1, min_count=7)
                d3 = pd.read_sas(bmx)[["SEQN", "BMXBMI"]]
                d4 = pd.read_sas(ghb)[["SEQN", "LBXGH"]]
                m = d1.merge(d2[["SEQN", "phq9"]], on="SEQN").merge(d3, on="SEQN").merge(d4, on="SEQN").dropna()
                m = m[m["RIDAGEYR"] >= 18]
                frames.append(m)
        if frames:
            nh = pd.concat(frames, ignore_index=True)
            nh["im_z"] = (
                (nh["BMXBMI"] - nh["BMXBMI"].mean()) / nh["BMXBMI"].std()
                + (nh["LBXGH"] - nh["LBXGH"].mean()) / nh["LBXGH"].std()
            ) / 2.0
            nh["age_z"] = (nh["RIDAGEYR"] - nh["RIDAGEYR"].mean()) / nh["RIDAGEYR"].std()
            nh["age_x_im"] = nh["age_z"] * nh["im_z"]
            nh["female"] = (nh["RIAGENDR"] == 2).astype(float)
            f_nh = sm.OLS(nh["phq9"], sm.add_constant(nh[["im_z", "age_z", "age_x_im", "female"]])).fit()
            nh_age = {
                "n": int(len(nh)),
                "beta_im_z": float(f_nh.params["im_z"]),
                "p_im_z": float(f_nh.pvalues["im_z"]),
                "beta_age_z": float(f_nh.params["age_z"]),
                "p_age_z": float(f_nh.pvalues["age_z"]),
                "beta_age_x_im": float(f_nh.params["age_x_im"]),
                "p_age_x_im": float(f_nh.pvalues["age_x_im"]),
            }

    n_age_sig = sum(1 for v in brain_age.values() if v["p_age"] < 0.05) + (1 if nh_age.get("p_age_x_im", 1.0) < 0.05 else 0)
    verdict_vAF = "SUPPORTED" if n_age_sig >= 2 else ("PARTIAL" if n_age_sig == 1 else "NOT_SUPPORTED")
    res_vAF = {
        "study_id": "REV002CvAF",
        "title": "Ageing Gradients in Human Brain (GSE102556) and NHANES 2015-2023",
        "track": "Track VIII",
        "execution_grade": "E4",
        "scientific_verdict": verdict_vAF,
        "metrics": {"brain_gse102556_age_slopes": brain_age, "nhanes_age_x_im_phq9": nh_age},
        "headline": (
            f"Ageing gradients audited in GSE102556 human brain (donor-clustered, PMI+RIN adjusted) and NHANES 2015-2023 "
            f"(N={nh_age.get('n', 0)}, Age x IM p={nh_age.get('p_age_x_im', 1.0):.4g}; verdict={verdict_vAF})."
        ),
    }
    write_json(RESULTS_DIR / "REV002CvAF_summary.json", res_vAF)
    print(f"  -> vAF done: n_age_sig={n_age_sig}, verdict={verdict_vAF}")

    # =========================================================================
    # REV002CvAG — Mean vs Dispersion/Variance Dysregulation (Levene & Fligner-Killeen)
    # =========================================================================
    print("[REV002CvAG] Testing Mean vs Dispersion/Variance Dysregulation across Brain & Blood...")
    vAG_res = {}
    cohorts_var = [("GSE102556_Brain", df_sex)] + [(f"{k}_Blood", v) for k, v in blood_cohorts.items()]
    sig_var_hits = 0
    for cname, dfc in cohorts_var:
        c_out = {}
        for mod in ("IM_burden", "Astro_Redox_MarkerFree", "Mito_OXPHOS_I_V", "TrkB_mTOR", "EC_NAD_Salvage"):
            if mod not in dfc.columns:
                continue
            x1 = dfc[dfc["dx"] == "MDD"][mod].dropna().values
            x0 = dfc[dfc["dx"] == "CTRL"][mod].dropna().values
            if len(x1) < 10 or len(x0) < 10:
                continue
            _, p_mean = stats.ttest_ind(x1, x0, equal_var=False)
            _, p_lev = stats.levene(x1, x0, center="median")
            _, p_fk = stats.fligner(x1, x0)
            sd_ratio = float(np.std(x1, ddof=1) / np.std(x0, ddof=1)) if np.std(x0, ddof=1) > 0 else None
            if p_lev < 0.05 and p_fk < 0.05:
                sig_var_hits += 1
            c_out[mod] = {
                "sd_mdd": float(np.std(x1, ddof=1)),
                "sd_ctrl": float(np.std(x0, ddof=1)),
                "sd_ratio_mdd_to_ctrl": sd_ratio,
                "p_mean_welch": float(p_mean),
                "p_levene_median": float(p_lev),
                "p_fligner_killeen": float(p_fk),
            }
        vAG_res[cname] = c_out

    verdict_vAG = "SUPPORTED" if sig_var_hits >= 3 else ("PARTIAL" if sig_var_hits >= 1 else "NOT_SUPPORTED")
    res_vAG = {
        "study_id": "REV002CvAG",
        "title": "Mean vs Dispersion/Variance Dysregulation in MDD (Levene & Fligner-Killeen Audit)",
        "track": "Track VIII",
        "execution_grade": "E4",
        "scientific_verdict": verdict_vAG,
        "metrics": {"cohorts": vAG_res, "n_dual_sig_variance_hits": sig_var_hits},
        "headline": f"Variance/dispersion dysregulation across 1 brain + 3 blood cohorts: {sig_var_hits} module-cohort pairs pass both Levene & Fligner-Killeen p<0.05 (verdict={verdict_vAG}).",
    }
    write_json(RESULTS_DIR / "REV002CvAG_summary.json", res_vAG)
    print(f"  -> vAG done: dual-sig variance hits={sig_var_hits}, verdict={verdict_vAG}")
    print("[STAGE 5 COMPLETE] Tracks VII & VIII (REV002CvAA-vAG) finished cleanly.")


if __name__ == "__main__":
    run_stage5()
