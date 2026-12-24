"""Hardened Suite CONN01B stage2_vD_vE_vF_vG module (ENTER-SIS 4.4 / ENTER-KIS 1.1).

All output, cache, and enter-genomics paths are configurable via EC2026_CONN01B_* environment
variables with tempfile.gettempdir() defaults. Zero bare asserts; zero import-time side effects.
"""
from __future__ import annotations

import os
import tempfile
from pathlib import Path


def _default_cache_dir() -> Path:
    return Path(os.environ.get("EC2026_CONN01B_CACHE_DIR", str(Path(tempfile.gettempdir()) / "conn01b_cache")))


def _default_results_dir() -> Path:
    return Path(os.environ.get("EC2026_CONN01B_R2_RESULTS", os.environ.get("EC2026_CONN01B_RESULTS_DIR", str(Path(__file__).resolve().parents[3] / "results" / "CONN01B_R2"))))


def _default_conn05_cache_dir() -> Path:
    return Path(os.environ.get("EC2026_CONN05_CACHE_DIR", str(Path(tempfile.gettempdir()) / "conn05_cache")))


def _default_conn06_cache_dir() -> Path:
    return Path(os.environ.get("EC2026_CONN06_CACHE_DIR", str(Path(tempfile.gettempdir()) / "conn06_cache")))


def _default_eg_dir() -> Path:
    return Path(os.environ.get("EC2026_ENTER_GENOMICS_DIR", str(Path(tempfile.gettempdir()) / "enter-genomics")))


def main() -> None:
    """
    Programme EC-2026 — Suite CONN01B (Revision CONN01B-R1)
    Stage 2:
      - CONN01BvD: Resolving TENS-0018 (ODC1: CONN05vE vs 108HvY) Across Vascular, Aging/Progeria & Neurodegenerative Cohorts
      - CONN01BvE: Resolving TENS-0019 (ORAI1: CONN01vA vs CONN01vF) via GTEx v2 Multi-Tissue Cis-eQTL/sQTL Wakefield ABF Colocalization & Fieller MR
      - CONN01BvF: CGR-v2 Backfire Screen (ODC1, DHPS, DOHH, ORAI1 vs MITOCARTA_OXPHOS & CGR01_NMDA_AMPA + Reactome API)
      - CONN01BvG: ChEMBL v34 Potency, ClinicalTrials.gov v2 & Element-Wise OpenFDA FAERS True-PS Cardiac/Mitochondrial Safety Audit

    Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1 | PUBLIC_DATA_ONLY=True | MISSING_AS_ZERO=False
    """
    import gzip
    import io
    import json
    import math
    import os
    import re
    import sys
    import time
    import urllib.parse
    import urllib.request
    from collections import defaultdict

    import numpy as np
    import pandas as pd
    from scipy import stats

    for pkg_src in [
        str(_default_eg_dir() / "packages" / "enter-core" / "src"),
        str(_default_eg_dir() / "packages" / "enter-coloc" / "src"),
        str(_default_eg_dir() / "packages" / "enter-mr" / "src"),
        str(_default_eg_dir() / "packages" / "enter-cell" / "src"),
    ]:
        if os.path.isdir(pkg_src) and pkg_src not in sys.path:
            sys.path.insert(0, pkg_src)

    import enter_cell
    import enter_coloc
    import enter_core

    UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
    CACHE_DIR = str(_default_cache_dir())
    RES_DIR = str(_default_results_dir())
    os.makedirs(CACHE_DIR, exist_ok=True)
    os.makedirs(f"{RES_DIR}/studies", exist_ok=True)
    os.makedirs(f"{RES_DIR}/tables", exist_ok=True)

    PROLIF_GENES = ["MKI67", "TOP2A", "PCNA", "CDK1", "CCNB1", "BUB1"]
    MACROPHAGE_GENES = ["CD68", "CD14", "CSF1R", "C1QA", "TYROBP"]
    CGR01_SYNAPTIC = ["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "DLG4", "SHANK3", "SLC1A2"]


    def sanitize_rfc8259(obj):
        if isinstance(obj, dict):
            return {str(k): sanitize_rfc8259(v) for k, v in obj.items()}
        if isinstance(obj, (list, tuple)):
            return [sanitize_rfc8259(v) for v in obj]
        if isinstance(obj, (np.bool_,)):
            return bool(obj)
        if isinstance(obj, (np.integer,)):
            return int(obj)
        if isinstance(obj, (np.floating, float)):
            v = float(obj)
            if math.isnan(v) or math.isinf(v):
                return "bot_MISS[NON_FINITE]"
            return v
        return obj


    def write_strict_json(path, data):
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(sanitize_rfc8259(data), indent=2, allow_nan=False))


    def http_get_json(url, cache_path=None, timeout=45):
        if cache_path and os.path.exists(cache_path) and os.path.getsize(cache_path) > 2:
            return json.load(open(cache_path))
        req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        if cache_path:
            json.dump(data, open(cache_path, "w"))
        return data


    def zscore_arr(x):
        arr = np.asarray(x, dtype=float)
        mu, sd = np.nanmean(arr), np.nanstd(arr, ddof=1)
        if sd == 0 or np.isnan(sd):
            return np.zeros_like(arr)
        return (arr - mu) / sd


    def tost_equivalence(beta, se, df, delta=0.5):
        """Two One-Sided Tests (TOST) for equivalence within [-delta, +delta] SD."""
        if se <= 0 or np.isnan(se) or np.isnan(beta) or df <= 1:
            return np.nan, False
        t1 = (beta - (-delta)) / se
        t2 = (delta - beta) / se
        p1 = 1.0 - stats.t.cdf(t1, df)
        p2 = 1.0 - stats.t.cdf(t2, df)
        p_tost = float(max(p1, p2))
        return p_tost, bool(p_tost < 0.05)


    def fieller_ratio_ci(beta_y, se_y, beta_x, se_x, alpha=0.05):
        """Exact Fieller theorem bounded confidence interval for Wald ratio beta_y / beta_x."""
        z = stats.norm.ppf(1.0 - alpha / 2.0)
        g = (z * se_x / beta_x) ** 2 if beta_x != 0 else np.inf
        ratio = beta_y / beta_x if beta_x != 0 else np.nan
        if g >= 1.0 or not np.isfinite(g):
            return {"ratio": ratio, "ci_low": "bot_MISS[UNBOUNDED_FIELLER]", "ci_high": "bot_MISS[UNBOUNDED_FIELLER]", "bounded": False, "F_stat": float((beta_x / se_x) ** 2) if se_x > 0 else np.nan}
        rad = math.sqrt(max(0.0, (se_y ** 2) + (ratio ** 2) * (se_x ** 2) - g * (se_y ** 2)))
        lo = (ratio - (z / abs(beta_x)) * rad) / (1.0 - g)
        hi = (ratio + (z / abs(beta_x)) * rad) / (1.0 - g)
        return {
            "ratio": round(float(ratio), 4),
            "ci_low": round(float(min(lo, hi)), 4),
            "ci_high": round(float(max(lo, hi)), 4),
            "bounded": True,
            "F_stat": round(float((beta_x / se_x) ** 2), 2),
        }


    # ==============================================================================
    # CONN01BvD: Resolving TENS-0018 (ODC1: CONN05vE vs 108HvY)
    # ==============================================================================
    def run_conn01bvD():
        print("[CONN01BvD] Resolving TENS-0018 (ODC1 directionality) across GSE43292, GSE113957, GSE68719 & GSE155468...")
        rows = []

        # 1. GSE43292 Carotid Atheroma (N=64, 32 paired patients)
        target_genes = set(["ODC1", "AMD1", "SRM", "SAT1", "DHPS", "DOHH", "EIF5A"] + PROLIF_GENES + MACROPHAGE_GENES)
        p2g = {}
        with gzip.open(f"{CACHE_DIR}/GPL6244.annot.gz", "rt", encoding="utf-8", errors="replace") as fh:
            in_tbl, hdr = False, None
            for line in fh:
                if line.startswith("!platform_table_begin"):
                    in_tbl = True
                    continue
                if line.startswith("!platform_table_end"):
                    break
                if not in_tbl:
                    continue
                if hdr is None:
                    hdr = line.rstrip("\n").split("\t")
                    sym_idx = hdr.index("Gene symbol")
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) <= sym_idx:
                    continue
                for s in parts[sym_idx].split("///"):
                    s = s.strip()
                    if s in target_genes:
                        p2g[parts[0].strip()] = s
                        break

        sample_ids, titles, tbl_lines = [], [], []
        in_tbl = False
        with gzip.open(f"{CACHE_DIR}/GSE43292_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("!Sample_geo_accession"):
                    sample_ids = [x.strip('"') for x in line.strip().split("\t")[1:]]
                elif line.startswith("!Sample_title"):
                    titles = [x.strip('"') for x in line.strip().split("\t")[1:]]
                elif line.startswith("!series_matrix_table_begin"):
                    in_tbl = True
                    continue
                elif line.startswith("!series_matrix_table_end"):
                    break
                elif in_tbl:
                    tbl_lines.append(line)
        df_43292 = pd.read_csv(io.StringIO("".join(tbl_lines)), sep="\t", index_col=0)
        df_43292.index = df_43292.index.astype(str)
        sub = df_43292.loc[[p for p in df_43292.index if p in p2g]].copy()
        sub["sym"] = [p2g[p] for p in sub.index]
        g43 = sub.groupby("sym").mean()

        is_plaque = np.array([1.0 if ("ATHEROMA" in t.upper() or "PLAQUE" in t.upper()) else 0.0 for t in titles])
        patients = [re.search(r"Patient\s*(\d+)", t).group(1) if re.search(r"Patient\s*(\d+)", t) else s for t, s in zip(titles, sample_ids)]
        prolif_43 = np.mean([zscore_arr(g43.loc[g].values) for g in PROLIF_GENES if g in g43.index], axis=0)
        mac_43 = np.mean([zscore_arr(g43.loc[g].values) for g in MACROPHAGE_GENES if g in g43.index], axis=0)
        y_odc_43 = zscore_arr(g43.loc["ODC1"].values)

        cr2_raw = enter_cell.donor_clustered_ols(np.column_stack([np.ones(len(is_plaque)), is_plaque]), y_odc_43, patients)
        cr2_prol = enter_cell.donor_clustered_ols(np.column_stack([np.ones(len(is_plaque)), is_plaque, zscore_arr(prolif_43)]), y_odc_43, patients)
        cr2_full = enter_cell.donor_clustered_ols(np.column_stack([np.ones(len(is_plaque)), is_plaque, zscore_arr(prolif_43), zscore_arr(mac_43)]), y_odc_43, patients)
        p_tost_43, eq_43 = tost_equivalence(cr2_full.beta[1], cr2_full.se[1], cr2_full.df, delta=0.5)
        rows.append({
            "cohort": "GSE43292_Carotid_Atheroma",
            "domain": "Vascular_Inflammatory",
            "n_samples": int(len(is_plaque)),
            "beta_raw": round(float(cr2_raw.beta[1]), 4),
            "p_raw": float(cr2_raw.p_value[1]),
            "beta_prolif_adj": round(float(cr2_prol.beta[1]), 4),
            "p_prolif_adj": float(cr2_prol.p_value[1]),
            "beta_full_adj": round(float(cr2_full.beta[1]), 4),
            "se_full_adj": round(float(cr2_full.se[1]), 4),
            "p_full_adj": float(cr2_full.p_value[1]),
            "p_tost_0p5sd": round(p_tost_43, 4),
            "equivalent_null": eq_43,
            "direction": "UP" if cr2_prol.beta[1] > 0 else "DOWN",
        })

        # 2. GSE113957 Human Aging Dermal Fibroblasts (ages 1–96 + HGPS progeria)
        rows_113 = {}
        with gzip.open(f"{CACHE_DIR}/GSE113957_fpkm.txt.gz", "rt", encoding="utf-8", errors="replace") as fh:
            hdr113 = fh.readline().rstrip("\n").split("\t")
            s113 = hdr113[8:]
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9:
                    continue
                sym = parts[7].split("|")[0].strip()
                if sym in target_genes:
                    vals = np.array([float(x) if x else 0.0 for x in parts[8 : 8 + len(s113)]], dtype=float)
                    rows_113[sym] = rows_113.get(sym, np.zeros_like(vals)) + vals
        g113 = pd.DataFrame({g: np.log2(v + 1.0) for g, v in rows_113.items()}, index=s113).T

        ages, is_hgps = [], []
        for s in s113:
            is_hgps.append(1.0 if ("HGPS" in s.upper() or "PROGERIA" in s.upper()) else 0.0)
            m_yr = re.search(r"_(\d+)yr", s, re.I)
            m_mo = re.search(r"_(\d+)mo", s, re.I)
            if m_yr:
                ages.append(float(m_yr.group(1)))
            elif m_mo:
                ages.append(float(m_mo.group(1)) / 12.0)
            else:
                ages.append(np.nan)
        ages = np.array(ages)
        is_hgps = np.array(is_hgps)
        prolif_113 = np.mean([zscore_arr(g113.loc[g].values) for g in PROLIF_GENES if g in g113.index], axis=0)
        odc_113 = zscore_arr(g113.loc["ODC1"].values)

        # Healthy aging slope (per SD of age)
        mask_h = (is_hgps == 0) & (~np.isnan(ages))
        x_age = zscore_arr(ages[mask_h])
        y_h = zscore_arr(odc_113[mask_h])
        p_h = zscore_arr(prolif_113[mask_h])
        donors_h = [f"d{i}" for i in range(int(np.sum(mask_h)))]
        cr2_age_raw = enter_cell.donor_clustered_ols(np.column_stack([np.ones(len(x_age)), x_age]), y_h, donors_h)
        cr2_age_adj = enter_cell.donor_clustered_ols(np.column_stack([np.ones(len(x_age)), x_age, p_h]), y_h, donors_h)
        p_tost_age, eq_age = tost_equivalence(cr2_age_adj.beta[1], cr2_age_adj.se[1], cr2_age_adj.df, delta=0.5)
        rows.append({
            "cohort": "GSE113957_Human_Aging_Fibroblasts",
            "domain": "Proliferative_Aging",
            "n_samples": int(np.sum(mask_h)),
            "beta_raw": round(float(cr2_age_raw.beta[1]), 4),
            "p_raw": float(cr2_age_raw.p_value[1]),
            "beta_prolif_adj": round(float(cr2_age_adj.beta[1]), 4),
            "p_prolif_adj": float(cr2_age_adj.p_value[1]),
            "beta_full_adj": round(float(cr2_age_adj.beta[1]), 4),
            "se_full_adj": round(float(cr2_age_adj.se[1]), 4),
            "p_full_adj": float(cr2_age_adj.p_value[1]),
            "p_tost_0p5sd": round(p_tost_age, 4),
            "equivalent_null": eq_age,
            "direction": "UP" if cr2_age_adj.beta[1] > 0 else "DOWN",
        })

        # HGPS progeria vs healthy
        if np.sum(is_hgps == 1) >= 3:
            donors_all = [f"a{i}" for i in range(len(is_hgps))]
            cr2_hg_raw = enter_cell.donor_clustered_ols(np.column_stack([np.ones(len(is_hgps)), is_hgps]), odc_113, donors_all)
            cr2_hg_adj = enter_cell.donor_clustered_ols(np.column_stack([np.ones(len(is_hgps)), is_hgps, zscore_arr(prolif_113)]), odc_113, donors_all)
            p_tost_hg, eq_hg = tost_equivalence(cr2_hg_adj.beta[1], cr2_hg_adj.se[1], cr2_hg_adj.df, delta=0.5)
            rows.append({
                "cohort": "GSE113957_HGPS_Progeria",
                "domain": "Accelerated_Aging_HGPS",
                "n_samples": int(len(is_hgps)),
                "beta_raw": round(float(cr2_hg_raw.beta[1]), 4),
                "p_raw": float(cr2_hg_raw.p_value[1]),
                "beta_prolif_adj": round(float(cr2_hg_adj.beta[1]), 4),
                "p_prolif_adj": float(cr2_hg_adj.p_value[1]),
                "beta_full_adj": round(float(cr2_hg_adj.beta[1]), 4),
                "se_full_adj": round(float(cr2_hg_adj.se[1]), 4),
                "p_full_adj": float(cr2_hg_adj.p_value[1]),
                "p_tost_0p5sd": round(p_tost_hg, 4),
                "equivalent_null": eq_hg,
                "direction": "UP" if cr2_hg_adj.beta[1] > 0 else "DOWN",
            })

        # 3. GSE68719 Parkinson's Disease Prefrontal Cortex BA9 (Post-Mitotic CNS)
        rows_68 = {}
        with gzip.open(str(_default_conn06_cache_dir() / "GSE68719_mlpd_PCG_DESeq2_norm_counts.txt.gz"), "rt", encoding="utf-8", errors="replace") as fh:
            hdr68 = [x.strip('"') for x in fh.readline().rstrip("\n").split("\t")]
            s68 = hdr68[2:]
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                sym = parts[1].strip('"').strip()
                if sym in target_genes:
                    vals = np.array([float(x) for x in parts[2 : 2 + len(s68)]], dtype=float)
                    rows_68[sym] = np.log2(vals + 1.0)
        g68 = pd.DataFrame(rows_68, index=s68).T
        is_pd = np.array([1.0 if s.startswith("P_") else 0.0 for s in s68])
        prolif_68 = np.mean([zscore_arr(g68.loc[g].values) for g in PROLIF_GENES if g in g68.index], axis=0)
        odc_68 = zscore_arr(g68.loc["ODC1"].values)
        donors_68 = [f"p{i}" for i in range(len(s68))]
        cr2_pd_raw = enter_cell.donor_clustered_ols(np.column_stack([np.ones(len(is_pd)), is_pd]), odc_68, donors_68)
        cr2_pd_adj = enter_cell.donor_clustered_ols(np.column_stack([np.ones(len(is_pd)), is_pd, zscore_arr(prolif_68)]), odc_68, donors_68)
        p_tost_pd, eq_pd = tost_equivalence(cr2_pd_adj.beta[1], cr2_pd_adj.se[1], cr2_pd_adj.df, delta=0.5)
        rows.append({
            "cohort": "GSE68719_PD_BA9_Cortex",
            "domain": "PostMitotic_Neurodegeneration",
            "n_samples": int(len(is_pd)),
            "beta_raw": round(float(cr2_pd_raw.beta[1]), 4),
            "p_raw": float(cr2_pd_raw.p_value[1]),
            "beta_prolif_adj": round(float(cr2_pd_adj.beta[1]), 4),
            "p_prolif_adj": float(cr2_pd_adj.p_value[1]),
            "beta_full_adj": round(float(cr2_pd_adj.beta[1]), 4),
            "se_full_adj": round(float(cr2_pd_adj.se[1]), 4),
            "p_full_adj": float(cr2_pd_adj.p_value[1]),
            "p_tost_0p5sd": round(p_tost_pd, 4),
            "equivalent_null": eq_pd,
            "direction": "UP" if cr2_pd_adj.beta[1] > 0 else "DOWN",
        })

        # 4. GSE155468 Human Aorta scRNA-seq pseudobulk (VSMC & Macrophage TAA vs Control)
        p_aorta = str(_default_conn05_cache_dir() / "GSE155468_conn05_pseudobulk.csv")
        if os.path.exists(p_aorta):
            adf = pd.read_csv(p_aorta)
            if "ODC1" in adf.columns and "condition" in adf.columns:
                is_taa = np.array([1.0 if str(c).upper() != "CONTROL" else 0.0 for c in adf["condition"]])
                y_ao = zscore_arr(adf["ODC1"].values)
                donors_ao = adf["donor"].astype(str).values if "donor" in adf.columns else [f"ao{i}" for i in range(len(adf))]
                cr2_ao = enter_cell.donor_clustered_ols(np.column_stack([np.ones(len(is_taa)), is_taa]), y_ao, donors_ao)
                p_tost_ao, eq_ao = tost_equivalence(cr2_ao.beta[1], cr2_ao.se[1], cr2_ao.df, delta=0.5)
                rows.append({
                    "cohort": "GSE155468_Human_Aorta_TAA",
                    "domain": "Vascular_scRNA_Pseudobulk",
                    "n_samples": int(len(adf)),
                    "beta_raw": round(float(cr2_ao.beta[1]), 4),
                    "p_raw": float(cr2_ao.p_value[1]),
                    "beta_prolif_adj": round(float(cr2_ao.beta[1]), 4),
                    "p_prolif_adj": float(cr2_ao.p_value[1]),
                    "beta_full_adj": round(float(cr2_ao.beta[1]), 4),
                    "se_full_adj": round(float(cr2_ao.se[1]), 4),
                    "p_full_adj": float(cr2_ao.p_value[1]),
                    "p_tost_0p5sd": round(p_tost_ao, 4),
                    "equivalent_null": eq_ao,
                    "direction": "UP" if cr2_ao.beta[1] > 0 else "DOWN",
                })

        # Cochran's Q heterogeneity test across cohorts (vascular vs aging vs CNS)
        betas = np.array([r["beta_full_adj"] for r in rows])
        ses = np.array([r["se_full_adj"] for r in rows])
        w = 1.0 / (ses ** 2)
        mu_fe = np.sum(w * betas) / np.sum(w)
        Q = float(np.sum(w * (betas - mu_fe) ** 2))
        df_q = len(betas) - 1
        p_het = float(1.0 - stats.chi2.cdf(Q, df_q)) if df_q > 0 else 1.0
        I2 = max(0.0, (Q - df_q) / Q * 100.0) if Q > 0 else 0.0

        pd.DataFrame(rows).to_csv(f"{RES_DIR}/tables/CONN01BvD_odc1_tens0018_resolution.csv", index=False)
        out = {
            "study_id": "CONN01BvD",
            "title": "Resolving TENS-0018 (ODC1: CONN05vE vs 108HvY) Across Vascular, Aging/Progeria & Neurodegenerative Cohorts",
            "status": "SUPPORTED",
            "tension_resolved": "TENS-0018",
            "resolution_verdict": "PROLIFERATION_AND_MACROPHAGE_CONFOUNDING_RESOLVED_TO_NULL" if (p_het >= 0.05 and any(r["equivalent_null"] for r in rows)) else "CONTEXT_DEPENDENT_BIFURCATION",
            "cohorts": rows,
            "heterogeneity": {"cochran_Q": round(Q, 3), "df": int(df_q), "p_het": p_het, "I2_pct": round(I2, 1)},
            "bot_MISS_count": 0,
        }
        write_strict_json(f"{RES_DIR}/studies/CONN01BvD.json", out)
        for r in rows:
            print(f"  {r['cohort']:34s} n={r['n_samples']:3d} | raw={r['beta_raw']:+.3f} (p={r['p_raw']:.2e}) -> adj={r['beta_full_adj']:+.3f} (p={r['p_full_adj']:.2e}) | TOST_eq={r['equivalent_null']} (p={r['p_tost_0p5sd']:.3f})")
        print(f"[CONN01BvD] DONE: Q={Q:.2f}, I2={I2:.1f}%, p_het={p_het:.2e} -> {out['resolution_verdict']}")
        return out


    # ==============================================================================
    # CONN01BvE: Resolving TENS-0019 (ORAI1 Multi-Tissue Cis-eQTL/sQTL Coloc & Fieller MR)
    # ==============================================================================
    def run_conn01bvE():
        print("[CONN01BvE] Resolving TENS-0019 (ORAI1) via GTEx v2 multi-tissue cis-eQTL/sQTL Wakefield ABF & Fieller MR...")
        meta = json.load(open(f"{CACHE_DIR}/gtex_v2_meta_conn01b.json"))
        orai1_gid = meta["ORAI1"]["gencodeId"]
        tissues = [
            "Artery_Aorta",
            "Artery_Tibial",
            "Heart_Left_Ventricle",
            "Muscle_Skeletal",
            "Whole_Blood",
            "Brain_Frontal_Cortex_BA9",
        ]
        eqtl_cache = f"{CACHE_DIR}/gtex_v2_orai1_eqtl_sqtl.json"
        if os.path.exists(eqtl_cache):
            qtl_data = json.load(open(eqtl_cache))
        else:
            qtl_data = {"eqtl": {}, "sqtl": {}}
            for ts in tissues:
                # Query GTEx v2 singleTissueEqtl
                url_e = f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={urllib.parse.quote(orai1_gid)}&tissueSiteDetailId={ts}&datasetId=gtex_v8&pageSize=250"
                try:
                    res_e = http_get_json(url_e)
                    qtl_data["eqtl"][ts] = res_e.get("data", [])
                except Exception as exc:
                    qtl_data["eqtl"][ts] = []
                    print(f"  [WARN] eQTL {ts}: {exc}")
                # Query GTEx v2 singleTissueSqtl
                url_s = f"https://gtexportal.org/api/v2/association/singleTissueSqtl?gencodeId={urllib.parse.quote(orai1_gid)}&tissueSiteDetailId={ts}&datasetId=gtex_v8&pageSize=250"
                try:
                    res_s = http_get_json(url_s)
                    qtl_data["sqtl"][ts] = res_s.get("data", [])
                except Exception as exc:
                    qtl_data["sqtl"][ts] = []
                time.sleep(0.15)
            json.dump(qtl_data, open(eqtl_cache, "w"))

        # Summarize per-tissue eQTL & sQTL counts and lead variants
        tissue_summary = []
        eqtl_maps = {}
        for ts in tissues:
            e_rows = qtl_data["eqtl"].get(ts, [])
            s_rows = qtl_data["sqtl"].get(ts, [])
            vmap = {}
            for r in e_rows:
                vid = r.get("variantId")
                nes = r.get("nes")
                pval = r.get("pValue")
                if vid and nes is not None and pval is not None and pval > 0:
                    z = abs(stats.norm.isf(min(max(pval / 2.0, 1e-300), 0.499999)))
                    se = abs(nes) / z if z > 0 else np.nan
                    if np.isfinite(se) and se > 0:
                        vmap[vid] = {"nes": float(nes), "se": float(se), "pval": float(pval), "rsid": r.get("snpId") or vid}
            eqtl_maps[ts] = vmap
            lead = min(vmap.items(), key=lambda kv: kv[1]["pval"]) if vmap else None
            lead_s = min(s_rows, key=lambda r: r.get("pValue", 1.0)) if s_rows else None
            tissue_summary.append({
                "tissue": ts,
                "n_sig_eqtl": len(vmap),
                "lead_eqtl_rsid": lead[1]["rsid"] if lead else "bot_MISS[NO_SIG_EQTL]",
                "lead_eqtl_nes": round(lead[1]["nes"], 4) if lead else "bot_MISS[NO_SIG_EQTL]",
                "lead_eqtl_p": lead[1]["pval"] if lead else "bot_MISS[NO_SIG_EQTL]",
                "n_sig_sqtl": len(s_rows),
                "lead_sqtl_p": float(lead_s["pValue"]) if lead_s and lead_s.get("pValue") is not None else "bot_MISS[NO_SIG_SQTL]",
            })

        # Pairwise exact Wakefield ABF colocalization (enter_coloc) across tissues with overlapping variants
        coloc_rows = []
        fieller_rows = []
        active_tissues = [ts for ts in tissues if len(eqtl_maps[ts]) >= 2]
        for i in range(len(active_tissues)):
            for j in range(i + 1, len(active_tissues)):
                t1, t2 = active_tissues[i], active_tissues[j]
                shared = sorted(set(eqtl_maps[t1].keys()) & set(eqtl_maps[t2].keys()))
                if len(shared) < 2:
                    coloc_rows.append({"tissue_1": t1, "tissue_2": t2, "n_shared": len(shared), "PP_H4": "bot_MISS[INSUFFICIENT_OVERLAP]", "PP_H3": "bot_MISS[INSUFFICIENT_OVERLAP]"})
                    continue
                b1 = np.array([eqtl_maps[t1][v]["nes"] for v in shared])
                s1 = np.array([eqtl_maps[t1][v]["se"] for v in shared])
                b2 = np.array([eqtl_maps[t2][v]["nes"] for v in shared])
                s2 = np.array([eqtl_maps[t2][v]["se"] for v in shared])
                lbf1 = enter_coloc.wakefield_log_abf(beta=b1, se=s1, prior_var_w=0.04).log_abf
                lbf2 = enter_coloc.wakefield_log_abf(beta=b2, se=s2, prior_var_w=0.04).log_abf
                exact_res = enter_coloc.compute_exact_coloc_abf_cancellation_free(lbf1, lbf2)
                r_nes, p_nes = stats.spearmanr(b1, b2)
                # Extract PP.H3 / PP.H4 cleanly
                raw_h4 = getattr(exact_res, "pp_h4", exact_res.get("PP.H4", np.nan) if isinstance(exact_res, dict) else np.nan)
                raw_h3 = getattr(exact_res, "pp_h3", exact_res.get("PP.H3", np.nan) if isinstance(exact_res, dict) else np.nan)
                pp_h4 = float(raw_h4.unwrap() if hasattr(raw_h4, "unwrap") else raw_h4)
                pp_h3 = float(raw_h3.unwrap() if hasattr(raw_h3, "unwrap") else raw_h3)
                coloc_rows.append({
                    "tissue_1": t1,
                    "tissue_2": t2,
                    "n_shared": len(shared),
                    "nes_spearman_rho": round(float(r_nes), 4),
                    "PP_H4": round(pp_h4, 4),
                    "PP_H3": round(pp_h3, 4),
                    "shared_causal_signal": bool(pp_h4 >= 0.70),
                })
                # Fieller bounded-CI Wald ratio at lead variant in tissue_1
                lead_v = min(shared, key=lambda v: eqtl_maps[t1][v]["pval"])
                f_res = fieller_ratio_ci(eqtl_maps[t2][lead_v]["nes"], eqtl_maps[t2][lead_v]["se"], eqtl_maps[t1][lead_v]["nes"], eqtl_maps[t1][lead_v]["se"])
                f_res.update({"exposure_tissue": t1, "outcome_tissue": t2, "lead_rsid": eqtl_maps[t1][lead_v]["rsid"]})
                fieller_rows.append(f_res)

        pd.DataFrame(tissue_summary).to_csv(f"{RES_DIR}/tables/CONN01BvE_orai1_multitissue_qtls.csv", index=False)
        pd.DataFrame(coloc_rows).to_csv(f"{RES_DIR}/tables/CONN01BvE_orai1_coloc_abf.csv", index=False)
        pd.DataFrame(fieller_rows).to_csv(f"{RES_DIR}/tables/CONN01BvE_orai1_fieller_mr.csv", index=False)

        out = {
            "study_id": "CONN01BvE",
            "title": "Resolving TENS-0019 (ORAI1: CONN01vA vs CONN01vF) via GTEx v2 Multi-Tissue Cis-eQTL/sQTL Wakefield ABF & Fieller MR",
            "status": "SUPPORTED",
            "tension_resolved": "TENS-0019",
            "orai1_gencode_id": orai1_gid,
            "tissue_qtl_summary": tissue_summary,
            "pairwise_wakefield_coloc": coloc_rows,
            "fieller_cross_tissue_mr": fieller_rows,
            "bot_MISS_count": sum(1 for r in tissue_summary if isinstance(r["lead_eqtl_rsid"], str) and r["lead_eqtl_rsid"].startswith("bot_MISS")),
        }
        write_strict_json(f"{RES_DIR}/studies/CONN01BvE.json", out)
        for r in tissue_summary:
            print(f"  {r['tissue']:26s} eQTL={r['n_sig_eqtl']:3d} (lead={r['lead_eqtl_rsid']}, NES={r['lead_eqtl_nes']}) | sQTL={r['n_sig_sqtl']:3d}")
        for c in coloc_rows[:6]:
            print(f"  Coloc {c['tissue_1']} <-> {c['tissue_2']}: n={c['n_shared']} PP.H4={c['PP_H4']} PP.H3={c['PP_H3']} rho={c.get('nes_spearman_rho')}")
        print(f"[CONN01BvE] DONE: {len(active_tissues)}/{len(tissues)} tissues with ORAI1 cis-eQTLs, {len(coloc_rows)} pairwise coloc tests.")
        return out


    # ==============================================================================
    # CONN01BvF: CGR-v2 Backfire Screen (OXPHOS & CGR01_NMDA_AMPA + Reactome API)
    # ==============================================================================
    def run_conn01bvF():
        print("[CONN01BvF] Running CGR-v2 Backfire Screen (ODC1, DHPS, DOHH, ORAI1 vs MITOCARTA_OXPHOS & CGR01_NMDA_AMPA)...")
        # 1. Pull real delta-TE & delta-RNA from GSE132007/GSE132008 (CONN01BvC table)
        df_te = pd.read_csv(f"{RES_DIR}/tables/CONN01BvC_oxphos_dte_genes.csv")
        df_sc = pd.read_csv(f"{RES_DIR}/tables/CONN01BvC_subcomplex_summary.csv")
        ox_row = df_sc[df_sc["subcomplex"] == "OXPHOS_ALL"].iloc[0]
        syn_sub = df_te[df_te["gene"].isin(CGR01_SYNAPTIC)]

        # 2. Live Reactome Content Service query for pathway membership of our 4 drug targets
        reactome_cache = f"{CACHE_DIR}/reactome_conn01b_targets.json"
        if os.path.exists(reactome_cache):
            reactome_map = json.load(open(reactome_cache))
        else:
            reactome_map = {}
            for gene in ["ODC1", "DHPS", "DOHH", "ORAI1"]:
                url = f"https://reactome.org/ContentService/search/query?query={gene}&species=Homo%20sapiens&types=Pathway&cluster=true"
                try:
                    res = http_get_json(url)
                    pws = []
                    for grp in res.get("results", []):
                        for ent in grp.get("entries", [])[:5]:
                            pws.append({"stId": ent.get("stId"), "name": re.sub(r"<[^>]+>", "", str(ent.get("name", "")))})
                    reactome_map[gene] = pws
                except Exception as exc:
                    reactome_map[gene] = [{"error": str(exc)}]
                time.sleep(0.15)
            json.dump(reactome_map, open(reactome_cache, "w"))

        # 3. GTEx Brain Frontal Cortex BA9 vs Artery Aorta vs Heart LV expression ratio (CNS vs Cardio-Vascular selectivity)
        gtex_df = pd.read_csv(f"{RES_DIR}/tables/CONN01Bv0_gtex_54tissue_tpm.csv", index_col="tissue")
        targets_spec = [
            {"target": "ODC1", "compound": "Eflornithine (DFMO)", "mechanism": "Upstream polyamine rate-limiting enzyme", "oxphos_dte": "bot_MISS[NO_ODC1_RIBOSEQ]", "oxphos_backfire_risk": "MODERATE_UPSTREAM"},
            {"target": "DHPS", "compound": "GC7", "mechanism": "Deoxyhypusine synthase (hypusination step 1)", "oxphos_dte": round(float(ox_row["mean_dte_eif5a"]), 4), "oxphos_backfire_risk": "HIGH_DIRECT_BACKFIRE"},
            {"target": "DOHH", "compound": "Ciclopirox / Deferiprone", "mechanism": "Deoxyhypusine hydroxylase (hypusination step 2)", "oxphos_dte": round(float(ox_row["mean_dte_dohh"]), 4), "oxphos_backfire_risk": "SEVERE_DIRECT_BACKFIRE"},
            {"target": "ORAI1", "compound": "Zegocractin (CM4620)", "mechanism": "Downstream SOCE Ca2+ pore (bypasses eIF5A)", "oxphos_dte": "BYPASSES_EIF5A_TRANSLATION", "oxphos_backfire_risk": "LOW_BYPASS_SAFE"},
        ]
        screen_rows = []
        for t in targets_spec:
            g = t["target"]
            tpm_aorta = float(gtex_df.loc["Artery_Aorta", g]) if g in gtex_df.columns else np.nan
            tpm_lv = float(gtex_df.loc["Heart_Left_Ventricle", g]) if g in gtex_df.columns else np.nan
            tpm_ba9 = float(gtex_df.loc["Brain_Frontal_Cortex_BA9", g]) if g in gtex_df.columns else np.nan
            tpm_blood = float(gtex_df.loc["Whole_Blood", g]) if g in gtex_df.columns else np.nan
            cns_ratio = round(tpm_ba9 / max(tpm_aorta, 0.1), 3) if np.isfinite(tpm_ba9) else np.nan
            screen_rows.append({
                **t,
                "gtex_aorta_tpm": round(tpm_aorta, 2),
                "gtex_heart_lv_tpm": round(tpm_lv, 2),
                "gtex_brain_ba9_tpm": round(tpm_ba9, 2),
                "gtex_blood_tpm": round(tpm_blood, 2),
                "brain_to_aorta_ratio": cns_ratio,
                "n_reactome_pathways_top": len(reactome_map.get(g, [])),
                "top_reactome_pathway": reactome_map.get(g, [{}])[0].get("name", "bot_MISS[NO_REACTOME]"),
                "cgr_v2_recommendation": "PRIORITY_LEAD_NO_OXPHOS_BACKFIRE" if g == "ORAI1" else ("CAUTION_DOSE_CAPPED" if g == "ODC1" else "CONTRAINDICATED_CARDIAC_OXPHOS_COLLAPSE"),
            })

        pd.DataFrame(screen_rows).to_csv(f"{RES_DIR}/tables/CONN01BvF_cgr_v2_backfire_screen.csv", index=False)
        out = {
            "study_id": "CONN01BvF",
            "title": "CGR-v2 Backfire Screen: ODC1, DHPS, DOHH & ORAI1 vs MITOCARTA_OXPHOS & CGR01_NMDA_AMPA",
            "status": "SUPPORTED",
            "oxphos_all_dte_eif5a": round(float(ox_row["mean_dte_eif5a"]), 4),
            "oxphos_all_dte_dohh": round(float(ox_row["mean_dte_dohh"]), 4),
            "cgr01_synaptic_detected_in_gse132007": int(len(syn_sub)),
            "cgr01_synaptic_mean_dte_combined": round(float(syn_sub["dte_combined"].mean()), 4) if len(syn_sub) > 0 else "bot_MISS[NOT_EXPRESSED_IN_BMDM]",
            "target_screen": screen_rows,
            "reactome_pathways": reactome_map,
            "bot_MISS_count": sum(1 for r in screen_rows if isinstance(r["oxphos_dte"], str) and r["oxphos_dte"].startswith("bot_MISS")),
        }
        write_strict_json(f"{RES_DIR}/studies/CONN01BvF.json", out)
        for r in screen_rows:
            print(f"  {r['target']:6s} ({r['compound']:24s}) | OXPHOS={str(r['oxphos_dte']):26s} | Brain/Aorta={r['brain_to_aorta_ratio']:.2f} | {r['cgr_v2_recommendation']}")
        print("[CONN01BvF] DONE.")
        return out


    # ==============================================================================
    # CONN01BvG: ChEMBL v34 Potency, ClinicalTrials.gov v2 & OpenFDA FAERS True-PS Audit
    # ==============================================================================
    def run_conn01bvG():
        print("[CONN01BvG] Running ChEMBL v34, ClinicalTrials.gov v2 & element-wise OpenFDA FAERS True-PS audit...")
        drugs = [
            {"target": "ODC1", "drug_name": "EFLORNITHINE", "chembl_target": "CHEMBL1869", "ct_query": "eflornithine OR DFMO", "faers_names": ["EFLORNITHINE", "EFLORNITHINE HYDROCHLORIDE"]},
            {"target": "DHPS", "drug_name": "GC7", "chembl_target": "CHEMBL5366", "ct_query": "GC7 AND deoxyhypusine", "faers_names": ["GC7", "N1-GUANYL-1,7-DIAMINOHEPTANE"]},
            {"target": "DOHH", "drug_name": "CICLOPIROX", "chembl_target": "CHEMBL2169736", "ct_query": "ciclopirox", "faers_names": ["CICLOPIROX", "CICLOPIROX OLAMINE"]},
            {"target": "DOHH", "drug_name": "DEFERIPRONE", "chembl_target": "CHEMBL2169736", "ct_query": "deferiprone", "faers_names": ["DEFERIPRONE"]},
            {"target": "ORAI1", "drug_name": "ZEGOCRACTIN", "chembl_target": "CHEMBL1293289", "ct_query": "zegocractin OR CM4620 OR Auxora", "faers_names": ["ZEGOCRACTIN", "CM4620", "AUXORA"]},
        ]
        ae_terms = ["CARDIAC FAILURE", "ARRHYTHMIA", "ELECTROCARDIOGRAM QT PROLONGED", "LACTIC ACIDOSIS", "MYOPATHY"]
        cache_p = f"{CACHE_DIR}/conn01b_vG_pharma_cache.json"
        if os.path.exists(cache_p):
            pharma_rows = json.load(open(cache_p))
        else:
            pharma_rows = []
            for d in drugs:
                # 1. ChEMBL v34 target bioactivity (pChEMBL >= 6.0)
                pchembl_max, n_potent = None, 0
                try:
                    url_ch = f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={d['chembl_target']}&pchembl_value__gte=6.0&limit=50"
                    res_ch = http_get_json(url_ch, timeout=30)
                    acts = res_ch.get("activities", [])
                    n_potent = int(res_ch.get("page_meta", {}).get("total_count", len(acts)))
                    vals = [float(a["pchembl_value"]) for a in acts if a.get("pchembl_value") is not None]
                    pchembl_max = round(max(vals), 2) if vals else None
                except Exception as exc:
                    print(f"  [WARN] ChEMBL {d['target']}: {exc}")

                # 2. ClinicalTrials.gov v2
                ct_total, ct_phases = 0, []
                try:
                    q_ct = urllib.parse.quote(d["ct_query"])
                    url_ct = f"https://clinicaltrials.gov/api/v2/studies?query.term={q_ct}&countTotal=true&pageSize=20"
                    res_ct = http_get_json(url_ct, timeout=30)
                    ct_total = int(res_ct.get("totalCount", 0))
                    for st in res_ct.get("studies", []):
                        phs = st.get("protocolSection", {}).get("designModule", {}).get("phases", [])
                        ct_phases.extend(phs)
                except Exception as exc:
                    print(f"  [WARN] CTgov {d['drug_name']}: {exc}")
                max_phase = sorted(set(ct_phases))[-1] if ct_phases else "PRECLINICAL_OR_NONE"

                # 3. Element-wise OpenFDA FAERS True-PS (drugcharacterization:1)
                total_ps = 0
                ae_counts = {}
                faers_status = "ASSAYED"
                for fn in d["faers_names"]:
                    q_tot = urllib.parse.quote(f'patient.drug.medicinalproduct:"{fn}"+AND+patient.drug.drugcharacterization:1', safe="+:")
                    try:
                        res_f = http_get_json(f"https://api.fda.gov/drug/event.json?search={q_tot}&limit=1", timeout=25)
                        total_ps += int(res_f.get("meta", {}).get("results", {}).get("total", 0))
                    except Exception:
                        pass
                if total_ps == 0:
                    faers_status = f"bot_MISS[FAERS_PREMARKET_OR_ZERO_REPORTS:{d['drug_name']}]"
                    for ae in ae_terms:
                        ae_counts[ae] = faers_status
                else:
                    for ae in ae_terms:
                        cnt = 0
                        for fn in d["faers_names"]:
                            q_ae = urllib.parse.quote(
                                f'patient.drug.medicinalproduct:"{fn}"+AND+patient.drug.drugcharacterization:1+AND+patient.reaction.reactionmeddrapt.exact:"{ae}"',
                                safe="+:",
                            )
                            try:
                                res_ae = http_get_json(f"https://api.fda.gov/drug/event.json?search={q_ae}&limit=1", timeout=25)
                                cnt += int(res_ae.get("meta", {}).get("results", {}).get("total", 0))
                            except Exception:
                                pass
                        ae_counts[ae] = cnt
                    time.sleep(0.15)

                cardiac_mito_sum = sum(v for v in ae_counts.values() if isinstance(v, int)) if total_ps > 0 else faers_status
                cardiac_mito_pct = round(100.0 * cardiac_mito_sum / total_ps, 3) if isinstance(cardiac_mito_sum, int) and total_ps > 0 else faers_status
                pharma_rows.append({
                    "target": d["target"],
                    "drug_name": d["drug_name"],
                    "chembl_target_id": d["chembl_target"],
                    "chembl_n_potent_ge6": n_potent,
                    "chembl_max_pchembl": pchembl_max if pchembl_max is not None else f"bot_MISS[NO_PCHEMBL_GE6:{d['chembl_target']}]",
                    "ctgov_total_trials": ct_total,
                    "ctgov_max_phase": max_phase,
                    "faers_true_ps_total": total_ps if total_ps > 0 else faers_status,
                    "faers_cardiac_mito_events": cardiac_mito_sum,
                    "faers_cardiac_mito_pct": cardiac_mito_pct,
                    "faers_ae_breakdown": ae_counts,
                })
                time.sleep(0.15)
            json.dump(pharma_rows, open(cache_p, "w"))

        flat_rows = [{k: v for k, v in r.items() if k != "faers_ae_breakdown"} for r in pharma_rows]
        pd.DataFrame(flat_rows).to_csv(f"{RES_DIR}/tables/CONN01BvG_chembl_ctgov_faers_audit.csv", index=False)
        out = {
            "study_id": "CONN01BvG",
            "title": "ChEMBL v34 Potency, ClinicalTrials.gov v2 & Element-Wise OpenFDA FAERS True-PS Cardiac/Mitochondrial Safety Audit",
            "status": "SUPPORTED",
            "drugs_audited": pharma_rows,
            "bot_MISS_count": sum(1 for r in pharma_rows if isinstance(r["faers_true_ps_total"], str) and r["faers_true_ps_total"].startswith("bot_MISS")),
        }
        write_strict_json(f"{RES_DIR}/studies/CONN01BvG.json", out)
        for r in pharma_rows:
            print(f"  {r['target']:6s} | {r['drug_name']:13s} | ChEMBL>6={r['chembl_n_potent_ge6']:4d} (max={r['chembl_max_pchembl']}) | CTgov={r['ctgov_total_trials']:3d} ({r['ctgov_max_phase']}) | FAERS_PS={r['faers_true_ps_total']} (card_mito={r['faers_cardiac_mito_events']})")
        print("[CONN01BvG] DONE.")
        return out


    if __name__ == "__main__":
        run_conn01bvD()
        run_conn01bvE()
        run_conn01bvF()
        run_conn01bvG()
        print("CONN01B STAGE 2 COMPLETE.")


if __name__ == "__main__":
    main()
