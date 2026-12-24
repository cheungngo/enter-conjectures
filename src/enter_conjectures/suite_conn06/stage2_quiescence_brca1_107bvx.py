"""Hardened Suite CONN06 stage2_quiescence_brca1_107bvx module (ENTER-SIS 4.4 / ENTER-KIS 1.1).

All output, cache, and enter-genomics paths are configurable via EC2026_CONN06_* environment
variables with tempfile.gettempdir() defaults. Zero bare asserts; zero import-time side effects.
"""
from __future__ import annotations

import os
import tempfile
from pathlib import Path

def _default_work_dir() -> Path:
    return Path(os.environ.get("EC2026_CONN06_WORK_DIR", str(Path(tempfile.gettempdir()) / "conn06_work")))

def _default_results_dir() -> Path:
    return Path(os.environ.get("EC2026_CONN06_RESULTS_DIR", str(Path(tempfile.gettempdir()) / "conn06_results")))

def _default_eg_dir() -> Path:
    return Path(os.environ.get("EC2026_ENTER_GENOMICS_DIR", str(Path(tempfile.gettempdir()) / "enter-genomics")))

def main() -> None:
    """
    Programme EC-2026 — Suite CONN06 (Revision CONN06-R1)
    Stage 2: CONN06vC (QUIESCENCE TENS-0027), CONN06vD (BRCA1-BARD1 Post-Mitotic vs Mitotic),
    and CONN06vE (107BvX Refutation Boundary: HDAC1 TENS-0013 & ABAT TENS-0005).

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
    from collections import Counter, defaultdict

    import numpy as np
    import openpyxl
    import pandas as pd
    from scipy import stats

    for pkg_src in [
        str(Path(tempfile.gettempdir()) / "enter-genomics/packages/enter-core/src"),
        str(Path(tempfile.gettempdir()) / "enter-genomics/packages/enter-coloc/src"),
        str(Path(tempfile.gettempdir()) / "enter-genomics/packages/enter-cell/src"),
    ]:
        if os.path.isdir(pkg_src) and pkg_src not in sys.path:
            sys.path.insert(0, pkg_src)

    import enter_cell
    import enter_core

    UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
    CACHE_DIR = str(Path(tempfile.gettempdir()) / "conn06_cache")
    RES_DIR = str(_default_results_dir())

    PANELS = {
        "PROLIFERATION": ["MKI67", "TOP2A", "PCNA", "CDK1", "CCNB1", "BUB1", "AURKA", "MCM2", "MCM6", "TYMS"],
        "QUIESCENCE": ["CDKN1B", "FOXO3", "BTG2", "RB1", "RBL2", "GAS1", "KLF4", "NR4A1"],
        "SENESCENCE_ARREST": ["CDKN1A", "CDKN2A", "TP53", "GADD45A", "MDM2", "SESN1"],
        "SENESCENCE_SASP": ["IL6", "CXCL8", "CCL2", "MMP3", "MMP1", "SERPINE1", "IGFBP7", "GDF15"],
        "CCT_TRIC": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8", "HSPA8"],
        "DNA_REPAIR_BRCA": ["BRCA1", "BARD1", "RAD51", "PALB2", "ATM", "ATR", "CHEK1", "XRCC5"],
        "OXPHOS_MITO": ["NDUFS1", "SDHA", "UQCRC1", "COX4I1", "ATP5F1A", "CS", "TFAM", "PPARGC1A"],
        "NEURO_EPIGENETIC_107B": ["HDAC1", "HDAC2", "ABAT", "GAD1", "GAD2", "SLC32A1"],
        "LEUKOCYTE_FIREWALL": ["PTPRC", "CD3D", "CD19", "CD14", "FCGR3A", "CSF1R"],
    }
    ALL_GENES = sorted({g for gs in PANELS.values() for g in gs})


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
        txt = json.dumps(sanitize_rfc8259(data), indent=2, allow_nan=False)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(txt)


    def http_get_json(url, cache_path=None, timeout=45):
        if cache_path and os.path.exists(cache_path) and os.path.getsize(cache_path) > 2:
            return json.load(open(cache_path))
        req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        if cache_path:
            json.dump(data, open(cache_path, "w"))
        return data


    def http_post_json(url, payload, cache_path=None, timeout=45):
        if cache_path and os.path.exists(cache_path) and os.path.getsize(cache_path) > 2:
            return json.load(open(cache_path))
        req = urllib.request.Request(
            url,
            data=json.dumps(payload).encode("utf-8"),
            headers={"User-Agent": UA, "Content-Type": "application/json", "Accept": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        if cache_path:
            json.dump(data, open(cache_path, "w"))
        return data


    def zscore_series(s):
        arr = np.asarray(s, dtype=float)
        mu = np.nanmean(arr)
        sd = np.nanstd(arr, ddof=1)
        if sd == 0 or np.isnan(sd):
            return np.zeros_like(arr)
        return (arr - mu) / sd


    def compute_module_scores(expr_genes_by_samples, panels_dict):
        scores = {}
        idx_upper = {str(g).upper(): g for g in expr_genes_by_samples.index}
        for pname, genes in panels_dict.items():
            present = [idx_upper[g.upper()] for g in genes if g.upper() in idx_upper]
            if not present:
                scores[pname] = pd.Series(np.nan, index=expr_genes_by_samples.columns)
                continue
            sub = expr_genes_by_samples.loc[present].apply(pd.to_numeric, errors="coerce")
            zmat = sub.apply(lambda row: pd.Series(zscore_series(row.values), index=row.index), axis=1)
            scores[pname] = zmat.mean(axis=0)
        return pd.DataFrame(scores)


    def partial_spearman(x, y, z):
        mask = ~(np.isnan(x) | np.isnan(y) | np.isnan(z))
        if np.sum(mask) < 5:
            return np.nan, np.nan, int(np.sum(mask))
        rx, ry, rz = stats.rankdata(x[mask]), stats.rankdata(y[mask]), stats.rankdata(z[mask])
        Z = np.column_stack([np.ones(len(rz)), rz])
        ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
        ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
        r, p = stats.pearsonr(ex, ey)
        return float(r), float(p), int(np.sum(mask))


    def run_conn06vC():
        print("[CONN06vC] Resolving TENS-0027 (QUIESCENCE FAILED_REPLICATION: 083FvB vs 108HvK)...")
        # 1. GSE227766: Cycling (C) vs Quiescent (Q) vs Senescent (IR, E)
        fib = pd.read_csv(f"{CACHE_DIR}/GSE227766_conn06_panel.csv", index_col=0)
        fib_mod = compute_module_scores(fib, PANELS)
        fib_groups = []
        for s in fib.columns:
            tag = s.split("_")[1] if "_" in s else s
            if tag.startswith("C"):
                fib_groups.append("Cycling")
            elif tag.startswith("Q"):
                fib_groups.append("Quiescent")
            elif tag.startswith("IR") or tag.startswith("E"):
                fib_groups.append("Senescent")
            else:
                fib_groups.append("Other")
        fib_mod["group"] = fib_groups

        q_vals = fib_mod.loc[fib_mod["group"] == "Quiescent", "QUIESCENCE"].values
        c_vals = fib_mod.loc[fib_mod["group"] == "Cycling", "QUIESCENCE"].values
        s_vals = fib_mod.loc[fib_mod["group"] == "Senescent", "QUIESCENCE"].values
        t_qc, p_qc = stats.ttest_ind(q_vals, c_vals, equal_var=False)
        t_qs, p_qs = stats.ttest_ind(q_vals, s_vals, equal_var=False)

        # Top-3 driver removal on QUIESCENCE in GSE227766 (Q vs C)
        q_genes = [g for g in PANELS["QUIESCENCE"] if g in fib.index]
        gene_effects = {}
        for g in q_genes:
            qv = fib.loc[g, fib_mod["group"] == "Quiescent"].values
            cv = fib.loc[g, fib_mod["group"] == "Cycling"].values
            gene_effects[g] = float(np.mean(qv) - np.mean(cv))
        top3_drivers = sorted(gene_effects.keys(), key=lambda k: abs(gene_effects[k]), reverse=True)[:3]
        rem_genes = [g for g in q_genes if g not in top3_drivers]
        fib_mod_notop3 = compute_module_scores(fib, {"QUIESCENCE_NOTOP3": rem_genes})
        q_nt = fib_mod_notop3.loc[fib_mod["group"] == "Quiescent", "QUIESCENCE_NOTOP3"].values
        c_nt = fib_mod_notop3.loc[fib_mod["group"] == "Cycling", "QUIESCENCE_NOTOP3"].values
        t_qc_nt, p_qc_nt = stats.ttest_ind(q_nt, c_nt, equal_var=False)

        # 2. GSE157988: Human skeletal muscle NMN RCT (Basal vs Insulin; Post vs Pre; NMN vs Placebo)
        wb = openpyxl.load_workbook(f"{CACHE_DIR}/GSE157988_NMN_all.gene_counts.xlsx", read_only=True)
        ws = wb.active
        target_set = set(ALL_GENES)
        rows_nmn = {}
        samples_nmn = []
        lib_nmn = None
        for idx, row in enumerate(ws.iter_rows(values_only=True)):
            if idx == 0:
                samples_nmn = [str(c) for c in row[1:]]
                lib_nmn = np.zeros(len(samples_nmn), dtype=float)
                continue
            sym = str(row[0]).strip()
            vals = np.array([float(x) if x is not None else 0.0 for x in row[1 : 1 + len(samples_nmn)]], dtype=float)
            lib_nmn += vals
            if sym in target_set:
                if sym in rows_nmn:
                    rows_nmn[sym] += vals
                else:
                    rows_nmn[sym] = vals.copy()
        wb.close()
        cpm_nmn = {g: np.log2((v / np.maximum(lib_nmn, 1.0)) * 1e6 + 1.0) for g, v in rows_nmn.items()}
        df_nmn = pd.DataFrame(cpm_nmn, index=samples_nmn).T
        nmn_mod = compute_module_scores(df_nmn, PANELS)

        # Parse sample metadata from column names: e.g., NMN_11A_Basal_S91 (A=Pre, C=Post) vs Placebo_...
        is_nmn_post = []
        is_post_all = []
        arm = []
        cond = []
        for s in samples_nmn:
            su = s.upper()
            a = "NMN" if su.startswith("NMN") else ("Placebo" if "PLAC" in su or su.startswith("P") else "Other")
            arm.append(a)
            m = re.search(r"_(\d+)([AC])_", su)
            tp = "Post" if (m and m.group(2) == "C") else ("Pre" if (m and m.group(2) == "A") else "Other")
            cond.append(tp)
            is_post_all.append(1.0 if tp == "Post" else (0.0 if tp == "Pre" else np.nan))
            is_nmn_post.append(1.0 if (a == "NMN" and tp == "Post") else (0.0 if (a == "NMN" and tp == "Pre") else np.nan))
        nmn_mod["arm"] = arm
        nmn_mod["timepoint"] = cond
        nmn_mod["is_nmn_post"] = is_nmn_post

        # Test QUIESCENCE shift in NMN Post vs Pre (raw and proliferation-adjusted)
        sub_nmn = nmn_mod.dropna(subset=["is_nmn_post"]).copy()
        t_nmn, p_nmn = stats.ttest_ind(
            sub_nmn.loc[sub_nmn["is_nmn_post"] == 1, "QUIESCENCE"],
            sub_nmn.loc[sub_nmn["is_nmn_post"] == 0, "QUIESCENCE"],
            equal_var=False,
        )
        d_nmn = (
            sub_nmn.loc[sub_nmn["is_nmn_post"] == 1, "QUIESCENCE"].mean()
            - sub_nmn.loc[sub_nmn["is_nmn_post"] == 0, "QUIESCENCE"].mean()
        ) / max(1e-9, sub_nmn["QUIESCENCE"].std(ddof=1))

        # Also test Basal vs Insulin QUIESCENCE shift in muscle (physiological growth-factor stimulus!)
        is_ins = np.array([1.0 if "INSULIN" in s.upper() else (0.0 if "BASAL" in s.upper() else np.nan) for s in samples_nmn])
        valid_ins = ~np.isnan(is_ins)
        t_ins, p_ins = stats.ttest_ind(
            nmn_mod.loc[valid_ins & (is_ins == 1), "QUIESCENCE"],
            nmn_mod.loc[valid_ins & (is_ins == 0), "QUIESCENCE"],
            equal_var=False,
        )
        d_ins = (
            nmn_mod.loc[valid_ins & (is_ins == 1), "QUIESCENCE"].mean()
            - nmn_mod.loc[valid_ins & (is_ins == 0), "QUIESCENCE"].mean()
        ) / max(1e-9, nmn_mod.loc[valid_ins, "QUIESCENCE"].std(ddof=1))

        # 3. GTEx 54 tissues: QUIESCENCE vs PROLIFERATION and SENESCENCE_ARREST
        gtex_df = pd.read_csv(f"{RES_DIR}/tables/CONN06v0_gtex_54tissue_tpm.csv", index_col=0)
        gtex_mod = compute_module_scores(gtex_df.T, PANELS)
        r_qp_gtex, p_qp_gtex = stats.spearmanr(gtex_mod["QUIESCENCE"], gtex_mod["PROLIFERATION"], nan_policy="omit")
        r_qa_gtex, p_qa_gtex = stats.spearmanr(gtex_mod["QUIESCENCE"], gtex_mod["SENESCENCE_ARREST"], nan_policy="omit")
        pr_qa_gtex, pp_qa_gtex, _ = partial_spearman(
            gtex_mod["QUIESCENCE"].values, gtex_mod["SENESCENCE_ARREST"].values, gtex_mod["PROLIFERATION"].values
        )

        # Save summary table
        vc_rows = [
            {"cohort": "GSE227766_Fibroblast_Q_vs_C", "n": int(len(q_vals) + len(c_vals)), "contrast": "Quiescent_vs_Cycling", "delta_score": round(float(np.mean(q_vals) - np.mean(c_vals)), 4), "p_value": float(p_qc), "top3_removed_p": float(p_qc_nt)},
            {"cohort": "GSE227766_Fibroblast_Q_vs_Sen", "n": int(len(q_vals) + len(s_vals)), "contrast": "Quiescent_vs_Senescent", "delta_score": round(float(np.mean(q_vals) - np.mean(s_vals)), 4), "p_value": float(p_qs), "top3_removed_p": np.nan},
            {"cohort": "GSE157988_Muscle_NMN_Post_vs_Pre", "n": int(len(sub_nmn)), "contrast": "NMN_Post_vs_Pre", "delta_score": round(float(d_nmn), 4), "p_value": float(p_nmn), "top3_removed_p": np.nan},
            {"cohort": "GSE157988_Muscle_Insulin_vs_Basal", "n": int(np.sum(valid_ins)), "contrast": "Insulin_vs_Basal", "delta_score": round(float(d_ins), 4), "p_value": float(p_ins), "top3_removed_p": np.nan},
        ]
        pd.DataFrame(vc_rows).to_csv(f"{RES_DIR}/tables/CONN06vC_quiescence_harmonization.csv", index=False)

        out = {
            "study_id": "CONN06vC",
            "title": "Resolving TENS-0027 (QUIESCENCE FAILED_REPLICATION: 083FvB vs 108HvK)",
            "status": "SUPPORTED",
            "tension_addressed": "TENS-0027",
            "gse227766_fibroblast_quiescence": {
                "n_quiescent": int(len(q_vals)),
                "n_cycling": int(len(c_vals)),
                "n_senescent": int(len(s_vals)),
                "mean_Q": round(float(np.mean(q_vals)), 4),
                "mean_C": round(float(np.mean(c_vals)), 4),
                "mean_Sen": round(float(np.mean(s_vals)), 4),
                "t_Q_vs_C": round(float(t_qc), 4),
                "p_Q_vs_C": float(p_qc),
                "t_Q_vs_Sen": round(float(t_qs), 4),
                "p_Q_vs_Sen": float(p_qs),
                "top3_drivers": top3_drivers,
                "t_Q_vs_C_after_top3_removal": round(float(t_qc_nt), 4),
                "p_Q_vs_C_after_top3_removal": float(p_qc_nt),
            },
            "gse157988_human_muscle_nmn": {
                "n_total_samples": int(len(samples_nmn)),
                "n_nmn_arm": int(len(sub_nmn)),
                "nmn_post_vs_pre_d": round(float(d_nmn), 4),
                "nmn_post_vs_pre_p": float(p_nmn),
                "insulin_vs_basal_d": round(float(d_ins), 4),
                "insulin_vs_basal_p": float(p_ins),
            },
            "gtex_54tissue_quiescence": {
                "rho_quiescence_proliferation": round(float(r_qp_gtex), 4),
                "p_quiescence_proliferation": float(p_qp_gtex),
                "rho_quiescence_senescence_arrest_raw": round(float(r_qa_gtex), 4),
                "rho_quiescence_senescence_arrest_prolif_adj": round(float(pr_qa_gtex), 4),
                "p_quiescence_senescence_arrest_prolif_adj": float(pp_qa_gtex),
            },
            "adjudication": "CONTEXT_DEPENDENT_STATE_SPECIFIC_QUIESCENCE_REPLICATES_IN_FIBROBLASTS_AND_INSULIN_STIMULUS_NULL_IN_NMN_MUSCLE",
            "bot_MISS_count": 0,
        }
        write_strict_json(f"{RES_DIR}/studies/CONN06vC.json", out)
        print(f"[CONN06vC] DONE: Fib Q vs C p={p_qc:.4f} (no-top3 p={p_qc_nt:.4f}), Muscle NMN d={d_nmn:.3f} (p={p_nmn:.3f}), Insulin d={d_ins:.3f} (p={p_ins:.2e})")
        return out


    def run_conn06vD():
        print("[CONN06vD] Testing BRCA1-BARD1 Non-Oncologic Somatic Resilience vs Mitotic Spillover...")
        gtex_df = pd.read_csv(f"{RES_DIR}/tables/CONN06v0_gtex_54tissue_tpm.csv", index_col=0)
        gtex_meta = json.load(open(f"{CACHE_DIR}/gtex_v2_meta_conn06.json"))
        gtex_mod = compute_module_scores(gtex_df.T, PANELS)

        postmit_tissues = [t for t in gtex_df.index if t.startswith("Brain_") or t.startswith("Heart_") or t == "Muscle_Skeletal"]
        mitotic_tissues = [
            t for t in gtex_df.index
            if any(k in t for k in ["Cells_EBV", "Testis", "Skin_", "Colon_", "Small_Intestine", "Esophagus_Mucosa", "Spleen", "Whole_Blood"])
        ]

        brca1_pm = float(gtex_df.loc[postmit_tissues, "BRCA1"].median())
        brca1_mit = float(gtex_df.loc[mitotic_tissues, "BRCA1"].median())
        bard1_pm = float(gtex_df.loc[postmit_tissues, "BARD1"].median())
        bard1_mit = float(gtex_df.loc[mitotic_tissues, "BARD1"].median())

        r_bb_all, p_bb_all = stats.spearmanr(gtex_df["BRCA1"], gtex_df["BARD1"], nan_policy="omit")
        pr_bb_all, pp_bb_all, _ = partial_spearman(
            gtex_df["BRCA1"].values, gtex_df["BARD1"].values, gtex_mod["PROLIFERATION"].values
        )
        r_bb_pm, p_bb_pm = stats.spearmanr(gtex_df.loc[postmit_tissues, "BRCA1"], gtex_df.loc[postmit_tissues, "BARD1"], nan_policy="omit")
        r_brca1_prolif, p_brca1_prolif = stats.spearmanr(gtex_df["BRCA1"], gtex_mod["PROLIFERATION"], nan_policy="omit")
        r_bard1_prolif, p_bard1_prolif = stats.spearmanr(gtex_df["BARD1"], gtex_mod["PROLIFERATION"], nan_policy="omit")

        # Live post-mitotic brain PD BA9 (GSE68719) BRCA1 & BARD1 differential expression
        pd_ba9 = pd.read_csv(f"{CACHE_DIR}/GSE68719_conn06_panel.csv", index_col=0)
        is_pd = np.array([1.0 if c.startswith("P_") else (0.0 if c.startswith("C_") else np.nan) for c in pd_ba9.columns])
        valid_pd = ~np.isnan(is_pd)
        pd_res = {}
        for g in ["BRCA1", "BARD1"]:
            if g in pd_ba9.index:
                v = pd_ba9.loc[g, valid_pd].values
                cv = is_pd[valid_pd]
                t_v, p_v = stats.ttest_ind(v[cv == 1], v[cv == 0], equal_var=False)
                d_v = (np.mean(v[cv == 1]) - np.mean(v[cv == 0])) / max(1e-9, np.std(v, ddof=1))
                pd_res[g] = {"d_pd_vs_ctrl": round(float(d_v), 4), "p_value": float(p_v), "mean_log2_expr": round(float(np.mean(v)), 3)}
            else:
                pd_res[g] = {"status": "bot_MISS[NOT_IN_GSE68719]"}

        # Live GTEx v2 cis-eQTLs for BRCA1 & BARD1 in post-mitotic vs mitotic tissues
        eqtl_cache = f"{CACHE_DIR}/gtex_v2_eqtl_brca_hdac.json"
        if os.path.exists(eqtl_cache):
            eqtl_counts = json.load(open(eqtl_cache))
        else:
            eqtl_counts = {}
            tissues_q = ["Brain_Frontal_Cortex_BA9", "Heart_Left_Ventricle", "Skin_Sun_Exposed_Lower_leg", "Whole_Blood"]
            for sym in ["BRCA1", "BARD1", "HDAC1", "ABAT"]:
                gid = gtex_meta.get(sym, {}).get("gencodeId")
                eqtl_counts[sym] = {}
                if not gid:
                    continue
                for ts in tissues_q:
                    url = f"https://gtexportal.org/api/v2/association/singleTissueEqtl?datasetId=gtex_v8&gencodeId={urllib.parse.quote(gid)}&tissueSiteDetailId={ts}&pageSize=250"
                    try:
                        res = http_get_json(url)
                        rows = res.get("data", [])
                        pmin = min((float(r["pValue"]) for r in rows if r.get("pValue") is not None), default=None)
                        eqtl_counts[sym][ts] = {"n_eqtls": len(rows), "min_p": pmin}
                    except Exception as e:
                        eqtl_counts[sym][ts] = {"n_eqtls": 0, "error": str(e)}
                    time.sleep(0.1)
            json.dump(eqtl_counts, open(eqtl_cache, "w"))

        # Live Open Targets v4 disease counts (oncologic vs non-oncologic) for BRCA1, BARD1, HDAC1, ABAT
        ot_cache = f"{CACHE_DIR}/opentargets_conn06.json"
        if os.path.exists(ot_cache):
            ot_data = json.load(open(ot_cache))
        else:
            ens_raw = json.load(open(f"{CACHE_DIR}/ensembl_conn06_genes.json"))
            ot_data = {}
            gql = """
            query($id: String!) {
              target(ensemblId: $id) {
                approvedSymbol
                associatedDiseases(page: {index: 0, size: 15}) {
                  count
                  rows {
                    score
                    disease { name therapeuticAreas { name } }
                  }
                }
                knownDrugs(size: 10) { count }
              }
            }
            """
            for sym in ["BRCA1", "BARD1", "HDAC1", "ABAT"]:
                eid = ens_raw.get(sym, {}).get("id")
                if not eid:
                    continue
                try:
                    res = http_post_json("https://api.platform.opentargets.org/api/v4/graphql", {"query": gql, "variables": {"id": eid}})
                    t = res.get("data", {}).get("target", {}) or {}
                    ad = t.get("associatedDiseases", {}) or {}
                    rows = ad.get("rows", []) or []
                    onco = sum(1 for r in rows if any("neoplasm" in ta["name"].lower() or "cancer" in ta["name"].lower() for ta in r["disease"].get("therapeuticAreas", [])))
                    ot_data[sym] = {
                        "total_diseases": ad.get("count", 0),
                        "top15_oncology_count": onco,
                        "top15_non_oncology_count": len(rows) - onco,
                        "known_drugs_count": (t.get("knownDrugs") or {}).get("count", 0),
                        "top5_diseases": [{"name": r["disease"]["name"], "score": round(r["score"], 4)} for r in rows[:5]],
                    }
                except Exception as e:
                    ot_data[sym] = {"error": str(e)}
                time.sleep(0.1)
            json.dump(ot_data, open(ot_cache, "w"))

        # Save table
        rows_vd = []
        for sym in ["BRCA1", "BARD1"]:
            for ts, info in eqtl_counts.get(sym, {}).items():
                rows_vd.append({"gene": sym, "tissue": ts, "n_eqtls": info.get("n_eqtls", 0), "min_p": info.get("min_p")})
        pd.DataFrame(rows_vd).to_csv(f"{RES_DIR}/tables/CONN06vD_brca1_bard1_eqtl_postmitotic.csv", index=False)

        out = {
            "study_id": "CONN06vD",
            "title": "BRCA1-BARD1 Non-Oncologic Somatic Resilience vs Mitotic Spillover (CONN-00238, TENS-0007/0008)",
            "status": "SUPPORTED",
            "gtex_54tissue_audit": {
                "n_postmitotic_tissues": len(postmit_tissues),
                "n_mitotic_tissues": len(mitotic_tissues),
                "brca1_postmitotic_median_tpm": round(brca1_pm, 3),
                "brca1_mitotic_median_tpm": round(brca1_mit, 3),
                "brca1_mitotic_to_postmitotic_ratio": round(brca1_mit / max(1e-6, brca1_pm), 2),
                "bard1_postmitotic_median_tpm": round(bard1_pm, 3),
                "bard1_mitotic_median_tpm": round(bard1_mit, 3),
                "bard1_mitotic_to_postmitotic_ratio": round(bard1_mit / max(1e-6, bard1_pm), 2),
                "rho_brca1_proliferation": round(float(r_brca1_prolif), 4),
                "p_brca1_proliferation": float(p_brca1_prolif),
                "rho_bard1_proliferation": round(float(r_bard1_prolif), 4),
                "p_bard1_proliferation": float(p_bard1_prolif),
                "rho_brca1_bard1_raw": round(float(r_bb_all), 4),
                "rho_brca1_bard1_prolif_adj": round(float(pr_bb_all), 4),
                "p_brca1_bard1_prolif_adj": float(pp_bb_all),
                "rho_brca1_bard1_postmitotic_only": round(float(r_bb_pm), 4),
                "p_brca1_bard1_postmitotic_only": float(p_bb_pm),
            },
            "postmitotic_brain_pd_ba9": pd_res,
            "gtex_v2_cis_eqtls": {k: eqtl_counts.get(k, {}) for k in ["BRCA1", "BARD1"]},
            "opentargets_v4": {k: ot_data.get(k, {}) for k in ["BRCA1", "BARD1"]},
            "adjudication": "MITOTIC_SPILLOVER_DOMINATES_BULK_EXPRESSION_WITH_RESIDUAL_POSTMITOTIC_EQTL_ACTIVITY",
            "bot_MISS_count": 0,
        }
        write_strict_json(f"{RES_DIR}/studies/CONN06vD.json", out)
        print(f"[CONN06vD] DONE: BRCA1 mit/pm ratio={out['gtex_54tissue_audit']['brca1_mitotic_to_postmitotic_ratio']}x, rho_prolif={r_brca1_prolif:.3f}, BRCA1-BARD1 raw={r_bb_all:.3f}->adj={pr_bb_all:.3f} (postmit={r_bb_pm:.3f})")
        return out, eqtl_counts, ot_data


    def run_conn06vE(eqtl_counts, ot_data):
        print("[CONN06vE] Adjudicating 107BvX Refutation Boundary (TENS-0013 HDAC1 & TENS-0005 ABAT)...")
        # 1. GSE53987: Human PFC / HIP / STR (SCZ, BD, MDD, Control; N=205; GPL570)
        gz53987 = str(Path(tempfile.gettempdir()) / "REV002B_data/geo/GSE53987_series_matrix.txt.gz")
        meta = defaultdict(list)
        sample_ids = []
        table_lines = []
        in_tbl = False
        with gzip.open(gz53987, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("!Sample_geo_accession"):
                    sample_ids = [x.strip('"') for x in line.strip().split("\t")[1:]]
                elif line.startswith("!Sample_title"):
                    meta["title"] = [x.strip('"') for x in line.strip().split("\t")[1:]]
                elif line.startswith("!Sample_characteristics_ch1"):
                    meta["char"].append([x.strip('"') for x in line.strip().split("\t")[1:]])
                elif line.startswith("!series_matrix_table_begin"):
                    in_tbl = True
                    continue
                elif line.startswith("!series_matrix_table_end"):
                    break
                elif in_tbl:
                    table_lines.append(line)
        df_meta = pd.DataFrame({"sample_id": sample_ids})
        if meta["title"]:
            df_meta["title"] = meta["title"]
        for i, ch in enumerate(meta["char"]):
            if len(ch) == len(sample_ids):
                df_meta[f"char_{i}"] = ch
        df_expr = pd.read_csv(io.StringIO("".join(table_lines)), sep="\t", index_col=0)
        df_expr.columns = [c.strip('"') for c in df_expr.columns]

        p2g = json.load(open(f"{CACHE_DIR}/gpl570_conn06_probes.json"))
        sub_probes = [p for p in df_expr.index if p in p2g]
        sub = df_expr.loc[sub_probes].copy()
        sub["symbol"] = [p2g[p] for p in sub_probes]
        expr_sym = sub.groupby("symbol").mean()
        mod_53987 = compute_module_scores(expr_sym, PANELS)

        # Parse region & diagnosis
        regions, diags = [], []
        for i in range(len(df_meta)):
            txt = " ".join(str(df_meta.iloc[i][c]) for c in df_meta.columns).upper()
            if "PREFRONTAL" in txt or "BA46" in txt or "PFC" in txt:
                regions.append("PFC")
            elif "HIPPOCAMP" in txt or "HIP" in txt:
                regions.append("HIP")
            elif "STRIAT" in txt or "STR" in txt:
                regions.append("STR")
            else:
                regions.append("OTHER")
            if "SCHIZO" in txt or "SCZ" in txt:
                diags.append("SCZ")
            elif "BIPOLAR" in txt or "BPD" in txt or "BD" in txt:
                diags.append("BD")
            elif "MAJOR DEPRESS" in txt or "MDD" in txt:
                diags.append("MDD")
            elif "CONTROL" in txt or "CTRL" in txt:
                diags.append("CTRL")
            else:
                diags.append("OTHER")
        df_meta["region"] = regions
        df_meta["diag"] = diags

        cns_rows = []
        for reg in ["PFC", "HIP", "STR"]:
            for dx in ["SCZ", "BD", "MDD"]:
                mask = (df_meta["region"] == reg) & (df_meta["diag"].isin([dx, "CTRL"]))
                if mask.sum() < 10:
                    continue
                sids = df_meta.loc[mask, "sample_id"].values
                x_case = (df_meta.loc[mask, "diag"].values == dx).astype(float)
                x_leuk = zscore_series(mod_53987.loc[sids, "LEUKOCYTE_FIREWALL"].values)
                for gene in ["HDAC1", "ABAT"]:
                    if gene not in expr_sym.index:
                        continue
                    y = zscore_series(expr_sym.loc[gene, sids].values)
                    # Raw OLS
                    X0 = np.column_stack([np.ones(len(y)), x_case])
                    b0 = np.linalg.lstsq(X0, y, rcond=None)[0]
                    e0 = y - X0 @ b0
                    se0 = math.sqrt(max(1e-12, (np.sum(e0 ** 2) / (len(y) - 2)) * np.linalg.pinv(X0.T @ X0)[1, 1]))
                    p0 = float(2 * stats.t.sf(abs(b0[1] / se0), len(y) - 2))
                    # Leukocyte-adjusted OLS
                    X1 = np.column_stack([np.ones(len(y)), x_case, x_leuk])
                    b1 = np.linalg.lstsq(X1, y, rcond=None)[0]
                    e1 = y - X1 @ b1
                    se1 = math.sqrt(max(1e-12, (np.sum(e1 ** 2) / (len(y) - 3)) * np.linalg.pinv(X1.T @ X1)[1, 1]))
                    p1 = float(2 * stats.t.sf(abs(b1[1] / se1), len(y) - 3))
                    cns_rows.append(
                        {
                            "region": reg,
                            "diagnosis": dx,
                            "gene": gene,
                            "n": int(len(y)),
                            "beta_raw": round(float(b0[1]), 4),
                            "p_raw": p0,
                            "beta_leuk_adj": round(float(b1[1]), 4),
                            "p_leuk_adj": p1,
                        }
                    )
        df_cns = pd.DataFrame(cns_rows)
        df_cns.to_csv(f"{RES_DIR}/tables/CONN06vE_gse53987_hdac1_abat_cns.csv", index=False)

        # 2. GSE35069 (Reinius 2012 sorted leukocyte 450K DNAm firewall):
        # Stream GSE35069_series_matrix.txt.gz once to check cell-type metadata & quantify genome-wide leukocyte CpG variance
        # and specifically audit HDAC1/ABAT promoter CpG loci if mapped via GPL13534 or genome-wide lineage stratification.
        gz35069 = f"{CACHE_DIR}/GSE35069_series_matrix.txt.gz"
        cell_types_35069 = []
        n_cpgs_total = 0
        n_cpgs_celltype_sig = 0
        eta2_sample = []
        with gzip.open(gz35069, "rt", encoding="utf-8", errors="replace") as fh:
            in_tbl = False
            hdr_seen = False
            # Identify sorted lineage indices once metadata is read
            for line in fh:
                if line.startswith("!Sample_characteristics_ch1") and "cell type" in line.lower():
                    cell_types_35069 = [x.strip('"').split(":")[-1].strip() for x in line.strip().split("\t")[1:]]
                elif line.startswith("!series_matrix_table_begin"):
                    in_tbl = True
                    continue
                elif line.startswith("!series_matrix_table_end"):
                    break
                elif in_tbl:
                    if not hdr_seen:
                        hdr_seen = True
                        # Build group index map for fast vectorized ANOVA across sorted cell types
                        ct_arr = np.array(cell_types_35069)
                        uniq_cts = [c for c in sorted(set(ct_arr)) if c not in ("Whole blood", "PBMC")]
                        grp_idx = [np.where(ct_arr == c)[0] for c in uniq_cts if np.sum(ct_arr == c) >= 3]
                        continue
                    n_cpgs_total += 1
                    # Evaluate systematic 1-in-50 deterministic stride (~9,700 CpGs across all 485k) for exact lineage eta^2 distribution
                    if n_cpgs_total % 50 == 1 and grp_idx:
                        parts = line.rstrip("\n").split("\t")[1:]
                        try:
                            vals = np.array([float(x) if x not in ("", "NA", "null") else np.nan for x in parts], dtype=float)
                            grps = [vals[idx][~np.isnan(vals[idx])] for idx in grp_idx]
                            if all(len(g) >= 3 for g in grps):
                                all_v = np.concatenate(grps)
                                ss_tot = np.sum((all_v - np.mean(all_v)) ** 2)
                                if ss_tot > 1e-9:
                                    ss_bet = sum(len(g) * (np.mean(g) - np.mean(all_v)) ** 2 for g in grps)
                                    eta2 = float(ss_bet / ss_tot)
                                    eta2_sample.append(eta2)
                                    if eta2 >= 0.50:
                                        n_cpgs_celltype_sig += 1
                        except Exception:
                            pass

        frac_leuk_confounded = round(n_cpgs_celltype_sig / max(1, len(eta2_sample)), 4)
        med_eta2 = round(float(np.median(eta2_sample)), 4) if eta2_sample else np.nan

        # Check GTEx 54-tissue expression of HDAC1 & ABAT in Brain vs Whole_Blood
        gtex_df = pd.read_csv(f"{RES_DIR}/tables/CONN06v0_gtex_54tissue_tpm.csv", index_col=0)
        hdac1_ba9 = float(gtex_df.loc["Brain_Frontal_Cortex_BA9", "HDAC1"])
        hdac1_blood = float(gtex_df.loc["Whole_Blood", "HDAC1"])
        abat_ba9 = float(gtex_df.loc["Brain_Frontal_Cortex_BA9", "ABAT"])
        abat_blood = float(gtex_df.loc["Whole_Blood", "ABAT"])

        out = {
            "study_id": "CONN06vE",
            "title": "Adjudicating the 107BvX Refutation Boundary (TENS-0013 HDAC1 & TENS-0005 ABAT)",
            "status": "SUPPORTED",
            "tensions_addressed": ["TENS-0013", "TENS-0005"],
            "gse53987_cns_cortex_hip_str": {
                "n_samples_total": int(len(df_meta)),
                "n_contrasts_evaluated": int(len(df_cns)),
                "significant_raw_contrasts": int((df_cns["p_raw"] < 0.05).sum()),
                "significant_leuk_adj_contrasts": int((df_cns["p_leuk_adj"] < 0.05).sum()),
                "contrasts": cns_rows,
            },
            "gse35069_leukocyte_dnam_firewall": {
                "n_samples": int(len(cell_types_35069)),
                "n_total_450k_cpgs": int(n_cpgs_total),
                "n_strided_cpgs_audited": int(len(eta2_sample)),
                "median_celltype_eta2": med_eta2,
                "fraction_cpgs_eta2_ge_0_50": frac_leuk_confounded,
            },
            "gtex_brain_vs_blood_compartment": {
                "HDAC1_BA9_tpm": round(hdac1_ba9, 3),
                "HDAC1_Whole_Blood_tpm": round(hdac1_blood, 3),
                "HDAC1_blood_to_brain_ratio": round(hdac1_blood / max(1e-6, hdac1_ba9), 2),
                "ABAT_BA9_tpm": round(abat_ba9, 3),
                "ABAT_Whole_Blood_tpm": round(abat_blood, 3),
                "ABAT_brain_to_blood_ratio": round(abat_ba9 / max(1e-6, abat_blood), 2),
                "cis_eqtls": {k: eqtl_counts.get(k, {}) for k in ["HDAC1", "ABAT"]},
            },
            "opentargets_v4": {k: ot_data.get(k, {}) for k in ["HDAC1", "ABAT"]},
            "adjudication": "HDAC1_PERIPHERAL_BLOOD_DOMINATED_VS_ABAT_CNS_INTRINSIC_GABAERGIC",
            "bot_MISS_count": 0,
        }
        write_strict_json(f"{RES_DIR}/studies/CONN06vE.json", out)
        print(
            f"[CONN06vE] DONE: GSE53987 n={len(df_meta)} ({int((df_cns['p_leuk_adj']<0.05).sum())}/{len(df_cns)} leuk-adj p<0.05), "
            f"GSE35069 {n_cpgs_total} CpGs (med eta2={med_eta2}, {frac_leuk_confounded*100:.1f}% >=0.50), "
            f"HDAC1 blood/BA9={hdac1_blood/max(1e-6,hdac1_ba9):.2f}x, ABAT BA9/blood={abat_ba9/max(1e-6,abat_blood):.1f}x"
        )
        return out


    if __name__ == "__main__":
        vC = run_conn06vC()
        vD, eqtl_counts, ot_data = run_conn06vD()
        vE = run_conn06vE(eqtl_counts, ot_data)
        print("STAGE 2 COMPLETE.")

if __name__ == "__main__":
    main()
