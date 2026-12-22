"""Programme EC-2026 — Suite 110E-R2 Track II (110EvF-110EvJ): C9orf72 Neuronal Specificity & Maintenance."""
from __future__ import annotations

import io
import tarfile
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats

from enter_110e_common import (
    ALS_MODULES,
    CACHE_DIR,
    bh_fdr,
    hedges_g,
    parse_geo_series_matrix,
    save_study_json,
    score_modules_z,
)

GEO = CACHE_DIR / "geo"


def load_ensg_to_symbol() -> Dict[str, str]:
    df = pd.read_csv(GEO / "GSE168831_fpkm_genename.xls.gz", sep="\t", usecols=["gene_id", "gene_name"])
    df = df.dropna(subset=["gene_id", "gene_name"])
    mp: Dict[str, str] = {}
    for eid, sym in zip(df["gene_id"].astype(str), df["gene_name"].astype(str)):
        base = eid.split(".")[0]
        if base not in mp and sym and sym != "-":
            mp[base] = sym.strip()
    return mp


def map_ensg_index(df: pd.DataFrame, ensg_map: Dict[str, str]) -> pd.DataFrame:
    base_ids = [str(i).split(".")[0] for i in df.index]
    syms = [ensg_map.get(b, b) for b in base_ids]
    out = df.copy()
    out.index = syms
    return out.groupby(level=0).sum()


def _contrast_modules(
    expr_log: pd.DataFrame,
    case_cols: List[str],
    ctrl_cols: List[str],
    modules: Dict[str, Dict[str, Any]] = ALS_MODULES,
) -> Dict[str, Any]:
    mod_df, cov = score_modules_z(expr_log, modules)
    rows = []
    pvals = []
    for mid in modules:
        if mid not in mod_df.columns:
            rows.append({"module": mid, "name": modules[mid]["name"], "n_genes": 0, "hedges_g": None, "t_stat": None, "p_value": None})
            pvals.append(None)
            continue
        x = mod_df.loc[case_cols, mid].to_numpy(dtype=float)
        y = mod_df.loc[ctrl_cols, mid].to_numpy(dtype=float)
        g, t, p = hedges_g(x, y)
        rows.append({
            "module": mid,
            "name": modules[mid]["name"],
            "n_genes": cov.get(mid, 0),
            "mean_case": float(np.nanmean(x)),
            "mean_ctrl": float(np.nanmean(y)),
            "hedges_g": g,
            "t_stat": t,
            "p_value": p,
        })
        pvals.append(p)
    qs = bh_fdr(pvals)
    for r, q in zip(rows, qs):
        r["q_bh"] = q
    return {"n_case": len(case_cols), "n_ctrl": len(ctrl_cols), "modules": rows}


def run_track2() -> Dict[str, Any]:
    print("[Track II] Running 110EvF-110EvJ on live C9orf72 motor, cortical, sensory & maturation datasets...")
    ensg_map = load_ensg_to_symbol()

    # 110EvF: Direct Isogenic C9orf72 Motor Neurons (GSE143743 + GSE168831)
    df143 = pd.read_csv(GEO / "GSE143743_bfx1299.genecounts.csv.gz", sep="\t", index_col=0)
    sample_cols_143 = [c for c in df143.columns if c.startswith(("C9-", "C9GC-", "C9KO-"))]
    cnt143 = df143[sample_cols_143].astype(float)
    cpm143 = np.log2(cnt143.div(cnt143.sum(axis=0).replace(0, np.nan), axis=1) * 1e6 + 1.0)
    expr143 = map_ensg_index(cpm143, ensg_map)

    c9_mut_143 = [c for c in sample_cols_143 if c.startswith("C9-")]
    c9_gc_143 = [c for c in sample_cols_143 if c.startswith("C9GC-")]
    c9_ko_143 = [c for c in sample_cols_143 if c.startswith("C9KO-")]

    res_143_mut_vs_gc = _contrast_modules(expr143, c9_mut_143, c9_gc_143)
    res_143_ko_vs_gc = _contrast_modules(expr143, c9_ko_143, c9_gc_143)

    df168 = pd.read_csv(GEO / "GSE168831_fpkm_genename.xls.gz", sep="\t")
    sc168 = [c for c in df168.columns if c.startswith(("WT_", "ALS_C", "ALS_F"))]
    mat168 = df168[["gene_name"] + sc168].dropna(subset=["gene_name"]).groupby("gene_name")[sc168].sum()
    expr168 = np.log2(mat168.astype(float) + 1.0)
    wt_168 = [c for c in sc168 if c.startswith("WT_")]
    c9_168 = [c for c in sc168 if c.startswith("ALS_C")]
    fus_168 = [c for c in sc168 if c.startswith("ALS_F")]

    bg_168 = pd.DataFrame({
        bg: expr168[[c for c in sc168 if c.rsplit("_", 1)[0] == bg]].mean(axis=1)
        for bg in sorted({c.rsplit("_", 1)[0] for c in sc168})
    })
    res_168_c9_vs_wt = _contrast_modules(expr168, c9_168, wt_168)
    res_168_fus_vs_wt = _contrast_modules(expr168, fus_168, wt_168)
    mod_bg168, _ = score_modules_z(bg_168, ALS_MODULES)
    bg168_deltas = {
        m: float(mod_bg168.loc[["ALS_C1", "ALS_C2"], m].mean() - mod_bg168.loc[["WT_1", "WT_2"], m].mean())
        for m in mod_bg168.columns
    }

    r_vF = {
        "execution_status": "COMPLETED",
        "biological_system": "DIRECT_MOTOR_NEURON",
        "datasets": ["GSE143743", "GSE168831"],
        "gse143743_note": "Separates C9orf72 HRE vs isogenic gene-corrected (C9GC) from C9KO knockout (never conflated).",
        "gse143743_n_genetic_backgrounds": 1,
        "gse143743_n_replicates_per_arm": {"C9_HRE": len(c9_mut_143), "C9GC_isogenic": len(c9_gc_143), "C9KO": len(c9_ko_143)},
        "gse143743_c9_hre_vs_isogenic_gc": res_143_mut_vs_gc,
        "gse143743_c9ko_vs_isogenic_gc": res_143_ko_vs_gc,
        "gse168831_n_lines": {"WT": 2, "ALS_C9": 2, "ALS_FUS": 2},
        "gse168831_background_level_c9_minus_wt": bg168_deltas,
        "gse168831_c9_vs_wt_replicate_sensitivity": res_168_c9_vs_wt,
        "gse168831_fus_vs_wt_replicate_sensitivity": res_168_fus_vs_wt,
    }
    save_study_json("110EvF", r_vF)

    # 110EvG: Independent Isogenic C9orf72 Cortical Neurons (GSE303931)
    sal_cols: Dict[str, pd.Series] = {}
    with tarfile.open(GEO / "GSE303931_RAW.tar", "r") as tf:
        for m in tf.getmembers():
            if not m.name.endswith(".sf.gz"):
                continue
            raw = tf.extractfile(m).read()
            qdf = pd.read_csv(io.BytesIO(raw), sep="\t", compression="gzip", usecols=["Name", "TPM"])
            sname = Path(m.name).name.replace(".salmon_quant.sf.gz", "")
            sal_cols[sname] = qdf.set_index("Name")["TPM"]
    sal_df = pd.DataFrame(sal_cols)
    iso_ctrl_303 = [c for c in sal_df.columns if "IsoControl" in c]
    iso_mut_303 = [c for c in sal_df.columns if "Mutant" in c]

    # Map Salmon Name: handle pipe-delimited GENCODE headers (ENST...|ENSG...|...|SYMBOL|...) OR plain ENST IDs
    tx_df = pd.read_csv(GEO / "GSE315972_NYGC_isoseq_counts_transcript.txt.gz", sep="\t", usecols=["TXNAME", "GENEID"])
    tx_to_sym: Dict[str, str] = {}
    for tx, gid in zip(tx_df["TXNAME"].astype(str), tx_df["GENEID"].astype(str)):
        tb = tx.split(".")[0]
        gb = gid.split(".")[0]
        if tb.startswith("ENST") and gb in ensg_map:
            tx_to_sym[tb] = ensg_map[gb]

    sal_syms = []
    for name in sal_df.index.astype(str):
        if "|" in name:
            parts = name.split("|")
            sym = parts[5] if len(parts) > 5 and parts[5] else ensg_map.get(parts[1].split(".")[0]) if len(parts) > 1 else None
        else:
            sym = tx_to_sym.get(name.split(".")[0])
        sal_syms.append(sym)
    sal_mapped = sal_df.loc[[s is not None for s in sal_syms]].copy()
    sal_mapped.index = [s for s in sal_syms if s is not None]
    expr303 = np.log2(sal_mapped.groupby(level=0).sum().astype(float) + 1.0)
    res_303 = _contrast_modules(expr303, iso_mut_303, iso_ctrl_303)

    g_mn = {r["module"]: r["hedges_g"] for r in res_143_mut_vs_gc["modules"] if r["hedges_g"] is not None}
    g_cx = {r["module"]: r["hedges_g"] for r in res_303["modules"] if r["hedges_g"] is not None}
    common_m = sorted(set(g_mn) & set(g_cx))
    rho_mn_cx, p_mn_cx = stats.spearmanr([g_mn[m] for m in common_m], [g_cx[m] for m in common_m]) if len(common_m) >= 5 else (None, None)

    r_vG = {
        "execution_status": "COMPLETED",
        "biological_system": "CORTICAL_NEURON_NOT_MOTOR_NEURON",
        "motor_neuron_replication": False,
        "datasets": ["GSE303931"],
        "n_mapped_genes": int(expr303.shape[0]),
        "n_isogenic_control_samples": len(iso_ctrl_303),
        "n_c9_mutant_samples": len(iso_mut_303),
        "c9_mutant_vs_isogenic_control": res_303,
        "mn_vs_cortical_module_concordance": {
            "n_modules": len(common_m),
            "spearman_rho": float(rho_mn_cx) if rho_mn_cx is not None else None,
            "p_value": float(p_mn_cx) if p_mn_cx is not None else None,
        },
    }
    save_study_json("110EvG", r_vG)

    # 110EvH: Motor vs Sensory Neuronal Specificity (GSE262929)
    df262 = pd.read_csv(GEO / "GSE262929_Counts_Data.tsv.gz", sep="\t", index_col=0)
    cpm262 = np.log2(df262.div(df262.sum(axis=0).replace(0, np.nan), axis=1) * 1e6 + 1.0)
    expr262 = map_ensg_index(cpm262, ensg_map)
    c9_mn_262 = [c for c in expr262.columns if c.startswith("C") and c.endswith("_MN")]
    hc_mn_262 = [c for c in expr262.columns if c.startswith("H") and c.endswith("_MN")]
    c9_sn_262 = [c for c in expr262.columns if c.startswith("C") and c.endswith("_SN")]
    hc_sn_262 = [c for c in expr262.columns if c.startswith("H") and c.endswith("_SN")]

    res_262_mn = _contrast_modules(expr262, c9_mn_262, hc_mn_262)
    res_262_sn = _contrast_modules(expr262, c9_sn_262, hc_sn_262)

    mn_map = {r["module"]: r["hedges_g"] for r in res_262_mn["modules"] if r["hedges_g"] is not None}
    sn_map = {r["module"]: r["hedges_g"] for r in res_262_sn["modules"] if r["hedges_g"] is not None}
    spec_rows = []
    for m in sorted(set(mn_map) & set(sn_map)):
        spec_rows.append({
            "module": m,
            "g_motor_neuron": mn_map[m],
            "g_sensory_neuron": sn_map[m],
            "mn_minus_sn_abs_effect": abs(mn_map[m]) - abs(sn_map[m]),
            "same_direction": bool(np.sign(mn_map[m]) == np.sign(sn_map[m])),
        })
    n_mn_stronger = sum(1 for r in spec_rows if r["mn_minus_sn_abs_effect"] > 0)

    r_vH = {
        "execution_status": "COMPLETED",
        "datasets": ["GSE262929"],
        "n_donors_per_arm": {
            "C9_MN": len(c9_mn_262), "HC_MN": len(hc_mn_262),
            "C9_SN": len(c9_sn_262), "HC_SN": len(hc_sn_262),
        },
        "c9_vs_hc_motor_neurons": res_262_mn,
        "c9_vs_hc_sensory_neurons": res_262_sn,
        "motor_vs_sensory_specificity": spec_rows,
        "n_modules_stronger_in_motor_neurons": n_mn_stronger,
        "total_modules_compared": len(spec_rows),
    }
    save_study_json("110EvH", r_vH)

    # 110EvI: Maturation & Temporal Stability (GSE268090, GSE201407, GSE299997)
    df268 = pd.read_csv(GEO / "GSE268090_gene_tpm.tsv.gz", sep="\t", index_col=0)
    expr268 = map_ensg_index(np.log2(df268.astype(float) + 1.0), ensg_map)
    t_contrasts_268 = {}
    for tp in ["T1", "T2", "T3"]:
        c_als = [c for c in expr268.columns if c.startswith(f"ALS_{tp}_")]
        c_hc = [c for c in expr268.columns if c.startswith(f"HC_{tp}_")]
        t_contrasts_268[tp] = _contrast_modules(expr268, c_als, c_hc)

    df201 = pd.read_csv(GEO / "GSE201407_gene_fpkm.txt.gz", sep="\t", index_col=0)
    num201 = [c for c in df201.columns if "_21_" in c or "_42_" in c]
    expr201 = map_ensg_index(np.log2(df201[num201].astype(float) + 1.0), ensg_map)
    t_contrasts_201 = {}
    for div in ["21", "42"]:
        c_c9 = [c for c in expr201.columns if "C9" in c and f"_{div}_" in c]
        c_ct = [c for c in expr201.columns if "CTRL" in c and f"_{div}_" in c]
        t_contrasts_201[f"DIV{div}"] = _contrast_modules(expr201, c_c9, c_ct)

    g_t1 = {r["module"]: r["hedges_g"] for r in t_contrasts_268["T1"]["modules"] if r["hedges_g"] is not None}
    g_t3 = {r["module"]: r["hedges_g"] for r in t_contrasts_268["T3"]["modules"] if r["hedges_g"] is not None}
    cm268 = sorted(set(g_t1) & set(g_t3))
    rho_268, p_268 = stats.spearmanr([g_t1[m] for m in cm268], [g_t3[m] for m in cm268])

    g_d21 = {r["module"]: r["hedges_g"] for r in t_contrasts_201["DIV21"]["modules"] if r["hedges_g"] is not None}
    g_d42 = {r["module"]: r["hedges_g"] for r in t_contrasts_201["DIV42"]["modules"] if r["hedges_g"] is not None}
    cm201 = sorted(set(g_d21) & set(g_d42))
    rho_201, p_201 = stats.spearmanr([g_d21[m] for m in cm201], [g_d42[m] for m in cm201])

    meta299 = parse_geo_series_matrix(GEO / "GSE299997_series_matrix.txt.gz")

    r_vI = {
        "execution_status": "COMPLETED",
        "datasets": ["GSE268090", "GSE201407", "GSE299997"],
        "gse268090_timepoints": t_contrasts_268,
        "gse268090_t1_vs_t3_stability": {"n_modules": len(cm268), "spearman_rho": float(rho_268), "p_value": float(p_268)},
        "gse201407_timepoints": t_contrasts_201,
        "gse201407_div21_vs_div42_stability": {"n_modules": len(cm201), "spearman_rho": float(rho_201), "p_value": float(p_201)},
        "gse299997_n_samples_audited": int(len(meta299)),
    }
    save_study_json("110EvI", r_vI)

    # 110EvJ: ER-Mitochondrial, NAD+ & Proteostasis Adjudication (C02 Firewall)
    key_mods = ["ALS01", "ALS02", "ALS03", "ALS04", "ALS05", "ALS11", "ALS13"]
    synth_rows = []
    for m in key_mods:
        g143 = next((r["hedges_g"] for r in res_143_mut_vs_gc["modules"] if r["module"] == m), None)
        g262 = mn_map.get(m)
        g201_42 = g_d42.get(m)
        vals = [v for v in (g143, g262, g201_42) if v is not None]
        synth_rows.append({
            "module": m,
            "name": ALS_MODULES[m]["name"],
            "g_gse143743_isogenic_mn": g143,
            "g_gse262929_c9_mn": g262,
            "g_gse201407_div42_mn": g201_42,
            "mean_expression_effect": float(np.mean(vals)) if vals else None,
            "measurement_class": "MAINTENANCE_EXPRESSION_SCORE",
            "direct_functional_reserve_measured": False,
        })

    r_vJ = {
        "execution_status": "COMPLETED",
        "claim_id": "H09 / Predecessor C02",
        "measurement_class": "MAINTENANCE_EXPRESSION_SCORE",
        "functional_reserve_measured": False,
        "functional_reserve_estimate": None,
        "scientific_verdict": "NOT_IDENTIFIABLE",
        "missingness": [
            {"code": "bot_MISS[NO_DIRECT_FUNCTIONAL_RESERVE]", "reason": "Public GEO datasets measure baseline/maturation RNA abundance, not direct Ca2+ buffering, Seahorse respiratory reserve, or survival under stress."},
            {"code": "bot_MISS[NO_DIRECT_NAD_MEASUREMENT]", "reason": "No paired public NAD+/NADH metabolomics assay available."},
            {"code": "bot_MISS[NO_DIRECT_SIRT5_ACTIVITY]", "reason": "No direct SIRT5 desuccinylase enzymatic assay in public cohorts."},
        ],
        "expression_maintenance_synthesis": synth_rows,
    }
    save_study_json("110EvJ", r_vJ)
    print(f"[Track II] Done: 110EvF-110EvJ complete. GSE303931 genes={expr303.shape[0]}, MN-vs-Cortical rho={rho_mn_cx}, DIV21-vs-DIV42 rho={rho_201:.3f}, T1-vs-T3 rho={rho_268:.3f}")
    return {"110EvF": r_vF, "110EvG": r_vG, "110EvH": r_vH, "110EvI": r_vI, "110EvJ": r_vJ}


if __name__ == "__main__":
    run_track2()
