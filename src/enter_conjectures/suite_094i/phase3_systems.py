"""Phase 3 Bioenergetics, Longitudinal Reversal, Cell-Type Attenuation, Pharmacovigilance & Governance: 094IvH-094IvL."""
from __future__ import annotations

import pathlib
import urllib.parse
import xml.etree.ElementTree as ET
import zipfile
from typing import Any, Dict, List, Optional

import numpy as np
import pandas as pd
from scipy import stats

from .geo_parser import (
    load_gse64813,
    load_gse81761_meta_and_expr,
    load_gse97356,
    parse_series_matrix_meta,
)
from .governance import (
    bot_miss,
    http_get_json,
    load_gmt,
    utc_now_iso,
)
from .stats_core import (
    bh_fdr,
    effective_rank,
    grade_two_axis,
    leakage_free_cv_and_transport,
    ledoit_wolf_coordination,
    score_modules_z,
    signed_reversal_score,
)


def _load_mitocarta_genes(cache_dir: pathlib.Path) -> Dict[str, List[str]]:
    p = cache_dir / "Human.MitoPathways3.0.gmx"
    if not p.exists():
        return {}
    df = pd.read_csv(p, sep="\t", dtype=str)
    out: Dict[str, List[str]] = {}
    for col in df.columns:
        genes = [g.strip() for g in df[col].iloc[1:].dropna().tolist() if g.strip()]
        if len(genes) >= 5:
            out[col.strip()] = genes
    return out


def _load_genage_genes(cache_dir: pathlib.Path) -> List[str]:
    p = cache_dir / "human_genes.zip"
    if not p.exists():
        return []
    with zipfile.ZipFile(p, "r") as zf:
        csv_name = next((n for n in zf.namelist() if n.endswith(".csv")), None)
        if not csv_name:
            return []
        with zf.open(csv_name) as f:
            df = pd.read_csv(f)
            col = next((c for c in df.columns if "symbol" in c.lower()), df.columns[1])
            return sorted(set(df[col].dropna().astype(str).str.strip().tolist()))


def run_094IvH(
    cache_dir: pathlib.Path,
    config_dir: pathlib.Path,
) -> Dict[str, Any]:
    """094IvH: Bioenergetics, MitoCarta 3.0, GenAge Maintenance Modules (M01-M12), OXPHOS-Adjusted MitoRNA & Ledoit-Wolf Coordination."""
    maint_12 = load_gmt(config_dir / "maintenance_modules_12.gmt")
    mito_pathways = _load_mitocarta_genes(cache_dir)
    genage_genes = _load_genage_genes(cache_dir)

    oxphos_genes = mito_pathways.get("OXPHOS", maint_12.get("M01_OXPHOS_COMPLEXES", []))
    all_mito_genes = sorted(set(g for gl in mito_pathways.values() for g in gl))

    expr_97, meta_97 = load_gse97356(cache_dir)
    sub_97 = meta_97[meta_97["ptsd_status"].isin(["Current", "Never"])].copy()
    is_case_97 = (sub_97["ptsd_status"] == "Current").to_numpy()
    expr_97_sub = expr_97[sub_97.index.tolist()]

    ext_modules = dict(maint_12)
    if genage_genes:
        ext_modules["GENAGE_HUMAN_LONGEVITY"] = genage_genes
    if oxphos_genes:
        ext_modules["MITOCARTA3_OXPHOS"] = oxphos_genes
    if all_mito_genes:
        ext_modules["MITOCARTA3_ALL_MITO"] = all_mito_genes

    sc_97, cov_97 = score_modules_z(expr_97_sub, ext_modules, min_genes=3)

    rows_97 = []
    case_cols_97 = sub_97.index[is_case_97].tolist()
    ctrl_cols_97 = sub_97.index[~is_case_97].tolist()
    for mod, genes in ext_modules.items():
        if mod not in sc_97.index:
            continue
        x = sc_97.loc[mod].to_numpy(dtype=np.float64)
        x1, x0 = x[is_case_97], x[~is_case_97]
        t_stat, p_val = stats.ttest_ind(x1, x0, equal_var=False)

        present = [g for g in genes if g in expr_97_sub.index][:40]
        c_case = ledoit_wolf_coordination(expr_97_sub.loc[present, case_cols_97]) if len(present) >= 4 else float("nan")
        c_ctrl = ledoit_wolf_coordination(expr_97_sub.loc[present, ctrl_cols_97]) if len(present) >= 4 else float("nan")
        delta_c = float(c_case - c_ctrl) if np.isfinite(c_case) and np.isfinite(c_ctrl) else None

        rows_97.append({
            "module": mod,
            "n_genes_covered": cov_97.get(mod, 0),
            "diff_case_vs_ctrl": float(x1.mean() - x0.mean()),
            "t_stat": float(t_stat),
            "p_val": float(p_val),
            "lw_coord_case": float(c_case) if np.isfinite(c_case) else None,
            "lw_coord_ctrl": float(c_ctrl) if np.isfinite(c_ctrl) else None,
            "delta_lw_coord": delta_c,
        })
    df_97 = pd.DataFrame(rows_97)
    df_97["q_bh"] = bh_fdr(df_97["p_val"].to_numpy())

    mt_genes = [g for g in expr_97_sub.index if str(g).startswith("MT-")]
    oxphos_adj_res: Dict[str, Any] = {}
    if len(mt_genes) >= 3 and "MITOCARTA3_OXPHOS" in sc_97.index:
        mt_score = expr_97_sub.loc[mt_genes].mean(axis=0).to_numpy(dtype=np.float64)
        ox_score = sc_97.loc["MITOCARTA3_OXPHOS"].to_numpy(dtype=np.float64)
        slope, intercept = np.polyfit(ox_score, mt_score, 1)
        resid = mt_score - (slope * ox_score + intercept)
        _, p_raw = stats.ttest_ind(mt_score[is_case_97], mt_score[~is_case_97], equal_var=False)
        _, p_adj = stats.ttest_ind(resid[is_case_97], resid[~is_case_97], equal_var=False)
        oxphos_adj_res = {
            "n_mt_transcripts": len(mt_genes),
            "raw_mt_diff": float(mt_score[is_case_97].mean() - mt_score[~is_case_97].mean()),
            "raw_mt_p": float(p_raw),
            "oxphos_adjusted_resid_diff": float(resid[is_case_97].mean() - resid[~is_case_97].mean()),
            "oxphos_adjusted_resid_p": float(p_adj),
        }
    else:
        oxphos_adj_res = {"n_mt_transcripts": len(mt_genes), "status": "NO_MT_PREFIX_GENES_IN_COUNT_MATRIX"}

    # Replicate in GSE64813 Post-deployment
    expr_64, meta_64 = load_gse64813(cache_dir)
    post_64 = meta_64[meta_64["is_post"] == 1]
    sc_64, _ = score_modules_z(expr_64[post_64.index.tolist()], ext_modules, min_genes=3)
    case_64 = (post_64["is_case"] == 1).to_numpy()
    rep_rows = []
    for mod in sc_64.index:
        x = sc_64.loc[mod].to_numpy(dtype=np.float64)
        _, p_s = stats.ttest_ind(x[case_64], x[~case_64], equal_var=False)
        rep_rows.append({"module": mod, "gse64813_diff": float(x[case_64].mean() - x[~case_64].mean()), "gse64813_p": float(p_s)})
    rep_df = pd.DataFrame(rep_rows)
    merged = df_97.merge(rep_df, on="module", how="left")
    merged["direction_concordant"] = np.sign(merged["diff_case_vs_ctrl"]) == np.sign(merged["gse64813_diff"])

    n_fdr = int((merged["q_bh"] < 0.05).sum())
    n_conc = int(merged["direction_concordant"].sum())

    grade = grade_two_axis(
        "S1_GOLD",
        "A" if n_fdr > 0 else "B",
        f"Live MitoCarta 3.0 ({len(mito_pathways)} pathways), GenAge ({len(genage_genes)} genes), and M01-M12 maintenance module + Ledoit-Wolf coordination audit across GSE97356 and GSE64813 ({n_fdr} FDR<0.05 in GSE97356, {n_conc}/{len(merged)} directionally concordant in GSE64813).",
    )
    return {
        "study_id": "094IvH",
        "title": "Mitochondrial Bioenergetics, GenAge Longevity & Ledoit-Wolf Network Coordination",
        "timestamp_utc": utc_now_iso(),
        "references_loaded": {
            "mitocarta3_pathways": len(mito_pathways),
            "mitocarta3_unique_genes": len(all_mito_genes),
            "genage_human_genes": len(genage_genes),
        },
        "oxphos_adjusted_mitorna": oxphos_adj_res,
        "summary_counts": {
            "modules_tested": int(len(merged)),
            "gse97356_fdr05": n_fdr,
            "direction_concordant_with_gse64813": n_conc,
        },
        "module_results": merged.sort_values("p_val").to_dict(orient="records"),
        "grade": grade,
    }


def run_094IvI(
    cache_dir: pathlib.Path,
    config_dir: pathlib.Path,
) -> Dict[str, Any]:
    """094IvI: Longitudinal Trauma Trajectory (GSE64813 Paired Pre->Post) & Signed Reversal Audit (GSE81761 Improved vs Not Improved)."""
    modules_24 = load_gmt(config_dir / "modules_094I_24.gmt")

    expr_64, meta_64 = load_gse64813(cache_dir)
    scores_64, _ = score_modules_z(expr_64, modules_24, min_genes=3)

    pre_map = {r["donor_id"]: idx for idx, r in meta_64[meta_64["is_post"] == 0].iterrows()}
    post_map = {r["donor_id"]: idx for idx, r in meta_64[meta_64["is_post"] == 1].iterrows()}
    paired_ids = sorted(set(pre_map.keys()) & set(post_map.keys()))

    traj_rows = []
    for mod in scores_64.index:
        deltas_case, deltas_ctrl = [], []
        for did in paired_ids:
            c_pre, c_post = pre_map[did], post_map[did]
            delta = float(scores_64.loc[mod, c_post] - scores_64.loc[mod, c_pre])
            if int(meta_64.loc[c_post, "is_case"]) == 1:
                deltas_case.append(delta)
            else:
                deltas_ctrl.append(delta)
        arr_c, arr_n = np.array(deltas_case), np.array(deltas_ctrl)
        _, p_diff = stats.ttest_ind(arr_c, arr_n, equal_var=False) if len(arr_c) >= 3 and len(arr_n) >= 3 else (np.nan, np.nan)
        traj_rows.append({
            "module": mod,
            "ptsd_pre_to_post_delta": float(arr_c.mean()) if len(arr_c) else None,
            "ctrl_pre_to_post_delta": float(arr_n.mean()) if len(arr_n) else None,
            "diff_in_diff_ptsd_vs_ctrl": float(arr_c.mean() - arr_n.mean()) if len(arr_c) and len(arr_n) else None,
            "p_diff_in_diff": float(p_diff) if np.isfinite(p_diff) else None,
        })
    traj_df = pd.DataFrame(traj_rows)
    traj_df["q_bh"] = bh_fdr([x if x is not None else np.nan for x in traj_df["p_diff_in_diff"]])

    # GSE81761 Longitudinal Improved vs Not Improved
    expr_81, meta_81 = load_gse81761_meta_and_expr(cache_dir)
    gse81761_summary: Dict[str, Any] = {}
    if not expr_81.empty:
        var_probes = expr_81.var(axis=1).nlargest(500).index
        e_sub = expr_81.loc[var_probes]

        bl_ptsd = meta_81[(meta_81["is_followup"] == 0) & (meta_81["is_ptsd"] == 1)].index.tolist()
        bl_ctrl = meta_81[(meta_81["is_followup"] == 0) & (meta_81["is_ptsd"] == 0)].index.tolist()
        imp_bl = meta_81[(meta_81["is_followup"] == 0) & (meta_81["is_improved"])].index.tolist()
        imp_fu = meta_81[(meta_81["is_followup"] == 1) & (meta_81["is_improved"])].index.tolist()
        not_mask = meta_81["ptsd_subgroup"].str.contains("Not Improved", case=False, na=False)
        not_bl = meta_81[(meta_81["is_followup"] == 0) & not_mask].index.tolist()
        not_fu = meta_81[(meta_81["is_followup"] == 1) & not_mask].index.tolist()

        if len(bl_ptsd) >= 5 and len(bl_ctrl) >= 5 and len(imp_bl) >= 3 and len(imp_fu) >= 3:
            d_vec = (e_sub[bl_ptsd].mean(axis=1) - e_sub[bl_ctrl].mean(axis=1)).to_numpy()
            t_imp = (e_sub[imp_fu].mean(axis=1) - e_sub[imp_bl].mean(axis=1)).to_numpy()
            t_not = (e_sub[not_fu].mean(axis=1) - e_sub[not_bl].mean(axis=1)).to_numpy() if len(not_bl) >= 3 and len(not_fu) >= 3 else np.zeros_like(t_imp)
            r_imp = signed_reversal_score(d_vec, t_imp)
            r_not = signed_reversal_score(d_vec, t_not) if len(not_bl) >= 3 and len(not_fu) >= 3 else bot_miss("INSUFFICIENT_INDEPENDENT_DONORS")
            gse81761_summary = {
                "n_probes_evaluated": int(len(var_probes)),
                "n_baseline_ptsd": len(bl_ptsd),
                "n_baseline_no_ptsd": len(bl_ctrl),
                "n_improved_bl_fu": [len(imp_bl), len(imp_fu)],
                "n_not_improved_bl_fu": [len(not_bl), len(not_fu)],
                "signed_reversal_R_improved": r_imp,
                "signed_reversal_R_not_improved": r_not,
                "interpretation": "Positive R_m indicates movement opposite to baseline PTSD disease vector (molecular normalization).",
            }

    grade = grade_two_axis(
        "S1_GOLD",
        "B",
        f"Live paired Pre->Post deployment trajectory audit in GSE64813 ({len(paired_ids)} paired donors) plus GSE81761 longitudinal signed reversal R_m comparing PTSD Improved vs PTSD Not Improved after harmonizing Follow-Up/Follow Up timepoint labels.",
    )
    return {
        "study_id": "094IvI",
        "title": "Longitudinal Trauma Trajectories (GSE64813) & Symptom-Recovery Signed Reversal (GSE81761)",
        "timestamp_utc": utc_now_iso(),
        "gse64813_paired_donors": len(paired_ids),
        "gse64813_diff_in_diff_nominal05": int((traj_df["p_diff_in_diff"].fillna(1.0) < 0.05).sum()),
        "gse64813_diff_in_diff_fdr05": int((traj_df["q_bh"].fillna(1.0) < 0.05).sum()),
        "gse64813_trajectory_results": traj_df.sort_values("p_diff_in_diff", na_position="last").to_dict(orient="records"),
        "gse81761_reversal_audit": gse81761_summary,
        "grade": grade,
    }


def run_094IvJ(
    cache_dir: pathlib.Path,
    config_dir: pathlib.Path,
    enable_stage2: bool = False,
) -> Dict[str, Any]:
    """094IvJ: Cell-Type Attenuation (M0->M4 Deconvolution Proxy in GSE97356) & GSE313257 snRNA-seq Metadata Audit."""
    sm_313 = cache_dir / "GSE313257_series_matrix.txt.gz"
    gse313_audit: Dict[str, Any] = {}
    if sm_313.exists():
        m313 = parse_series_matrix_meta(sm_313)
        gse313_audit = {
            "n_donors": int(len(m313)),
            "titles": m313["title"].tolist(),
            "stage2_seurat_rds": "GSE313257_Combination1.Seuratobject-PTSD.rds (2.3 GB)",
            "status": bot_miss("STAGE2_HEAVY_ARCHIVE_DEFERRED"),
            "power_ceiling": "n=6 independent donors (3 PTSD, 3 Control); capped at exploratory Grade C/N even in Stage-2.",
        }

    expr_97, meta_97 = load_gse97356(cache_dir)
    sub_97 = meta_97[meta_97["ptsd_status"].isin(["Current", "Never"])].copy()
    y = (sub_97["ptsd_status"] == "Current").astype(float).to_numpy()
    e97 = expr_97[sub_97.index.tolist()]

    cell_markers = {
        "NEUTROPHIL": ["CSF3R", "FCGR3B", "S100A8", "S100A9", "CXCR2"],
        "MONOCYTE": ["CD14", "LYZ", "VCAN", "FCN1", "MS4A7"],
        "T_CELL": ["CD3D", "CD3E", "CD2", "TRAC", "IL7R"],
        "B_CELL": ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1"],
        "NK_CELL": ["GNLY", "NKG7", "KLRD1", "PRF1", "GZMB"],
    }
    cell_scores, _ = score_modules_z(e97, cell_markers, min_genes=2)
    modules_24 = load_gmt(config_dir / "modules_094I_24.gmt")
    mod_scores, _ = score_modules_z(e97, modules_24, min_genes=3)

    X_cell = cell_scores.T.to_numpy(dtype=np.float64)
    attenuation_rows = []
    for mod in mod_scores.index:
        s_vec = mod_scores.loc[mod].to_numpy(dtype=np.float64)
        b0, *_ = np.linalg.lstsq(np.column_stack([np.ones(len(y)), y]), s_vec, rcond=None)
        b4, *_ = np.linalg.lstsq(np.column_stack([np.ones(len(y)), y, X_cell]), s_vec, rcond=None)
        beta_m0, beta_m4 = float(b0[1]), float(b4[1])
        atten_pct = float((1.0 - abs(beta_m4) / abs(beta_m0)) * 100.0) if abs(beta_m0) > 1e-6 else 0.0
        attenuation_rows.append({
            "module": mod,
            "beta_M0_unadjusted": beta_m0,
            "beta_M4_cell_adjusted": beta_m4,
            "attenuation_pct": atten_pct,
            "sign_preserved_M0_to_M4": bool(np.sign(beta_m0) == np.sign(beta_m4)),
        })
    att_df = pd.DataFrame(attenuation_rows)
    median_atten = float(att_df["attenuation_pct"].median())

    grade = grade_two_axis(
        "S1_GOLD",
        "B",
        f"Live M0->M4 leukocyte-composition attenuation audit across 24 PTSD modules in GSE97356 (median attenuation {median_atten:.1f}%, {int(att_df['sign_preserved_M0_to_M4'].sum())}/24 sign-preserved) plus GSE313257 n=6 snRNA-seq power-ceiling audit.",
    )
    return {
        "study_id": "094IvJ",
        "title": "Cell-Type Composition Attenuation (M0->M4) & Hippocampal snRNA-seq Audit (GSE313257)",
        "timestamp_utc": utc_now_iso(),
        "enable_stage2_heavy_archives": enable_stage2,
        "gse313257_snrna_audit": gse313_audit,
        "m0_to_m4_summary": {
            "cohort": "GSE97356",
            "cell_proxies": list(cell_scores.index),
            "median_attenuation_pct": median_atten,
            "modules_sign_preserved": int(att_df["sign_preserved_M0_to_M4"].sum()),
            "modules_total": int(len(att_df)),
        },
        "m0_to_m4_module_results": att_df.sort_values("attenuation_pct", ascending=False).to_dict(orient="records"),
        "grade": grade,
    }


def _query_openfda_true_ps(drug_generic: str, reaction_term: str) -> Dict[str, Any]:
    """Live OpenFDA FAERS element-wise True-PS (drugcharacterization=1) 2x2 ROR/PRR audit."""
    base = "https://api.fda.gov/drug/event.json"
    d = drug_generic.upper()
    r = reaction_term.upper()
    safe_chars = ':+[]()"'

    def _count(search_q: str) -> Optional[int]:
        url = f"{base}?search={urllib.parse.quote(search_q, safe=safe_chars)}&limit=1"
        try:
            res = http_get_json(url, timeout=20)
            return int(res.get("meta", {}).get("results", {}).get("total", 0))
        except Exception as exc:
            if "404" in str(exc):
                return 0
            return None

    q_a = f'patient.drug.drugcharacterization:1+AND+patient.drug.openfda.generic_name:"{d}"+AND+patient.reaction.reactionmeddrapt.exact:"{r}"'
    q_d = f'patient.drug.drugcharacterization:1+AND+patient.drug.openfda.generic_name:"{d}"'
    q_r = f'patient.reaction.reactionmeddrapt.exact:"{r}"'
    q_all = 'patient.drug.drugcharacterization:1'

    a = _count(q_a)
    n_drug = _count(q_d)
    n_rxn = _count(q_r)
    n_tot = _count(q_all)

    if any(v is None for v in (a, n_drug, n_rxn, n_tot)):
        return {"drug": d, "reaction": r, "status": bot_miss("HTTP_RESOURCE_UNAVAILABLE")}

    b = max(n_drug - a, 0)
    c = max(n_rxn - a, 0)
    d_cell = max(n_tot - a - b - c, 1)
    if a == 0 or b == 0 or c == 0:
        ror = 0.0 if a == 0 else None
        ror_ci_lo = None
        prr = 0.0 if a == 0 else None
    else:
        ror = (a * d_cell) / (b * c)
        se_log = np.sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d_cell)
        ror_ci_lo = float(np.exp(np.log(ror) - 1.96 * se_log))
        prr = (a / (a + b)) / (c / (c + d_cell))

    return {
        "drug": d,
        "reaction": r,
        "role_filter": "True_PS_drugcharacterization_1",
        "a_drug_rxn": a,
        "b_drug_other": b,
        "c_other_rxn": c,
        "d_other_other": d_cell,
        "ror": float(ror) if ror is not None else None,
        "ror_95ci_lower": ror_ci_lo,
        "prr": float(prr) if prr is not None else None,
        "disproportionality_signal": bool(ror_ci_lo is not None and ror_ci_lo > 1.0 and a >= 3),
    }


def run_094IvK(
    cache_dir: pathlib.Path,
    config_dir: pathlib.Path,
) -> Dict[str, Any]:
    """094IvK: Therapeutic Translation — Live ChEMBL Targets, ClinicalTrials.gov v2 PTSD Registry & OpenFDA FAERS True-PS Audit."""
    ct_drugs = ["SERTRALINE", "PAROXETINE", "PRAZOSIN", "KETAMINE", "PROPRANOLOL", "D-CYCLOSERINE", "MIFEPRISTONE"]
    ct_rows = []
    for drug in ct_drugs:
        try:
            q_drug = urllib.parse.quote(drug)
            url = f"https://clinicaltrials.gov/api/v2/studies?query.cond=PTSD&query.intr={q_drug}&countTotal=true&pageSize=3"
            res = http_get_json(url, timeout=20)
            total = int(res.get("totalCount", 0))
            phases = []
            for st in res.get("studies", []):
                phases.extend(st.get("protocolSection", {}).get("designModule", {}).get("phases", []))
            ct_rows.append({"drug": drug, "ptsd_trials_count": total, "sample_phases": sorted(set(phases))})
        except Exception as exc:
            ct_rows.append({"drug": drug, "status": bot_miss("HTTP_RESOURCE_UNAVAILABLE"), "detail": str(exc)[:100]})

    chembl_targets = ["FKBP5", "CRHR1", "NR3C1", "GRIN2A", "IL6R"]
    chembl_rows = []
    for sym in chembl_targets:
        try:
            url = f"https://www.ebi.ac.uk/chembl/api/data/target/search.json?q={sym}&limit=5"
            res = http_get_json(url, timeout=20)
            hits = [t for t in res.get("targets", []) if t.get("organism") == "Homo sapiens" and t.get("target_type") == "SINGLE PROTEIN"]
            chembl_rows.append({
                "gene_symbol": sym,
                "human_single_protein_hits": len(hits),
                "chembl_id": hits[0]["target_chembl_id"] if hits else None,
                "pref_name": hits[0].get("pref_name") if hits else None,
            })
        except Exception as exc:
            chembl_rows.append({"gene_symbol": sym, "status": bot_miss("HTTP_RESOURCE_UNAVAILABLE"), "detail": str(exc)[:100]})

    faers_pairs = [
        ("SERTRALINE", "SUICIDAL IDEATION"),
        ("PAROXETINE", "SUICIDAL IDEATION"),
        ("PRAZOSIN", "ORTHOSTATIC HYPOTENSION"),
        ("KETAMINE", "DISSOCIATION"),
        ("PROPRANOLOL", "BRADYCARDIA"),
        ("SERTRALINE", "ATRIAL FIBRILLATION"),
    ]
    faers_rows = [_query_openfda_true_ps(d, r) for d, r in faers_pairs]
    n_faers_ok = sum(1 for x in faers_rows if "ror" in x)

    grade = grade_two_axis(
        "S1_GOLD" if n_faers_ok == len(faers_pairs) else "S2_SILVER",
        "A" if n_faers_ok >= 4 else "B",
        f"Live tri-source translational audit: ClinicalTrials.gov v2 ({len(ct_rows)} PTSD drugs), ChEMBL human protein tractability ({len(chembl_rows)} targets), and OpenFDA FAERS True-PS disproportionality ({n_faers_ok}/{len(faers_pairs)} pairs live).",
    )
    return {
        "study_id": "094IvK",
        "title": "Therapeutic Repurposing, ChEMBL Tractability, ClinicalTrials.gov v2 & OpenFDA FAERS True-PS Safety",
        "timestamp_utc": utc_now_iso(),
        "clinicaltrials_ptsd_registry": ct_rows,
        "chembl_target_tractability": chembl_rows,
        "openfda_faers_true_ps": faers_rows,
        "mechanistic_ceiling": "FAERS disproportionality (ROR/PRR) is spontaneous-reporting hypothesis-generating only and cannot establish causal adverse-event incidence or clinical efficacy.",
        "grade": grade,
    }


def _write_dependency_graphml(out_path: pathlib.Path, study_grades: Dict[str, Dict[str, str]]) -> None:
    edges = [
        ("094Iv0", "094IvA"), ("094Iv0", "094IvB"), ("094Iv0", "094IvC"),
        ("094Iv0", "094IvH"), ("094Iv0", "094IvI"), ("094Iv0", "094IvJ"),
        ("094IvC", "094IvH"), ("094IvC", "094IvI"), ("094IvC", "094IvJ"), ("094IvC", "094IvL"),
        ("094IvD", "094IvE"), ("094IvD", "094IvF"), ("094IvD", "094IvG"), ("094IvD", "094IvK"),
        ("094IvH", "094IvL"), ("094IvI", "094IvK"), ("094IvJ", "094IvL"), ("094IvK", "094IvL"),
    ]
    ET.register_namespace("", "http://graphml.graphdrawing.org/xmlns")
    root = ET.Element("{http://graphml.graphdrawing.org/xmlns}graphml")
    for kid, attr_name in [("d0", "execution_grade"), ("d1", "evidence_grade")]:
        ET.SubElement(root, "key", id=kid, **{"for": "node", "attr.name": attr_name, "attr.type": "string"})
    g = ET.SubElement(root, "graph", id="G_094I", edgedefault="directed")
    for sid, gr in study_grades.items():
        node = ET.SubElement(g, "node", id=sid)
        d0 = ET.SubElement(node, "data", key="d0")
        d0.text = gr.get("execution_grade", "UNKNOWN")
        d1 = ET.SubElement(node, "data", key="d1")
        d1.text = gr.get("evidence_grade", "UNKNOWN")
    for idx, (u, v) in enumerate(edges):
        ET.SubElement(g, "edge", id=f"e{idx}", source=u, target=v)
    tree = ET.ElementTree(root)
    ET.indent(tree, space="  ")
    tree.write(out_path, encoding="utf-8", xml_declaration=True)


def run_094IvL(
    cache_dir: pathlib.Path,
    config_dir: pathlib.Path,
    out_dir: pathlib.Path,
    prior_results: Dict[str, Dict[str, Any]],
) -> Dict[str, Any]:
    """094IvL: Leakage-Free Donor-Grouped CV & External Cross-Cohort Transport (GSE97356 <-> GSE64813) + Complete-Case r_eff + Two-Axis Synthesis + GraphML."""
    modules_24 = load_gmt(config_dir / "modules_094I_24.gmt")

    expr_97, meta_97 = load_gse97356(cache_dir)
    sub_97 = meta_97[meta_97["ptsd_status"].isin(["Current", "Never"])].copy()
    sc_97, _ = score_modules_z(expr_97[sub_97.index.tolist()], modules_24, min_genes=3)
    y_97 = (sub_97["ptsd_status"] == "Current").astype(int).to_numpy()
    g_97 = sub_97["gsm"].to_numpy()

    expr_64, meta_64 = load_gse64813(cache_dir)
    post_64 = meta_64[meta_64["is_post"] == 1].copy()
    sc_64, _ = score_modules_z(expr_64[post_64.index.tolist()], modules_24, min_genes=3)
    y_64 = post_64["is_case"].astype(int).to_numpy()
    g_64 = post_64["donor_id"].to_numpy()

    shared_mods = sorted(set(sc_97.index) & set(sc_64.index))
    X_97_df = sc_97.loc[shared_mods].T
    X_64_df = sc_64.loc[shared_mods].T

    cv_wtc_to_mrs = leakage_free_cv_and_transport(X_97_df, y_97, g_97, X_64_df, y_64, seed=94094)
    cv_mrs_to_wtc = leakage_free_cv_and_transport(X_64_df, y_64, g_64, X_97_df, y_97, seed=94094)

    r_eff_97 = effective_rank(X_97_df.to_numpy(dtype=np.float64))
    r_eff_64 = effective_rank(X_64_df.to_numpy(dtype=np.float64))

    all_grades: Dict[str, Dict[str, str]] = {}
    for sid, res in prior_results.items():
        if isinstance(res, dict) and "grade" in res:
            all_grades[sid] = res["grade"]

    grade_l = grade_two_axis(
        "S1_GOLD",
        "A",
        f"Live leakage-free 5-fold donor-grouped CV & bidirectional external transport (WTC->MRS AUROC={cv_wtc_to_mrs['ext_auroc']:.3f}, MRS->WTC AUROC={cv_mrs_to_wtc['ext_auroc']:.3f}), complete-case r_eff (WTC={r_eff_97:.2f}, MRS={r_eff_64:.2f}), GraphML dependency graph, and 13-study ENTER-SIS 4.4 synthesis.",
    )
    all_grades["094IvL"] = grade_l

    graphml_path = out_dir / "094I_DEPENDENCY_GRAPH.graphml"
    _write_dependency_graphml(graphml_path, all_grades)

    return {
        "study_id": "094IvL",
        "title": "Leakage-Free Cross-Cohort Transport, Complete-Case Effective Rank & ENTER-SIS 4.4 Synthesis",
        "timestamp_utc": utc_now_iso(),
        "n_shared_modules": len(shared_mods),
        "wtc_to_mrs_transport": cv_wtc_to_mrs,
        "mrs_to_wtc_transport": cv_mrs_to_wtc,
        "effective_rank_r_eff": {
            "GSE97356_WTC": r_eff_97,
            "GSE64813_MRS_Post": r_eff_64,
            "max_possible_rank": len(shared_mods),
        },
        "two_axis_grade_registry": all_grades,
        "dependency_graphml": graphml_path.name,
        "grade": grade_l,
    }
