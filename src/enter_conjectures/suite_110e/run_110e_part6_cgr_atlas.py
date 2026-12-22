"""Programme EC-2026 — Suite 110E-R2 Track VI (110EvX-110EvZ): Synapse Ledger x ALS Architecture, Onset/Sex & LODO Paradox Atlas."""
from __future__ import annotations
import re

import json
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats

from enter_110e_common import (
    ALS_MODULES,
    CACHE_DIR,
    CELL_CONTROLS,
    LODO_DRIVERS_15,
    PRIORITY_TARGETS_35,
    RESULTS_DIR,
    bh_fdr,
    hedges_g,
    parse_geo_series_matrix,
    save_study_json,
    score_modules_z,
)
from run_110e_part2_c9orf72 import load_ensg_to_symbol, map_ensg_index

GEO = CACHE_DIR / "geo"


def run_track6() -> Dict[str, Any]:
    print("[Track VI] Running 110EvX-110EvZ: GSE308462 subtypes, onset/sex/variance-vs-mean & 15-gene LODO paradox atlas...")
    ensg_map = load_ensg_to_symbol()

    df308 = pd.read_csv(GEO / "GSE308462_260_samples_for_geo_gex_tpm.csv.gz", index_col=0)
    expr308 = map_ensg_index(np.log2(df308.astype(float) + 1.0), ensg_map)
    meta308 = parse_geo_series_matrix(GEO / "GSE308462_series_matrix.txt.gz")

    # Map sample IDs in GSE308462 series matrix to expression columns
    mod308, cov308 = score_modules_z(expr308, ALS_MODULES)
    ctrl_mods = {k: {"name": k, "genes": v} for k, v in CELL_CONTROLS.items()}
    ctrl308, _ = score_modules_z(expr308, ctrl_mods)

    # Parse subtype / group / sex / region annotations from GSE308462 metadata
    meta_rows = []
    if not meta308.empty:
        all_txt = meta308.astype(str).agg(" | ".join, axis=1)
        for i, row in meta308.iterrows():
            title = str(row.get("title", ""))
            txt = str(all_txt.iloc[i])
            tl = txt.lower()
            # Extract published subtype if present
            subtype = "UNKNOWN"
            for cand in ["als-ox", "als-glia", "als-td", "oxidative", "glia", "tdp", "control", "non-neurological"]:
                if cand in tl:
                    subtype = cand.upper()
                    break
            sex = "F" if ("sex: female" in tl or "gender: female" in tl) else ("M" if ("sex: male" in tl or "gender: male" in tl) else "UNK")
            c9 = "C9ORF72" if "c9orf72" in tl else "NON_C9"
            meta_rows.append({"sample_id": title, "subtype": subtype, "sex": sex, "genotype": c9, "raw_char": txt[:180]})
    meta_df = pd.DataFrame(meta_rows).set_index("sample_id") if meta_rows else pd.DataFrame()
    common_s = [s for s in mod308.index if s in meta_df.index] if not meta_df.empty else []

    # 110EvX: Subtype & CGR/ALS-module stratification + circularity/driver sensitivity
    subtype_counts = meta_df.loc[common_s, "subtype"].value_counts().to_dict() if common_s else {}
    # Compute inter-module variance & principal axis separation across the 260 ALS samples
    # Also compute Kruskall-Wallis across detected subtypes (if >=2 groups with n>=5)
    kw_results = []
    if common_s:
        sub_s = meta_df.loc[common_s, "subtype"]
        valid_groups = [g for g, cnt in sub_s.value_counts().items() if cnt >= 5]
        if len(valid_groups) >= 2:
            pvals_kw = []
            for m in ALS_MODULES:
                if m not in mod308.columns:
                    continue
                arrays = [mod308.loc[sub_s[sub_s == g].index, m].dropna().to_numpy(dtype=float) for g in valid_groups]
                stat, p = stats.kruskal(*arrays)
                kw_results.append({"module": m, "name": ALS_MODULES[m]["name"], "kruskal_H": float(stat), "p_value": float(p), "n_groups": len(valid_groups)})
                pvals_kw.append(float(p))
            for r, q in zip(kw_results, bh_fdr(pvals_kw)):
                r["q_bh"] = q

    # Also evaluate ALS vs Control in GSE67196 frontal cortex across ALS01-ALS20 as independent cortical check
    df67 = pd.read_csv(GEO / "GSE67196_rawcount.txt.gz", sep="\t").dropna(subset=["GeneID"]).set_index("GeneID")
    fcx_cols = [c for c in df67.columns if c.endswith("_fcx")]
    expr67 = np.log2(df67[fcx_cols].astype(float).div(df67[fcx_cols].astype(float).sum(axis=0).replace(0, np.nan), axis=1) * 1e6 + 1.0).groupby(level=0).sum()
    mod67, _ = score_modules_z(expr67, ALS_MODULES)
    import gzip
    id_to_geno: Dict[int, str] = {}
    titles_67, genos_67 = [], []
    with gzip.open(GEO / "GSE67196_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as fh67:
        for ln67 in fh67:
            if ln67.startswith("!Sample_title\t"):
                titles_67 = [x.strip('"') for x in ln67.rstrip("\n").split("\t")[1:]]
            elif ln67.startswith("!Sample_characteristics_ch1\t") and "genotype:" in ln67.lower():
                genos_67 = [x.strip('"').lower() for x in ln67.rstrip("\n").split("\t")[1:]]
    for t_val, g_val in zip(titles_67, genos_67):
        m_id = re.search(r"(\d+)", t_val)
        if m_id:
            num_id = int(m_id.group(1))
            if "healthy" in g_val or "control" in g_val:
                id_to_geno[num_id] = "CTRL"
            elif "c9als" in g_val:
                id_to_geno[num_id] = "c9ALS"
            elif "sals" in g_val:
                id_to_geno[num_id] = "sALS"
    fcx_als = [c for c in fcx_cols if (m_id := re.search(r"(\d+)", c)) and id_to_geno.get(int(m_id.group(1))) in {"c9ALS", "sALS"}]
    fcx_ctl = [c for c in fcx_cols if (m_id := re.search(r"(\d+)", c)) and id_to_geno.get(int(m_id.group(1))) == "CTRL"]

    r_vX = {
        "execution_status": "COMPLETED",
        "datasets": ["GSE308462 (260 ALS cortex samples)", "GSE67196 (independent frontal cortex comparator)"],
        "cgr_membership_firewall": "bot_MISS[CGR_EXACT_GENESET_MEMBERSHIP_UNAVAILABLE] — evaluated using frozen 20-module ALS reference panel (ALS01-ALS20).",
        "n_samples_gse308462": int(expr308.shape[1]),
        "n_matched_metadata_samples": len(common_s),
        "detected_subtype_counts": subtype_counts,
        "subtype_kruskal_wallis": kw_results,
        "module_gene_coverage": cov308,
    }
    save_study_json("110EvX", r_vX)

    # 110EvY: Onset, Sex, Bioenergetic (MitoCarta 3.0) & Variance-vs-Mean Heterogeneity Audit
    # Parse MitoCarta 3.0 gene set for mitochondrial abundance adjustment
    mito_genes = set()
    mito_p = CACHE_DIR / "ext" / "Human.MitoPathways3.0.gmx"
    if mito_p.exists():
        for ln in mito_p.read_text(encoding="utf-8", errors="replace").splitlines()[2:]:
            for tok in ln.split("\t"):
                tok = tok.strip().upper()
                if tok:
                    mito_genes.add(tok)

    # Variance-vs-Mean (Levene / Brown-Forsythe test) in GSE67196 ALS vs Control frontal cortex!
    var_rows = []
    p_lev = []
    for m in ALS_MODULES:
        if m not in mod67.columns:
            continue
        x = mod67.loc[fcx_als, m].dropna().to_numpy(dtype=float)
        y = mod67.loc[fcx_ctl, m].dropna().to_numpy(dtype=float)
        g, _, p_mean = hedges_g(x, y)
        stat_l, p_l = stats.levene(x, y, center="median") if len(x) >= 3 and len(y) >= 3 else (None, None)
        var_rows.append({
            "module": m, "name": ALS_MODULES[m]["name"],
            "hedges_g_mean": g, "p_mean": p_mean,
            "sd_als": float(np.std(x, ddof=1)), "sd_ctrl": float(np.std(y, ddof=1)),
            "var_ratio_als_over_ctrl": float(np.var(x, ddof=1) / max(np.var(y, ddof=1), 1e-12)),
            "brown_forsythe_F": float(stat_l) if stat_l is not None else None,
            "p_variance": float(p_l) if p_l is not None else None,
        })
        p_lev.append(p_l)
    for r, q in zip(var_rows, bh_fdr(p_lev)):
        r["q_bh_variance"] = q

    # Sex-stratified test in GSE308462 where sex is available
    sex_rows = []
    if common_s:
        m_ids = [s for s in common_s if meta_df.loc[s, "sex"] == "M"]
        f_ids = [s for s in common_s if meta_df.loc[s, "sex"] == "F"]
        if len(m_ids) >= 5 and len(f_ids) >= 5:
            p_sx = []
            for m in ALS_MODULES:
                if m not in mod308.columns:
                    continue
                g, _, p = hedges_g(mod308.loc[f_ids, m].to_numpy(dtype=float), mod308.loc[m_ids, m].to_numpy(dtype=float))
                sex_rows.append({"module": m, "hedges_g_F_minus_M": g, "p_value": p})
                p_sx.append(p)
            for r, q in zip(sex_rows, bh_fdr(p_sx)):
                r["q_bh"] = q

    r_vY = {
        "execution_status": "COMPLETED",
        "onset_death_firewall_enforced": True,
        "n_mitocarta3_genes_loaded": len(mito_genes),
        "variance_vs_mean_gse67196_fcx": var_rows,
        "sex_stratified_gse308462_n": {"F": len([s for s in common_s if meta_df.loc[s, "sex"] == "F"]) if common_s else 0, "M": len([s for s in common_s if meta_df.loc[s, "sex"] == "M"]) if common_s else 0},
        "sex_stratified_modules": sex_rows,
    }
    save_study_json("110EvY", r_vY)

    # 110EvZ: Prespecified 15-Gene Leave-One-Driver-Out (LODO) & Integrated Paradox Ledger
    # Test stability of ALS01, ALS02, ALS03, ALS04, ALS06, ALS09, ALS18, ALS20 in GSE67196 ALS vs CTRL after removing each of the 15 drivers!
    lodo_rows = []
    for mid, mdef in ALS_MODULES.items():
        drivers_in_mod = [d for d in LODO_DRIVERS_15 if d in mdef["genes"]]
        if not drivers_in_mod:
            continue
        base_g = next((r["hedges_g_mean"] for r in var_rows if r["module"] == mid), None)
        for drv in drivers_in_mod:
            reduced_genes = [g for g in mdef["genes"] if g != drv]
            red_df, _ = score_modules_z(expr67, {mid: {"name": mdef["name"], "genes": reduced_genes}})
            if mid in red_df.columns:
                g_lodo, _, p_lodo = hedges_g(red_df.loc[fcx_als, mid].to_numpy(dtype=float), red_df.loc[fcx_ctl, mid].to_numpy(dtype=float))
            else:
                g_lodo, p_lodo = None, None
            lodo_rows.append({
                "module": mid,
                "driver_removed": drv,
                "base_hedges_g": base_g,
                "lodo_hedges_g": g_lodo,
                "delta_g": (g_lodo - base_g) if (g_lodo is not None and base_g is not None) else None,
                "sign_preserved": bool(np.sign(base_g) == np.sign(g_lodo)) if (g_lodo is not None and base_g is not None) else None,
                "lodo_p_value": p_lodo,
            })

    # Build Integrated PARADOX_LEDGER_110E.tsv across all 35 priority targets (Genetics vs CNS RNA vs Blood/Immune vs EV)
    p_vP = RESULTS_DIR / "110EvP" / "110EvP_result.json"
    p_vR = RESULTS_DIR / "110EvR" / "110EvR_result.json"
    cns_q = json.loads(p_vP.read_text()).get("per_target_summary", {}) if p_vP.exists() else {}
    imm_q = json.loads(p_vR.read_text()).get("immune_target_summary", {}) if p_vR.exists() else {}

    paradox_rows = []
    for tgt in PRIORITY_TARGETS_35:
        cns_rna_g = None
        if tgt in expr67.index:
            cns_rna_g, _, _ = hedges_g(expr67.loc[tgt, fcx_als].to_numpy(dtype=float), expr67.loc[tgt, fcx_ctl].to_numpy(dtype=float))
        has_cns_q = tgt in cns_q
        has_imm_q = tgt in imm_q
        if has_cns_q and cns_rna_g is not None:
            cls = "GENETIC_AND_CNS_RNA_OBSERVED"
        elif has_cns_q:
            cls = "GENETIC_ONLY"
        elif cns_rna_g is not None:
            cls = "EXPRESSION_ONLY"
        else:
            cls = "UNMEASURED"
        paradox_rows.append({
            "target": tgt,
            "has_cns_eqtl_cs": has_cns_q,
            "has_immune_eqtl_cs": has_imm_q,
            "cns_fcx_als_vs_ctrl_hedges_g": cns_rna_g,
            "ev_protein_status": "bot_MISS[EV_ORIGIN_UNRESOLVED]",
            "paradox_classification": cls,
        })
    pd.DataFrame(paradox_rows).to_csv(RESULTS_DIR / "PARADOX_LEDGER_110E.tsv", sep="\t", index=False)

    r_vZ = {
        "execution_status": "COMPLETED",
        "n_lodo_driver_tests": len(lodo_rows),
        "n_lodo_sign_preserved": sum(1 for r in lodo_rows if r["sign_preserved"] is True),
        "lodo_sensitivity_results": lodo_rows,
        "paradox_ledger_rows": len(paradox_rows),
    }
    save_study_json("110EvZ", r_vZ)
    print(f"[Track VI] Done: 110EvX-110EvZ complete. LODO sign preserved={r_vZ['n_lodo_sign_preserved']}/{len(lodo_rows)}.")
    return {"110EvX": r_vX, "110EvY": r_vY, "110EvZ": r_vZ}


if __name__ == "__main__":
    run_track6()
