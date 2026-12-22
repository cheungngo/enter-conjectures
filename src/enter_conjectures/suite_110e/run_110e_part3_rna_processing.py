"""Programme EC-2026 — Suite 110E-R2 Track III (110EvK-110EvN): RNA Processing, Synaptic & ALS-FTD Divergence."""
from __future__ import annotations

from typing import Any, Dict

import numpy as np
import pandas as pd
from scipy import stats

from enter_110e_common import (
    ALS_MODULES,
    CACHE_DIR,
    bh_fdr,
    hedges_g,
    save_study_json,
    score_modules_z,
)
from run_110e_part2_c9orf72 import load_ensg_to_symbol, map_ensg_index

GEO = CACHE_DIR / "geo"


def run_track3() -> Dict[str, Any]:
    print("[Track III] Running 110EvK-110EvN on live NYGC Iso-Seq, C9-FTD synaptosome, Conlon junctions & GSE67196...")
    ensg_map = load_ensg_to_symbol()

    # 110EvK: Long-Read TDP-43 Isoform Atlas (GSE315972 BA46 PFC, n=8)
    g315 = pd.read_csv(GEO / "GSE315972_NYGC_isoseq_counts_gene.txt.gz", sep="\t", index_col=0)
    t315 = pd.read_csv(GEO / "GSE315972_NYGC_isoseq_counts_transcript.txt.gz", sep="\t")
    sc315 = [c for c in g315.columns if "clustered" in c]
    als_315 = [c for c in sc315 if c.startswith("ALS")]
    ctrl_315 = [c for c in sc315 if not c.startswith("ALS")]

    n_total_tx = int(len(t315))
    is_novel = t315["TXNAME"].astype(str).str.startswith("BambuTx")
    n_novel_tx = int(is_novel.sum())
    novel_counts = t315.loc[is_novel, sc315].astype(float)
    total_counts = t315[sc315].astype(float).sum(axis=0).replace(0, np.nan)
    novel_frac = novel_counts.sum(axis=0) / total_counts

    g_nf, t_nf, p_nf = hedges_g(
        novel_frac.loc[als_315].to_numpy(dtype=float),
        novel_frac.loc[ctrl_315].to_numpy(dtype=float),
    )

    t315["gene_base"] = t315["GENEID"].astype(str).str.split(".").str[0]
    t315["symbol"] = t315["gene_base"].map(ensg_map).fillna(t315["gene_base"])
    tdp_targets = ["STMN2", "UNC13A", "KALRN", "POLDIP3", "TARDBP", "SARM1", "SIRT5", "RAPGEF3", "SIGMAR1"]
    tdp_tx_summary = []
    for sym in tdp_targets:
        sub = t315[t315["symbol"] == sym]
        n_tx = int(len(sub))
        n_nov = int(sub["TXNAME"].astype(str).str.startswith("BambuTx").sum())
        als_mean = float(sub[als_315].astype(float).sum(axis=0).mean()) if n_tx > 0 and als_315 else 0.0
        ctrl_mean = float(sub[ctrl_315].astype(float).sum(axis=0).mean()) if n_tx > 0 and ctrl_315 else 0.0
        tdp_tx_summary.append({
            "gene": sym,
            "n_isoforms_detected": n_tx,
            "n_novel_bambu_isoforms": n_nov,
            "mean_als_reads": als_mean,
            "mean_ctrl_reads": ctrl_mean,
            "measurement_class": "RNA3_LONG_READ_ISOFORM",
        })

    r_vK = {
        "execution_status": "COMPLETED",
        "datasets": ["GSE315972"],
        "anatomical_region": "BA46_PREFRONTAL_CORTEX",
        "evidence_ceiling": "EXPLORATORY_N8_LONG_READ_ISOFORM",
        "n_donors_als": len(als_315),
        "n_donors_ctrl": len(ctrl_315),
        "n_total_transcripts": n_total_tx,
        "n_novel_bambu_transcripts": n_novel_tx,
        "novel_isoform_fraction_als_mean": float(novel_frac.loc[als_315].mean()) if als_315 else None,
        "novel_isoform_fraction_ctrl_mean": float(novel_frac.loc[ctrl_315].mean()) if ctrl_315 else None,
        "novel_isoform_fraction_hedges_g": g_nf,
        "novel_isoform_fraction_p_value": p_nf,
        "tdp43_target_isoforms": tdp_tx_summary,
    }
    save_study_json("110EvK", r_vK)

    # 110EvL: C9orf72-FTD Synaptosome vs Whole-Cell Cortical Comparison (GSE344875)
    df344 = pd.read_csv(GEO / "GSE344875_iPSC_countTable.txt.gz", sep="\t", index_col=0)
    whole_cols = [c for c in df344.columns if "_Whole_" in c]
    syn_cols = [c for c in df344.columns if c not in whole_cols]
    cpm344 = np.log2(df344.div(df344.sum(axis=0).replace(0, np.nan), axis=1) * 1e6 + 1.0)
    expr344 = map_ensg_index(cpm344, ensg_map)
    mod344, cov344 = score_modules_z(expr344, ALS_MODULES)

    syn_vs_whole = []
    pvals = []
    for m in ALS_MODULES:
        if m not in mod344.columns:
            continue
        g, t, p = hedges_g(
            mod344.loc[syn_cols, m].to_numpy(dtype=float),
            mod344.loc[whole_cols, m].to_numpy(dtype=float),
        )
        syn_vs_whole.append({"module": m, "name": ALS_MODULES[m]["name"], "n_genes": cov344.get(m, 0), "hedges_g_syn_vs_whole": g, "p_value": p})
        pvals.append(p)
    for r, q in zip(syn_vs_whole, bh_fdr(pvals)):
        r["q_bh"] = q

    r_vL = {
        "execution_status": "COMPLETED",
        "datasets": ["GSE344875"],
        "disease_context": "C9ORF72_FTD_COMPARATIVE_COHORT",
        "als_independent_replication": False,
        "n_synaptosome_samples": len(syn_cols),
        "n_whole_cell_samples": len(whole_cols),
        "synaptosome_vs_whole_cell_modules": syn_vs_whole,
    }
    save_study_json("110EvL", r_vL)

    # 110EvM: Direct Junction-Level (RNA1) ALS-FTD Splicing (GSE116622) + GSE67196
    jdf = pd.read_csv(GEO / "GSE116622_sig.junctions.txt.gz", sep="\t")
    jdf["gene"] = jdf.index.astype(str).str.split().str[-1]
    n_sig_junc = int(len(jdf))
    als_high_nz = int((jdf["ALShigh"].abs() > 0.1).sum())
    c9_nz = int((jdf["C9"].abs() > 0.1).sum())
    ftd_nz = int((jdf["FTD"].abs() > 0.1).sum())
    shared_c9_ftd = int(((jdf["C9"].abs() > 0.1) & (jdf["FTD"].abs() > 0.1)).sum())
    rho_als_ftd, p_als_ftd = stats.spearmanr(jdf["ALShigh"], jdf["FTD"])
    rho_c9_ftd, p_c9_ftd = stats.spearmanr(jdf["C9"], jdf["FTD"])

    all_als_genes = {g.upper() for m in ALS_MODULES.values() for g in m["genes"]}
    hit_junc = jdf[jdf["gene"].str.upper().isin(all_als_genes)]
    hit_list = [
        {
            "junction": str(idx),
            "gene": row["gene"],
            "dPSI_ALShigh": float(row["ALShigh"]),
            "dPSI_C9": float(row["C9"]),
            "dPSI_FTD": float(row["FTD"]),
        }
        for idx, row in hit_junc.head(25).iterrows()
    ]

    df67 = pd.read_csv(GEO / "GSE67196_rawcount.txt.gz", sep="\t").dropna(subset=["GeneID"]).set_index("GeneID")
    fcx_cols = [c for c in df67.columns if c.endswith("_fcx")]
    cer_cols = [c for c in df67.columns if c.endswith("_cer")]
    cnt67 = df67[fcx_cols + cer_cols].astype(float)
    expr67 = np.log2(cnt67.div(cnt67.sum(axis=0).replace(0, np.nan), axis=1) * 1e6 + 1.0).groupby(level=0).sum()

    fcx_als = [c for c in fcx_cols if c.startswith("ALS")]
    fcx_ctrl = [c for c in fcx_cols if not c.startswith("ALS")]
    mod67, _ = score_modules_z(expr67[fcx_cols], ALS_MODULES)
    fcx_rows = []
    fcx_p = []
    for m in ALS_MODULES:
        if m not in mod67.columns:
            continue
        g, t, p = hedges_g(
            mod67.loc[fcx_als, m].to_numpy(dtype=float),
            mod67.loc[fcx_ctrl, m].to_numpy(dtype=float),
        )
        fcx_rows.append({"module": m, "name": ALS_MODULES[m]["name"], "hedges_g_fcx_als_vs_ctrl": g, "p_value": p})
        fcx_p.append(p)
    for r, q in zip(fcx_rows, bh_fdr(fcx_p)):
        r["q_bh"] = q

    r_vM = {
        "execution_status": "COMPLETED",
        "datasets": ["GSE116622", "GSE67196"],
        "measurement_class_gse116622": "RNA1_DIRECT_SPLICE_JUNCTION",
        "nygc_overlap_flag": "GSE116622 shares NYGC SuperSeries GSE137810 with GSE153960 and GSE308462",
        "gse116622_n_significant_junctions": n_sig_junc,
        "gse116622_junction_counts_abs_dpsi_gt_0.1": {"ALShigh": als_high_nz, "C9": c9_nz, "FTD": ftd_nz, "shared_C9_FTD": shared_c9_ftd},
        "gse116622_dpsi_correlation": {
            "ALShigh_vs_FTD_rho": float(rho_als_ftd), "ALShigh_vs_FTD_p": float(p_als_ftd),
            "C9_vs_FTD_rho": float(rho_c9_ftd), "C9_vs_FTD_p": float(p_c9_ftd),
        },
        "gse116622_als_module_junction_hits": hit_list,
        "gse67196_n_fcx": {"ALS": len(fcx_als), "CTRL": len(fcx_ctrl)},
        "gse67196_n_cer": len(cer_cols),
        "gse67196_fcx_als_vs_ctrl_modules": fcx_rows,
    }
    save_study_json("110EvM", r_vM)

    # 110EvN: Donor-Level RNA-Processing, Proteostasis & Inflammatory Concordance
    pairs = [("ALS09", "ALS17"), ("ALS09", "ALS18"), ("ALS09", "ALS11"), ("ALS09", "ALS13"), ("ALS17", "ALS18"), ("ALS06", "ALS17")]
    conc_rows = []
    pvals_c = []
    for a, b in pairs:
        if a in mod67.columns and b in mod67.columns:
            rho, p = stats.spearmanr(mod67[a], mod67[b])
            conc_rows.append({"module_a": a, "module_b": b, "spearman_rho": float(rho), "p_value": float(p), "n_donors": int(len(mod67))})
            pvals_c.append(float(p))
    for r, q in zip(conc_rows, bh_fdr(pvals_c)):
        r["q_bh"] = q

    r_vN = {
        "execution_status": "COMPLETED",
        "datasets": ["GSE67196", "GSE315972"],
        "measurement_class": "RNA5_OBSERVATIONAL_PATHWAY_CONCORDANCE",
        "causal_cascade_claimed": False,
        "caveat": "Observational donor-level expression concordance does not directly measure dsRNA accumulation, RNase L cleavage activity, or RTCB ligase capacity.",
        "donor_level_module_concordance_fcx": conc_rows,
    }
    save_study_json("110EvN", r_vN)
    print(f"[Track III] Done: 110EvK-110EvN complete. GSE116622 C9-vs-FTD dPSI rho={rho_c9_ftd:.3f} (n={n_sig_junc} junctions).")
    return {"110EvK": r_vK, "110EvL": r_vL, "110EvM": r_vM, "110EvN": r_vN}


if __name__ == "__main__":
    run_track3()
