"""091KvR: Mitochondrial Translation, NAD, Redox and Cellular Maintenance Decomposition (R01-R12)."""
from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .config import MAINTENANCE_12_AXES, get_results_dir, load_frozen_091j_modules
from .data_fetch import download_file
from .expression_loader import load_elife_ipsc_degs, log2_cpm, welch_de_table
from .provenance import bot_miss, make_study_envelope, write_strict_json
from .statistics import bh_fdr, module_enrichment_tstat


def run_091kvr() -> dict[str, Any]:
    res_dir = get_results_dir() / "091KvR"
    res_dir.mkdir(parents=True, exist_ok=True)
    bot_misses = []

    ipsc_dl = download_file("https://cdn.elifesciences.org/articles/104006/elife-104006-fig2-data1-v1.zip", "Schmidt2025/elife-104006-fig2-data1-v1.zip")
    lsd_dl = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE179nnn/GSE179379/suppl/GSE179379_Raw_gene_counts_matrix.txt.gz", "GSE179379/GSE179379_Raw_gene_counts_matrix.txt.gz")
    hnk_dl = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE233nnn/GSE233226/suppl/GSE233226_ReadCount.txt.gz", "GSE233226/GSE233226_ReadCount.txt.gz")

    cohorts: dict[str, dict[str, float]] = {}
    if ipsc_dl["ok"]:
        cohorts["Human_iPSC_Psilocin"] = load_elife_ipsc_degs(ipsc_dl["path"])
    if lsd_dl["ok"]:
        df = pd.read_csv(lsd_dl["path"], sep="\t")
        scols = [c for c in df.columns[1:] if pd.api.types.is_numeric_dtype(df[c])]
        mat = df[scols].copy(); mat.index = df[df.columns[0]].astype(str).str.upper(); mat = mat.groupby(mat.index).sum()
        el = log2_cpm(mat)
        tc = [c for c in scols if "lsd" in c.lower()]
        cc = [c for c in scols if "sal" in c.lower() or "veh" in c.lower() or "ctrl" in c.lower()]
        if len(tc) >= 2 and len(cc) >= 2:
            de = welch_de_table(el, tc, cc)
            cohorts["Rat_mPFC_Chronic_LSD"] = dict(zip(de["gene"], de["t_stat"]))
    if hnk_dl["ok"]:
        df = pd.read_csv(hnk_dl["path"], sep="\t")
        gcol = next((c for c in df.columns if "gene" in c.lower() or "symbol" in c.lower()), df.columns[0])
        scols = [c for c in df.columns if c != gcol and pd.api.types.is_numeric_dtype(df[c])]
        if len(scols) >= 4:
            mat = df[scols].copy(); mat.index = df[gcol].astype(str).str.upper(); mat = mat.groupby(mat.index).sum()
            eh = log2_cpm(mat)
            half = len(scols) // 2
            de = welch_de_table(eh, scols[half:], scols[:half])
            cohorts["Mouse_aPVT_HNK"] = dict(zip(de["gene"], de["t_stat"]))

    rows = []
    for cname, gt in cohorts.items():
        for rid, rdef in MAINTENANCE_12_AXES.items():
            r = module_enrichment_tstat(gt, rdef["genes"])
            rows.append({"cohort": cname, "axis_id": rid, "axis_name": rdef["name"], "n_present": r.get("n_present", 0), "z_score": r.get("z_score"), "p_value": r.get("p_value")})
    pvals = [r["p_value"] for r in rows if isinstance(r["p_value"], float)]
    qvals = bh_fdr(pvals) if pvals else []
    qi = 0
    for r in rows:
        r["q_value"] = qvals[qi] if isinstance(r["p_value"], float) else bot_miss("INSUFFICIENT_GENE_COVERAGE")
        if isinstance(r["p_value"], float):
            qi += 1
    pd.DataFrame(rows).to_csv(res_dir / "091KvR_12maintenance_axes_by_cohort.csv", index=False)

    # Test Family A plasticity survival after OXPHOS (R01+R02) gene removal & mean-centering in Human iPSC
    frozen = load_frozen_091j_modules()["modules"]
    ox_genes = set(MAINTENANCE_12_AXES["R01"]["genes"] + MAINTENANCE_12_AXES["R02"]["genes"])
    fam_a_genes = [g for mid, m in frozen.items() if m["family"] == "A_Plasticity" for g in m["genes"]]
    ipsc_gt = cohorts.get("Human_iPSC_Psilocin", {})
    raw_a = module_enrichment_tstat(ipsc_gt, fam_a_genes)
    adj_gt = {k: v for k, v in ipsc_gt.items() if k not in ox_genes}
    adj_a = module_enrichment_tstat(adj_gt, [g for g in fam_a_genes if g not in ox_genes])

    n_sig_axes = sum(1 for r in rows if isinstance(r["q_value"], float) and r["q_value"] < 0.05)
    survives = isinstance(adj_a.get("p_value"), float) and adj_a["p_value"] < 0.05

    summary = {
        "n_cohorts_scored": len(cohorts),
        "n_axis_cohort_pairs_fdr05": n_sig_axes,
        "ipsc_family_A_raw": raw_a,
        "ipsc_family_A_oxphos_adjusted": adj_a,
        "plasticity_survives_metabolic_adjustment": survives,
    }
    claims = [
        {"claim_id": "K35", "study": "091KvR", "final_classification": "SUPPORTED_CONTEXT_SPECIFIC" if n_sig_axes > 0 else "NOT_SUPPORTED", "evidence_note": f"{n_sig_axes}/{len(rows)} maintenance-axis x cohort pairs reach BH-FDR<0.05 across {len(cohorts)} cohorts (R01-R12)."},
        {"claim_id": "K36", "study": "091KvR", "final_classification": "SUPPORTED_CONTEXT_SPECIFIC" if survives else "METABOLICALLY_CONFOUNDED", "evidence_note": f"Human iPSC Family A plasticity raw z={raw_a.get('z_score')} (p={raw_a.get('p_value')}) vs OXPHOS-adjusted z={adj_a.get('z_score')} (p={adj_a.get('p_value')})."},
    ]
    env = make_study_envelope(
        "091KvR", "Mitochondrial Translation, NAD, Redox and Cellular Maintenance", "COMPLETED_EMPIRICAL",
        summary, claims, bot_misses, {"n_cohorts": len(cohorts)},
        ["091KvR/091KvR_12maintenance_axes_by_cohort.csv", "091KvR/091KvR_results.json"],
    )
    write_strict_json(res_dir / "091KvR_results.json", env)
    return env
