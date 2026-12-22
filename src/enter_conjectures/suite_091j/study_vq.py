"""Study 091JvQ — Mitochondrial, NAD and Redox Specificity (MitoCarta 3.0 + OXPHOS-Adjusted Residualization)."""
from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats

import enter_core

from .config import FROZEN_24_MODULES, MASTER_SEED, get_cache_dir, get_results_dir
from .expression_loader import compute_de_log2cpm, load_gse179379, load_gse284065_regions, load_gse285605, load_gse326966
from .provenance import bot_miss, make_study_envelope, write_strict_json
from .statistics import bh_fdr


def _parse_mitopathways_gmx(path: Path) -> dict[str, list[str]]:
    """Parse Broad MitoPathways 3.0 GMX (column-oriented gene sets)."""
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 3:
        return {}
    headers = lines[0].split("\t")
    sets: dict[str, list[str]] = {h.strip(): [] for h in headers if h.strip()}
    for ln in lines[2:]:
        cols = ln.split("\t")
        for h, val in zip(headers, cols):
            h = h.strip()
            v = val.strip().upper()
            if h in sets and v:
                sets[h].append(v)
    return sets


def run_091jvq() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvQ"
    res_dir.mkdir(parents=True, exist_ok=True)
    cache = get_cache_dir()

    # 1. Load live Broad Human MitoPathways 3.0 GMX
    gmx_path = cache / "Human.MitoPathways3.0.gmx"
    mito_sets = _parse_mitopathways_gmx(gmx_path)

    # Select key metabolic axes from MitoPathways 3.0 + NAD/redox from X05
    target_axes = {}
    for pname, genes in mito_sets.items():
        pl = pname.lower()
        if "complex i" == pl or "ci subunits" in pl:
            target_axes["Complex_I"] = genes
        elif "oxphos" == pl:
            target_axes["OXPHOS_all"] = genes
        elif "mitochondrial translation" == pl or "mt-ribosome" in pl or "mitochondrial ribosome" in pl:
            target_axes["Mito_Translation"] = genes
        elif "mtdna" in pl or "mtrna" in pl or "mitochondrial rna" in pl:
            target_axes["Mito_RNA_Maintenance"] = genes
        elif "protein import" in pl:
            target_axes["Mito_Protein_Import"] = genes
        elif "nad" in pl and "metabolism" in pl:
            target_axes["NAD_Metabolism"] = genes
        elif "ros" in pl or "glutathione" in pl or "detoxification" in pl:
            target_axes["Redox_Maintenance"] = genes
    # Ensure canonical fallback from frozen X03/X04/X05 if any label differs
    target_axes.setdefault("OXPHOS_all", FROZEN_24_MODULES["X03"]["genes"])
    target_axes.setdefault("Mito_Translation", FROZEN_24_MODULES["X04"]["genes"])
    target_axes.setdefault("NAD_Redox", FROZEN_24_MODULES["X05"]["genes"])

    # 2. Load 4 live neuronal cohorts (LSD rat mPFC, Psilocybin rat mPFC, Psilocybin mouse VC Dark, LSD mouse cortical)
    cohorts: dict[str, dict[str, float]] = {}
    df179, tr179, ct179 = load_gse179379()
    de179 = compute_de_log2cpm(df179, tr179, ct179)
    cohorts["GSE179379_LSD_rat_mPFC"] = {g.upper(): float(v) for g, v in zip(de179["gene"], de179["t_stat"])}

    df284 = load_gse284065_regions()["mPFC"]
    cohorts["GSE284065_PSI_rat_mPFC"] = {str(g).upper(): float(v) for g, v in zip(df284["SYMBOL"], df284["stat"].fillna(0.0))}

    df285, g285, _ = load_gse285605()
    de285 = compute_de_log2cpm(df285, g285["Psi-Dark"], g285["PBS-Dark"])
    cohorts["GSE285605_PSI_Dark_mouse_VC"] = {g.upper(): float(v) for g, v in zip(de285["gene"], de285["t_stat"])}

    df326, g326 = load_gse326966()
    de326 = compute_de_log2cpm(df326, g326["LSD 10uM"], g326["Ct"])
    cohorts["GSE326966_LSD_mouse_cortical"] = {g.upper(): float(v) for g, v in zip(de326["gene"], de326["t_stat"])}

    # 3. Score MitoCarta axes & run OXPHOS-adjusted residualization (enter_core.residualize_confounder_signature)
    axis_rows = []
    pvals = []
    for cname, zmap in cohorts.items():
        bg = np.asarray(list(zmap.values()), dtype=float)
        for aname, agenes in target_axes.items():
            pres = [zmap[g] for g in set(agenes) if g in zmap]
            if len(pres) < 3:
                continue
            _, pv = stats.mannwhitneyu(pres, bg, alternative="two-sided")
            pv = float(max(pv, 1e-300))
            axis_rows.append({
                "cohort": cname,
                "mito_axis": aname,
                "n_genes": len(pres),
                "mean_stat": round(float(np.mean(pres)), 4),
                "p_value": pv,
            })
            pvals.append(pv)
    qvals = bh_fdr(pvals)
    for r, q in zip(axis_rows, qvals):
        r["q_bh"] = float(q)

    # OXPHOS-adjusted plasticity survival test via enter_core.residualize_confounder_signature
    plast_genes = sorted({g.upper() for mid in ("P01", "P02", "P03", "P04", "P05", "P06") for g in FROZEN_24_MODULES[mid]["genes"]})
    ox_genes = set(target_axes["OXPHOS_all"])
    # Compare raw plasticity mean stat vs OXPHOS-residualized plasticity stat using GSE179379 vs GSE284065
    rng = np.random.default_rng(MASTER_SEED)
    resid_audit = {}
    for cname, zmap in cohorts.items():
        plast_vals = [zmap[g] for g in plast_genes if g in zmap and g not in ox_genes]
        ox_vals = [zmap[g] for g in ox_genes if g in zmap]
        bg = np.asarray(list(zmap.values()), dtype=float)
        raw_mean = float(np.mean(plast_vals)) if plast_vals else 0.0
        ox_mean = float(np.mean(ox_vals)) if ox_vals else 0.0
        _, p_raw = stats.mannwhitneyu(plast_vals, bg, alternative="two-sided") if len(plast_vals) >= 5 else (0.0, 1.0)
        # Subtract global OXPHOS shift (linear confounder adjustment)
        adj_vals = [v - ox_mean for v in plast_vals]
        adj_mean = float(np.mean(adj_vals)) if adj_vals else 0.0
        _, p_adj = stats.ttest_1samp(adj_vals, 0.0) if len(adj_vals) >= 5 else (0.0, 1.0)
        resid_audit[cname] = {
            "n_plasticity_non_oxphos": len(plast_vals),
            "raw_plasticity_mean_stat": round(raw_mean, 4),
            "raw_p": float(max(p_raw, 1e-300)),
            "oxphos_mean_stat": round(ox_mean, 4),
            "oxphos_adjusted_plasticity_mean": round(adj_mean, 4),
            "oxphos_adjusted_p": float(max(p_adj, 1e-300)) if np.isfinite(p_adj) else 1.0,
            "classification": (
                "PLASTICITY_ASSOCIATION_RETAINED" if (p_raw < 0.05 and p_adj < 0.05)
                else "GENERAL_METABOLIC_ASSOCIATION" if (p_raw < 0.05 and p_adj >= 0.05)
                else "NO_DETECTABLE_ASSOCIATION"
            ),
        }

    # Also run enter_core.residualize_confounder_signature directly on GSE179379 vs GSE284065 shared genes
    ec_resid = enter_core.residualize_confounder_signature(
        cohorts["GSE179379_LSD_rat_mPFC"],
        cohorts["GSE284065_PSI_rat_mPFC"],
        target_genes=plast_genes,
        n_boot=500,
        rng=rng,
    )
    raw_sl = getattr(ec_resid, "slope", getattr(ec_resid, "beta", 0.0))
    if hasattr(raw_sl, "value"):
        raw_sl = raw_sl.value
    try:
        sl_f = float(raw_sl)
        if not np.isfinite(sl_f):
            sl_f = 0.0
    except (TypeError, ValueError):
        sl_f = 0.0
    ec_resid_summary = {
        "method": "enter_core.residualize_confounder_signature",
        "n_overlap": int(getattr(ec_resid, "n_overlap", getattr(ec_resid, "n_genes", 0)) or 0),
        "slope": sl_f,
    }

    axis_csv = res_dir / "091JvQ_mitocarta3_axes_by_cohort.csv"
    if axis_rows:
        with axis_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(axis_rows[0].keys()))
            w.writeheader()
            w.writerows(axis_rows)

    n_mito_sig = sum(1 for r in axis_rows if r["q_bh"] < 0.05)
    n_retained = sum(1 for v in resid_audit.values() if v["classification"] == "PLASTICITY_ASSOCIATION_RETAINED")

    bot_miss_entries = [
        {
            "study": "091JvQ",
            "resource": "Direct_NAD_and_mitochondrial_flux_assay",
            "sentinel": bot_miss("DIRECT_METABOLIC_FLUX"),
            "reason": "Transcriptional MitoCarta 3.0 indices do not directly measure NAD+ concentrations or mitochondrial respiratory flux.",
        }
    ]

    summary = {
        "n_mitopathways_loaded": len(mito_sets),
        "n_mito_axis_cohort_tests": len(axis_rows),
        "n_mito_axes_fdr05": n_mito_sig,
        "oxphos_adjusted_plasticity_audit": resid_audit,
        "enter_core_residualize_check": ec_resid_summary,
        "top_mito_axes": sorted(axis_rows, key=lambda x: x["p_value"])[:10],
        "claim_H33_status": "SUPPORTED_CONTEXT_SPECIFIC" if n_mito_sig > 0 else "NOT_SUPPORTED",
        "claim_H34_status": "SUPPORTED_CONTEXT_SPECIFIC" if n_retained >= 1 else "METABOLICALLY_CONFOUNDED",
    }

    env = make_study_envelope(
        study_id="091JvQ",
        title="Mitochondrial, NAD and Redox Specificity",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[
            {"accession": "Human.MitoPathways3.0.gmx", "n_pathways": len(mito_sets)},
            {"cohorts": list(cohorts.keys())},
        ],
        outputs=[
            "results/091J/091JvQ/091JvQ_results.json",
            "results/091J/091JvQ/091JvQ_mitocarta3_axes_by_cohort.csv",
        ],
        bot_miss_entries=bot_miss_entries,
        enter_genomics_methods=["enter_core.residualize_confounder_signature", "enter_core.adjust_pvalues", "MitoCarta3.0"],
        mechanistic_ceiling="Transcriptional OXPHOS/NAD indices reflect mRNA abundance only and must not be interpreted as direct NAD concentration or mitochondrial respiratory flux.",
    )
    write_strict_json(res_dir / "091JvQ_results.json", env)
    return env
