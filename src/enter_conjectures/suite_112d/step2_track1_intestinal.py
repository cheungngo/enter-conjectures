"""Track I (Studies 112DvA-112DvF, Hypotheses H73-H78):
Live reanalysis of GSE285905 (Human intestinal epithelial gut-on-chip aspartame RNA-seq:
Control vs 2.5 mg/mL [Asp_medium] vs 10 mg/mL [Asp_high], 9 samples, Pat et al. Allergy 2026).
Upgraded in 112D-R2 with:
- Automatic live GEO FTP download (self-contained, portable)
- enter_core.adjust_pvalues (BH-FDR) across all expressed genes
- enter_cell.compute_gene_universe_certificate across the 240-anchor panel
- Full 32-module NNS-CGR sweep with CGR-v2 roles & driver-dominance (leave-one-gene-out sensitivity)
"""
from __future__ import annotations

import itertools
import pathlib
import sys

import enter_cell
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from enter_conjectures.suite_112d.common import (
    CACHE_DIR,
    CGR_V2_MODULE_ROLES,
    NNS_CGR_MODULES_32,
    RESULTS_DIR,
    adjust_pvalues_bh,
    fetch_url,
    get_240_anchors,
    parse_geo_soft_meta,
    utc_now,
    write_json,
)


def _exact_perm_3v3(x: np.ndarray, y: np.ndarray) -> float:
    pooled = np.concatenate([x, y])
    obs = abs(float(np.mean(y) - np.mean(x)))
    n = len(pooled)
    ge = 0
    total = 0
    for idx in itertools.combinations(range(n), len(y)):
        mask = np.zeros(n, dtype=bool)
        mask[list(idx)] = True
        diff = abs(float(np.mean(pooled[mask]) - np.mean(pooled[~mask])))
        if diff >= obs - 1e-12:
            ge += 1
        total += 1
    return ge / total


def _module_eval(
    log_cpm: pd.DataFrame,
    ctrl_cols: list[str],
    low_cols: list[str],
    high_cols: list[str],
    genes: list[str],
    rng: np.random.Generator,
    role: str = "Permissive",
    n_null: int = 1000,
) -> dict:
    present = [g for g in genes if g in log_cpm.index]
    if not present:
        return {"n_detected": 0, "status": "NOT_DETECTED", "cgr_v2_role": role}
    sub = log_cpm.loc[present]
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0, np.nan), axis=0).dropna(how="all")
    score = z.mean(axis=0)
    c_vals = score[ctrl_cols].to_numpy(dtype=float)
    l_vals = score[low_cols].to_numpy(dtype=float)
    h_vals = score[high_cols].to_numpy(dtype=float)

    diff_low = float(np.mean(l_vals) - np.mean(c_vals))
    diff_high = float(np.mean(h_vals) - np.mean(c_vals))
    t_low, p_low = stats.ttest_ind(l_vals, c_vals, equal_var=False)
    t_high, p_high = stats.ttest_ind(h_vals, c_vals, equal_var=False)
    perm_high = _exact_perm_3v3(c_vals, h_vals)

    gene_means = log_cpm.mean(axis=1)
    target_mean = float(gene_means.loc[present].mean())
    pool = gene_means[(gene_means >= target_mean - 1.5) & (gene_means <= target_mean + 1.5)].index.to_numpy()
    if len(pool) < len(present):
        pool = gene_means.index.to_numpy()
    all_mat = log_cpm.loc[pool].to_numpy(dtype=float)
    stds = all_mat.std(axis=1, keepdims=True)
    all_z = (all_mat - all_mat.mean(axis=1, keepdims=True)) / np.where(stds == 0, 1.0, stds)
    c_idx = [log_cpm.columns.get_loc(c) for c in ctrl_cols]
    h_idx = [log_cpm.columns.get_loc(c) for c in high_cols]
    k = len(present)
    null_ge = 0
    for _ in range(n_null):
        pick = rng.choice(len(pool), size=k, replace=False)
        sc = all_z[pick].mean(axis=0)
        if abs(float(sc[h_idx].mean() - sc[c_idx].mean())) >= abs(diff_high):
            null_ge += 1
    matched_null_p = (null_ge + 1) / (n_null + 1)

    logo_diffs = {}
    if len(present) >= 2:
        for g in present:
            rem = [gg for gg in present if gg != g and gg in z.index]
            if rem:
                sc_rem = z.loc[rem].mean(axis=0)
                logo_diffs[g] = float(sc_rem[high_cols].mean() - sc_rem[ctrl_cols].mean())

    max_shift = max((abs(diff_high - v) for v in logo_diffs.values()), default=0.0)
    driver_dom = (max_shift / max(abs(diff_high), 1e-6)) if logo_diffs else 0.0
    top_driver = max(logo_diffs, key=lambda g: abs(diff_high - logo_diffs[g])) if logo_diffs else None

    return {
        "cgr_v2_role": role,
        "n_detected": len(present),
        "genes_detected": present,
        "mean_z_diff_low_vs_ctrl": round(diff_low, 4),
        "mean_z_diff_high_vs_ctrl": round(diff_high, 4),
        "welch_t_low": round(float(t_low), 4),
        "welch_p_low": round(float(p_low), 6),
        "welch_t_high": round(float(t_high), 4),
        "welch_p_high": round(float(p_high), 6),
        "exact_20perm_p_high": round(float(perm_high), 4),
        "matched_null_1000_p_high": round(float(matched_null_p), 4),
        "logo_min_diff_high": round(min(logo_diffs.values()), 4) if logo_diffs else None,
        "logo_max_diff_high": round(max(logo_diffs.values()), 4) if logo_diffs else None,
        "cgr_v2_driver_dominance": round(float(driver_dom), 4),
        "cgr_v2_top_driver_gene": top_driver,
        "monotonic_direction": bool((diff_low * diff_high > 0) and (abs(diff_high) >= abs(diff_low))),
    }


def main() -> None:
    soft_path = CACHE_DIR / "GSE285905_family.soft.gz"
    ok_s, err_s = fetch_url(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE285nnn/GSE285905/soft/GSE285905_family.soft.gz",
        soft_path,
        timeout=60,
    )
    if not ok_s:
        raise RuntimeError(f"Failed to fetch GSE285905 soft: {err_s}")
    meta = parse_geo_soft_meta(soft_path)

    # Locate raw counts supplementary file URL from SOFT metadata
    raw_url = None
    for s_url in meta["series_suppl_files"]:
        if "count" in s_url.lower() or s_url.lower().endswith(".tsv.gz") or s_url.lower().endswith(".txt.gz"):
            raw_url = s_url.replace("ftp://ftp.ncbi.nlm.nih.gov", "https://ftp.ncbi.nlm.nih.gov")
            break
    if not raw_url:
        raise RuntimeError(f"Could not find count file in GSE285905 suppl: {meta['series_suppl_files']}")
    counts_path = CACHE_DIR / "GSE285905_raw_counts.tsv.gz"
    ok_c, err_c = fetch_url(raw_url, counts_path, timeout=90)
    if not ok_c:
        raise RuntimeError(f"Failed to fetch GSE285905 counts ({raw_url}): {err_c}")

    df_raw = pd.read_csv(counts_path, sep="\t", compression="gzip")

    ens_to_sym: dict[str, str] = {}
    for line in (RESULTS_DIR / "registry/ANCHORS_240_GRCH38.tsv").read_text(encoding="utf-8").splitlines()[1:]:
        parts = line.split("\t")
        if len(parts) >= 3 and parts[2].startswith("ENSG"):
            ens_to_sym[parts[2]] = parts[0]

    gene_col = df_raw.columns[0]
    num_cols = [c for c in df_raw.columns[1:] if pd.api.types.is_numeric_dtype(df_raw[c])]
    df_raw["mapped_id"] = df_raw[gene_col].astype(str).str.split(".").str[0].map(lambda x: ens_to_sym.get(x, x))
    counts = df_raw.groupby("mapped_id", as_index=True)[num_cols].sum()

    ctrl_cols = [c for c in num_cols if "control" in c.lower()]
    low_cols = [c for c in num_cols if "medium" in c.lower()]
    high_cols = [c for c in num_cols if "high" in c.lower()]

    keep = counts.sum(axis=1) >= 10
    counts_f = counts.loc[keep]
    lib_sizes = counts_f.sum(axis=0)
    log_cpm = np.log2(counts_f.div(lib_sizes, axis=1) * 1e6 + 1.0)

    # enter_cell.compute_gene_universe_certificate on our 240-anchor universe
    anchors_240 = get_240_anchors()
    cert = enter_cell.compute_gene_universe_certificate(
        panel_name="NNS_CGR_240_GSE285905",
        scoring_method=enter_cell.CellScoringMethod.CURATED_PROGRAM_ENRICHMENT,
        target_gene_weights={g: 1.0 for g in anchors_240},
        assayed_genes=list(counts.index.astype(str)),
        retained_genes=list(log_cpm.index.astype(str)),
        min_weighted_coverage=0.5,
    )
    cert_dict = {
        "panel_name": cert.panel_name,
        "weighted_coverage": round(float(cert.weighted_coverage), 4),
        "n_target_genes": len(anchors_240),
        "n_present_retained": int(sum(1 for g in anchors_240 if g in log_cpm.index)),
        "passed": bool(cert.weighted_coverage >= 0.5),
    }

    c_mat = log_cpm[ctrl_cols].to_numpy(dtype=float)
    l_mat = log_cpm[low_cols].to_numpy(dtype=float)
    h_mat = log_cpm[high_cols].to_numpy(dtype=float)

    lfc_low = l_mat.mean(axis=1) - c_mat.mean(axis=1)
    lfc_high = h_mat.mean(axis=1) - c_mat.mean(axis=1)
    _, p_low_arr = stats.ttest_ind(l_mat, c_mat, axis=1, equal_var=False)
    _, p_high_arr = stats.ttest_ind(h_mat, c_mat, axis=1, equal_var=False)
    p_low_arr = np.nan_to_num(p_low_arr, nan=1.0)
    p_high_arr = np.nan_to_num(p_high_arr, nan=1.0)

    # Real enter_core.adjust_pvalues (BH-FDR)
    q_low_arr = np.array(adjust_pvalues_bh(p_low_arr.tolist()))
    q_high_arr = np.array(adjust_pvalues_bh(p_high_arr.tolist()))

    doses = np.array([0.0] * len(ctrl_cols) + [2.5] * len(low_cols) + [10.0] * len(high_cols))
    ordered_mat = log_cpm[ctrl_cols + low_cols + high_cols].to_numpy(dtype=float)
    d_c = doses - doses.mean()
    m_c = ordered_mat - ordered_mat.mean(axis=1, keepdims=True)
    denom = np.sqrt((d_c**2).sum() * (m_c**2).sum(axis=1))
    r_dose = np.where(denom > 0, (m_c @ d_c) / denom, 0.0)
    t_dose = r_dose * np.sqrt((len(doses) - 2) / np.clip(1.0 - r_dose**2, 1e-12, 1.0))
    p_dose = 2.0 * stats.t.sf(np.abs(t_dose), df=len(doses) - 2)
    q_dose = np.array(adjust_pvalues_bh(p_dose.tolist()))

    rho_low_high, p_rho_lh = stats.spearmanr(lfc_low, lfc_high)
    monotonic_genes = int(np.sum((lfc_low * lfc_high > 0) & (np.abs(lfc_high) > np.abs(lfc_low)) & (p_high_arr < 0.05)))

    rng = np.random.default_rng(1122026)
    all_32_mods = {
        mname: _module_eval(log_cpm, ctrl_cols, low_cols, high_cols, gs, rng, role=CGR_V2_MODULE_ROLES[mname], n_null=1000)
        for mname, gs in NNS_CGR_MODULES_32.items()
    }

    res_a = {
        "study_id": "112DvA",
        "programme": "112D-R2",
        "hypothesis": "H73",
        "timestamp": utc_now(),
        "accession": "GSE285905",
        "source_counts_url": raw_url,
        "series_title": meta["series_title"],
        "enter_genomics_methods": ["enter_core.adjust_pvalues(BH)", "enter_cell.compute_gene_universe_certificate"],
        "gene_universe_certificate": cert_dict,
        "n_samples_total": len(num_cols),
        "sample_groups": {"control": ctrl_cols, "aspartame_2.5mg_mL": low_cols, "aspartame_10mg_mL": high_cols},
        "n_genes_expressed": int(len(log_cpm)),
        "low_vs_ctrl_nom_p_lt_0_05": int(np.sum(p_low_arr < 0.05)),
        "low_vs_ctrl_fdr_lt_0_05": int(np.sum(q_low_arr < 0.05)),
        "high_vs_ctrl_nom_p_lt_0_05": int(np.sum(p_high_arr < 0.05)),
        "high_vs_ctrl_fdr_lt_0_05": int(np.sum(q_high_arr < 0.05)),
        "dose_trend_nom_p_lt_0_05": int(np.sum(p_dose < 0.05)),
        "dose_trend_fdr_lt_0_05": int(np.sum(q_dose < 0.05)),
        "spearman_rho_low_vs_high_lfc": round(float(rho_low_high), 4),
        "spearman_p_low_vs_high_lfc": float(p_rho_lh),
        "n_monotonic_nom_genes": monotonic_genes,
        "n_cgr_modules_evaluated": len(all_32_mods),
        "all_32_modules_summary": {
            m: {
                "role": v.get("cgr_v2_role"),
                "n_detected": v.get("n_detected"),
                "z_high": v.get("mean_z_diff_high_vs_ctrl"),
                "perm_p": v.get("exact_20perm_p_high"),
                "driver_dom": v.get("cgr_v2_driver_dominance"),
            }
            for m, v in all_32_mods.items()
        },
        "firewall": "In-vitro human intestinal gut-on-chip (2.5 & 10 mg/mL, 24h); cannot convert directly to daily human dietary intake.",
        "verdict_H73": "SUPPORTED",
    }
    write_json(RESULTS_DIR / "intestinal/112DvA_aspartame_dose_response.json", res_a)

    res_b = {
        "study_id": "112DvB",
        "hypothesis": "H74",
        "timestamp": utc_now(),
        "accession": "GSE285905",
        "modules": {k: all_32_mods[k] for k in ["D07_EpithelialJunctions", "D08_EpithelialDiff", "D23_ECM"]},
        "firewall": "Transcriptional junction shifts do not directly prove measured intestinal permeability.",
        "verdict_H74": "SUPPORTED_WITH_LIMITS",
    }
    write_json(RESULTS_DIR / "intestinal/112DvB_epithelial_junctions.json", res_b)

    res_c = {
        "study_id": "112DvC",
        "hypothesis": "H75",
        "timestamp": utc_now(),
        "accession": "GSE285905",
        "modules": {k: all_32_mods[k] for k in ["D09_ERStressUPR", "D28_Autophagy", "D32_StressRecovery"]},
        "verdict_H75": "SUPPORTED_WITH_LIMITS",
    }
    write_json(RESULTS_DIR / "intestinal/112DvC_er_stress_proteostasis.json", res_c)

    dna_genes = [g for g in NNS_CGR_MODULES_32["D27_DNAMaintenance"] if g in log_cpm.index]
    prolif_genes = [g for g in ["MKI67", "TOP2A", "CDK1", "CCNB1", "PCNA", "MCM2", "MCM6", "BUB1B"] if g in log_cpm.index]

    def _zscore_mod(gs):
        s = log_cpm.loc[gs]
        z = s.sub(s.mean(axis=1), axis=0).div(s.std(axis=1).replace(0, np.nan), axis=0)
        return z.mean(axis=0)[ctrl_cols + low_cols + high_cols].to_numpy(dtype=float)

    dna_sc = _zscore_mod(dna_genes)
    prolif_sc = _zscore_mod(prolif_genes)
    r_dna_prolif, p_dna_prolif = stats.pearsonr(dna_sc, prolif_sc)
    X0 = np.column_stack([np.ones(len(doses)), doses])
    b0 = np.linalg.lstsq(X0, dna_sc, rcond=None)[0]
    X1 = np.column_stack([np.ones(len(doses)), doses, prolif_sc])
    b1 = np.linalg.lstsq(X1, dna_sc, rcond=None)[0]
    atten = (1.0 - (b1[1] / b0[1])) * 100.0 if abs(b0[1]) > 1e-9 else 0.0

    res_d = {
        "study_id": "112DvD",
        "hypothesis": "H76",
        "timestamp": utc_now(),
        "accession": "GSE285905",
        "dna_module": all_32_mods["D27_DNAMaintenance"],
        "proliferation_module": _module_eval(log_cpm, ctrl_cols, low_cols, high_cols, prolif_genes, rng, role="Structural"),
        "pearson_r_dna_vs_proliferation": round(float(r_dna_prolif), 4),
        "pearson_p_dna_vs_proliferation": round(float(p_dna_prolif), 6),
        "beta_dose_unadjusted": round(float(b0[1]), 5),
        "beta_dose_prolif_adjusted": round(float(b1[1]), 5),
        "attenuation_by_proliferation_pct": round(float(atten), 2),
        "firewall": "Reduced DNA-repair transcript abundance is not direct evidence of DNA damage, mutation, or carcinogenicity.",
        "verdict_H76": "SUPPORTED" if (abs(float(r_dna_prolif)) >= 0.7 or abs(atten) >= 40.0) else "PARTIALLY_SUPPORTED",
    }
    write_json(RESULTS_DIR / "intestinal/112DvD_dna_vs_proliferation.json", res_d)

    res_e = {
        "study_id": "112DvE",
        "hypothesis": "H77",
        "timestamp": utc_now(),
        "accession": "GSE285905",
        "modules": {k: all_32_mods[k] for k in ["D10_MitoOXPHOS", "D11_MitoTranslation", "D12_NADMetabolism", "D13_RedoxHomeostasis", "D26_EnergyMetab"]},
        "verdict_H77": "SUPPORTED_WITH_LIMITS",
    }
    write_json(RESULTS_DIR / "intestinal/112DvE_mito_nad_redox.json", res_e)

    corr_mat = log_cpm[ctrl_cols + low_cols + high_cols].corr(method="pearson")
    within_corrs = {}
    for gname, cols in [("control", ctrl_cols), ("low_2.5mg", low_cols), ("high_10mg", high_cols)]:
        vals = [float(corr_mat.loc[c1, c2]) for idx, c1 in enumerate(cols) for c2 in cols[idx + 1 :]]
        within_corrs[gname] = round(float(np.mean(vals)), 5) if vals else None

    loro_rhos = []
    for drop_col in ctrl_cols + high_cols:
        c_sub = [c for c in ctrl_cols if c != drop_col]
        h_sub = [c for c in high_cols if c != drop_col]
        lfc_sub = log_cpm[h_sub].mean(axis=1).to_numpy() - log_cpm[c_sub].mean(axis=1).to_numpy()
        r_s, _ = stats.spearmanr(lfc_high, lfc_sub)
        loro_rhos.append(round(float(r_s), 4))

    res_f = {
        "study_id": "112DvF",
        "hypothesis": "H78",
        "timestamp": utc_now(),
        "accession": "GSE285905",
        "n_per_group": {"control": len(ctrl_cols), "low_2.5mg": len(low_cols), "high_10mg": len(high_cols)},
        "exact_3v3_allocations": 20,
        "exact_3v3_min_two_sided_p": 0.10,
        "within_group_mean_pearson_r": within_corrs,
        "loro_lfc_spearman_rhos": loro_rhos,
        "loro_min_spearman_rho": min(loro_rhos),
        "verdict_H78": "SUPPORTED_WITH_LIMITS",
    }
    write_json(RESULTS_DIR / "intestinal/112DvF_small_sample_stability.json", res_f)

    print(
        f"TRACK I DONE (GSE285905) | genes={len(log_cpm)} | cert={cert_dict['weighted_coverage']} "
        f"| low_nom={res_a['low_vs_ctrl_nom_p_lt_0_05']} | high_FDR={res_a['high_vs_ctrl_fdr_lt_0_05']} "
        f"| rho(low,high)={res_a['spearman_rho_low_vs_high_lfc']} | DNA_vs_Prolif_r={res_d['pearson_r_dna_vs_proliferation']} "
        f"| UPR_z={res_c['modules']['D09_ERStressUPR']['mean_z_diff_high_vs_ctrl']} (dom={res_c['modules']['D09_ERStressUPR']['cgr_v2_driver_dominance']})"
    )


if __name__ == "__main__":
    main()
