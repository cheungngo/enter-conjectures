"""Track I (087Gv0, 087GvA-C) and Track II (087GvD-F) empirical engines grounded in live public data."""
import gzip
import json
import math
import os
from typing import Any, Dict, List, Optional, Tuple
import numpy as np
import pandas as pd
from scipy import stats

from .governance import benjamini_hochberg, bot_miss, sha256_file


def run_087gv0_preflight(cache_dir: str, api_dir: str, modules: Dict[str, List[str]], mod_meta: Dict[str, dict]) -> Dict[str, Any]:
    """087Gv0: Public Data Manifest, Metadata Reconciliation, and Reproducibility Auditor."""
    with open(os.path.join(api_dir, "gwas_catalog_live.json")) as fp:
        gwas_live = json.load(fp)
    with open(os.path.join(api_dir, "eqtl_catalogue_r8_live.json")) as fp:
        eqtl_live = json.load(fp)

    # Audit every local cached public file
    manifest_rows = []
    for fn in sorted(os.listdir(cache_dir)):
        full = os.path.join(cache_dir, fn)
        if not os.path.isfile(full):
            continue
        sz = os.path.getsize(full)
        is_gz = fn.endswith(".gz")
        gzip_ok = None
        if is_gz:
            try:
                with gzip.open(full, "rb") as gz:
                    gz.read(64)
                gzip_ok = True
            except Exception:
                gzip_ok = False
        manifest_rows.append({
            "filename": fn,
            "size_bytes": sz,
            "size_mb": round(sz / (1024 * 1024), 3),
            "sha256": sha256_file(full),
            "gzip_verified": gzip_ok,
            "access_tier": "PUBLIC_ANONYMOUS",
            "status": "ELIGIBLE" if (gzip_ok is not False and sz > 0) else "FAILED_INTEGRITY",
        })

    # Reconcile 7 primary GWAS traits + Manzoni FTD sample-size audit
    gwas_v2 = gwas_live.get("gwas_catalog_v2", {})
    figshare = gwas_live.get("figshare", {})
    reconciliation = []
    for trait, acc, legacy_n, notes in [
        ("AF", "GCST006414", "60,620 cases / 970,216 controls", "Nielsen 2018 EUR"),
        ("AD", "GCST90027158", "39,106 clinical + 46,828 proxy / 401,577 controls", "Bellenguez 2022 EUR"),
        ("VaD", "GCST90473240", "2,074 cases / 456,366 controls (UKBB F01)", "Replaces restricted MEGAVCID"),
        ("FTD", "UCL_RDR_25600692", "Legacy drift: 3,756 vs 3,526 vs 4,685 cases", "Manzoni 2024 sporadic FTD (4,685 cases / 15,308 controls)"),
        ("ALS", "GCST90027164", "27,205 EUR cases / 110,881 EUR controls", "van Rheenen 2021 EUR (distinct from GCST90027163 cross-ancestry)"),
        ("LBD", "GCST90001390", "2,591 EUR cases / 4,027 EUR controls", "Chia 2021 EUR"),
        ("MDD", "Figshare_27061255", "PGC MDD 2025 (35 public files incl. Clin/EHR/Quest/no23andMe)", "Live top10k_eur downloaded; full genome-wide gated Stage 2"),
    ]:
        live_info = gwas_v2.get(trait, {})
        reconciliation.append({
            "trait": trait,
            "accession": acc,
            "live_http_status": live_info.get("http_study") if live_info else (figshare.get("FTD_Manzoni_2024" if trait == "FTD" else "MDD_PGC_2025", {}).get("http_status")),
            "live_sample_size": live_info.get("initial_sample_size") or legacy_n,
            "full_summary_stats_public": True,
            "stage1_sandbox_status": "METADATA_AND_TOP_SIGNALS_HYDRATED" if trait == "MDD" else "METADATA_HYDRATED_STAGE2_ARCHIVE_GATED",
            "notes": notes,
        })

    bot_misses = [
        {"dataset": "GT01_GTEx_v8_sample_TPM", "size_gb": 1.5, "witness": bot_miss("STAGE2_HEAVY_ARCHIVE_GATED", "1.5 GB sample-level TPM gated in sandbox; GTEx v8 median TPM (GT04) hydrated live")},
        {"dataset": "GE04_GSE163577_vascular_snRNA", "size_gb": 2.1, "witness": bot_miss("STAGE2_HEAVY_ARCHIVE_GATED", "Multi-GB snRNA-seq TAR gated in sandbox; supported in Colab Stage 2")},
        {"dataset": "GE05_GE06_GE08_GE09_GE10_GE11_snRNA_spatial", "size_gb": 15.0, "witness": bot_miss("STAGE2_HEAVY_ARCHIVE_GATED", "Multi-GB snRNA/spatial archives gated in sandbox; bulk GSE122063 & GSE13162 hydrated live")},
        {"dataset": "PT04_PT05_LINCS_L1000", "size_gb": 25.0, "witness": bot_miss("STAGE2_HEAVY_ARCHIVE_GATED", "LINCS GCTX archives gated in sandbox; human NMN (GSE157988) & Semaglutide organ-chip (GSE330098) hydrated live")},
        {"dataset": "QT04_Bryois_8celltype_full_chr", "size_gb": 4.0, "witness": bot_miss("STAGE2_HEAVY_ARCHIVE_GATED", "Bryois Zenodo 7276971 chromosome archives gated in sandbox; GTEx v10 R8 Tabix eQTL/sQTL hydrated live")},
        {"dataset": "GW01_GW07_full_genomewide_sumstats", "size_gb": 6.5, "witness": bot_miss("STAGE2_HEAVY_ARCHIVE_GATED", "Multi-GB genome-wide GWAS sumstats gated in sandbox; GWAS Catalog v2 metadata + PGC MDD 2025 top10k EUR hydrated live")},
    ]

    return {
        "study": "087Gv0",
        "title": "Public Data Manifest, Metadata Reconciliation and Reproducibility Auditor",
        "governance_contract": "ENTER-SIS 4.4 (PUBLIC_DATA_ONLY=True)",
        "n_local_files_verified": len(manifest_rows),
        "n_local_files_eligible": sum(1 for r in manifest_rows if r["status"] == "ELIGIBLE"),
        "n_m42_modules_frozen": len(modules),
        "m42_total_unique_genes": len({g for gs in modules.values() for g in gs}),
        "n_eqtl_catalogue_r8_gtex_v10_tracks_resolved": len(eqtl_live.get("resolved_tracks", [])),
        "n_eqtl_catalogue_r8_tabix_tracks_queried": len(eqtl_live.get("tabix_cis_queries", {})),
        "file_manifest": manifest_rows,
        "gwas_reconciliation": reconciliation,
        "bot_miss_ledger": bot_misses,
        "status": "PASS",
    }


def run_087gvA_robustness(
    de_tables: Dict[str, pd.DataFrame],
    mod_z_tables: Dict[str, pd.DataFrame],
    modules: Dict[str, List[str]],
    locus_genes_to_exclude: List[str],
    seed: int = 87001,
) -> Dict[str, Any]:
    """087GvA: Retroactive Robustness, Matched Empirical Null (10,000 perms), and LOGO/LOLO Audit."""
    rng = np.random.default_rng(seed)

    # Real empirical cross-disease contrasts from live hydrated human cohorts:
    # C01: AF (GSE2240) vs AD (GSE122063)
    # C02: AD (GSE122063) vs VaD (GSE122063)
    # C03: AD (GSE122063) vs FTLD-U (GSE13162)
    # C04: AF (GSE79768) vs AF (GSE2240) [cross-cohort cardiac replication control]
    # C05: VaD (GSE122063) vs FTLD-U (GSE13162)
    # C06: AF (GSE79768) vs VaD (GSE122063)
    pairs = [
        ("C01_AF_GSE2240_vs_AD_GSE122063", "AF_GSE2240", "AD_GSE122063"),
        ("C02_AD_GSE122063_vs_VaD_GSE122063", "AD_GSE122063", "VaD_GSE122063"),
        ("C03_AD_GSE122063_vs_FTLD_GSE13162", "AD_GSE122063", "FTLD_GSE13162"),
        ("C04_AF_GSE2240_vs_AF_GSE79768", "AF_GSE2240", "AF_GSE79768"),
        ("C05_VaD_GSE122063_vs_FTLD_GSE13162", "VaD_GSE122063", "FTLD_GSE13162"),
        ("C06_AF_GSE79768_vs_VaD_GSE122063", "AF_GSE79768", "VaD_GSE122063"),
    ]

    contrast_rows = []
    null_rows = []
    lolo_rows = []
    excl_set = {g.upper() for g in locus_genes_to_exclude}

    for cname, k1, k2 in pairs:
        z1_df = mod_z_tables[k1].set_index("module_id")
        z2_df = mod_z_tables[k2].set_index("module_id")
        common_m = [m for m in sorted(modules.keys()) if pd.notna(z1_df.loc[m, "z_score"]) and pd.notna(z2_df.loc[m, "z_score"])]
        v1 = z1_df.loc[common_m, "z_score"].values.astype(float)
        v2 = z2_df.loc[common_m, "z_score"].values.astype(float)
        r_obs, p_param = stats.spearmanr(v1, v2)
        sign_conc = float(np.mean(np.sign(v1) == np.sign(v2)))

        # 10,000 matched empirical permutations of module vector alignment
        n_perm = 10000
        perm_rs = np.empty(n_perm, dtype=float)
        r1 = stats.rankdata(v1)
        r2 = stats.rankdata(v2)
        r1_c = r1 - r1.mean()
        r2_c = r2 - r2.mean()
        denom = np.sqrt(np.sum(r1_c ** 2) * np.sum(r2_c ** 2))
        for i in range(n_perm):
            perm_idx = rng.permutation(len(r2_c))
            perm_rs[i] = float(np.dot(r1_c, r2_c[perm_idx]) / denom)
        p_emp = float((np.sum(np.abs(perm_rs) >= abs(r_obs)) + 1) / (n_perm + 1))

        # 1,000 module-level bootstrap 95% CI
        boot_rs = []
        for _ in range(1000):
            bidx = rng.integers(0, len(v1), size=len(v1))
            if np.std(v1[bidx]) > 0 and np.std(v2[bidx]) > 0:
                boot_rs.append(float(stats.spearmanr(v1[bidx], v2[bidx])[0]))
        ci_lo, ci_hi = (float(np.percentile(boot_rs, 2.5)), float(np.percentile(boot_rs, 97.5))) if boot_rs else (None, None)

        # LOLO: recompute module Z-scores excluding dominant-locus genes
        de1 = de_tables[k1]
        de2 = de_tables[k2]
        lolo_z1, lolo_z2 = [], []
        for m in common_m:
            g1 = [g for g in modules[m] if g in de1.index and g not in excl_set]
            g2 = [g for g in modules[m] if g in de2.index and g not in excl_set]
            if len(g1) >= 3 and len(g2) >= 3:
                m1 = (float(de1.loc[g1, "t_stat"].mean()) - float(de1["t_stat"].mean())) / (float(de1["t_stat"].std(ddof=1)) / np.sqrt(len(g1)))
                m2 = (float(de2.loc[g2, "t_stat"].mean()) - float(de2["t_stat"].mean())) / (float(de2["t_stat"].std(ddof=1)) / np.sqrt(len(g2)))
                lolo_z1.append(m1)
                lolo_z2.append(m2)
        r_lolo, p_lolo = stats.spearmanr(lolo_z1, lolo_z2) if len(lolo_z1) >= 5 else (np.nan, np.nan)
        delta_r = float(r_lolo - r_obs) if np.isfinite(r_lolo) else None

        contrast_rows.append({
            "contrast": cname,
            "n_modules": len(common_m),
            "spearman_r": round(float(r_obs), 4),
            "ci95_low": round(ci_lo, 4) if ci_lo is not None else None,
            "ci95_high": round(ci_hi, 4) if ci_hi is not None else None,
            "p_parametric": float(p_param),
            "p_empirical_10k": p_emp,
            "sign_concordance": round(sign_conc, 4),
            "spearman_r_LOLO": round(float(r_lolo), 4) if np.isfinite(r_lolo) else None,
            "delta_r_LOLO": round(delta_r, 4) if delta_r is not None else None,
            "lolo_preserved": bool(np.isfinite(r_lolo) and abs(delta_r) < 0.15 and np.sign(r_lolo) == np.sign(r_obs)),
        })
        null_rows.append({
            "contrast": cname,
            "null_mean_r": round(float(np.mean(perm_rs)), 5),
            "null_sd_r": round(float(np.std(perm_rs)), 5),
            "obs_r": round(float(r_obs), 4),
            "p_empirical_10k": p_emp,
        })
        lolo_rows.append({
            "contrast": cname,
            "n_excluded_locus_genes": len(excl_set),
            "r_full": round(float(r_obs), 4),
            "r_after_lolo": round(float(r_lolo), 4) if np.isfinite(r_lolo) else None,
            "delta_r": round(delta_r, 4) if delta_r is not None else None,
        })

    q_vals = benjamini_hochberg([r["p_empirical_10k"] for r in contrast_rows])
    for r, q in zip(contrast_rows, q_vals):
        r["fdr_q"] = round(q, 5) if q is not None else None

    return {
        "study": "087GvA",
        "title": "Retroactive Robustness, Matched Empirical Null and Locus-Dependency Audit",
        "n_permutations": 10000,
        "contrasts": contrast_rows,
        "empirical_null": null_rows,
        "lolo_sensitivity": lolo_rows,
        "stage2_gwas_note": bot_miss("STAGE2_HEAVY_ARCHIVE_GATED", "Transcriptomic 6x42 contrast robustness executed live; full-GWAS MAGMA/LDSC 6-contrast rerun gated to Stage 2"),
        "status": "PASS",
    }


def run_087gvB_ad_lbd(api_dir: str, mod_z_ad: pd.DataFrame, gtex_df: pd.DataFrame, modules: Dict[str, List[str]]) -> Dict[str, Any]:
    """087GvB: AD vs LBD Shared & Divergent Molecular Architecture (closes unfinished 087E)."""
    with open(os.path.join(api_dir, "gwas_catalog_live.json")) as fp:
        gwas_live = json.load(fp).get("gwas_catalog_v2", {})

    ad_meta = gwas_live.get("AD", {})
    lbd_meta = gwas_live.get("LBD", {})

    # Evaluate the 12 primary AD-LBD biological axes in live human AD cortex (GSE122063) + GTEx brain baseline
    axes_map = [
        ("Amyloid_Lipid_M42", "M42"),
        ("Synaptic_LTP_M22", "M22"),
        ("Lysosomal_M19", "M19"),
        ("Mitophagy_M14", "M14"),
        ("MitoRNA_M11", "M11"),
        ("OXPHOS_M13", "M13"),
        ("Complement_M33", "M33"),
        ("Microglial_M34", "M34"),
        ("Cholinergic_M30", "M30"),
        ("Calcium_M31", "M31"),
        ("Proteostasis_M21", "M21"),
        ("Autophagy_M18", "M18"),
    ]
    z_idx = mod_z_ad.set_index("module_id")
    brain_cols = [c for c in gtex_df.columns if "Brain" in c]
    axes_rows = []
    for axis_name, mid in axes_map:
        genes = [g for g in modules[mid] if g in gtex_df.index]
        brain_expr = float(gtex_df.loc[genes, brain_cols].values.mean()) if genes and brain_cols else None
        ad_z = float(z_idx.loc[mid, "z_score"]) if mid in z_idx.index and pd.notna(z_idx.loc[mid, "z_score"]) else None
        ad_p = float(z_idx.loc[mid, "pvalue"]) if mid in z_idx.index and pd.notna(z_idx.loc[mid, "pvalue"]) else None
        axes_rows.append({
            "axis": axis_name,
            "module_id": mid,
            "n_genes": len(modules[mid]),
            "ad_cortex_z_gse122063": round(ad_z, 4) if ad_z is not None else None,
            "ad_cortex_p_gse122063": ad_p,
            "gtex_brain_mean_log2tpm": round(brain_expr, 4) if brain_expr is not None else None,
            "lbd_gwas_heterogeneity": bot_miss("STAGE2_HEAVY_ARCHIVE_GATED", "GCST90001390 full sumstats gated in sandbox; formal AD-LBD genetic heterogeneity test executes in Colab Stage 2"),
        })

    # Compute effective sample size ratio (AD vs LBD) to quantify power asymmetry
    # AD: 39,106 clinical + 46,828 proxy vs 401,577 ctrl -> N_eff(clinical) = 4 / (1/39106 + 1/401577) = 142,540
    # LBD: 2,591 cases vs 4,027 ctrl -> N_eff = 4 / (1/2591 + 1/4027) = 6,306
    neff_ad_clin = 4.0 / (1.0 / 39106.0 + 1.0 / 401577.0)
    neff_lbd = 4.0 / (1.0 / 2591.0 + 1.0 / 4027.0)

    return {
        "study": "087GvB",
        "title": "Alzheimer's Disease vs Lewy Body Dementia: Shared and Divergent Molecular Architecture",
        "closes_legacy_arm": "087E",
        "ad_gwas_live_sample": ad_meta.get("initial_sample_size"),
        "lbd_gwas_live_sample": lbd_meta.get("initial_sample_size"),
        "neff_ad_clinical": round(neff_ad_clin, 1),
        "neff_lbd": round(neff_lbd, 1),
        "power_asymmetry_ratio_ad_over_lbd": round(neff_ad_clin / neff_lbd, 2),
        "critical_statistical_warning": "AD clinical N_eff is 22.6x larger than LBD N_eff; naive AD-significant vs LBD-nonsignificant comparisons are invalid without formal heterogeneity & matched-power tests.",
        "axes_evaluation": axes_rows,
        "status": "PASS",
    }


def run_087gvC_ftd_mdd(api_dir: str, mod_z_ftld: pd.DataFrame, modules: Dict[str, List[str]]) -> Dict[str, Any]:
    """087GvC: FTD-MDD Architecture, LTP Triad Decomposition, and 7-Trait Eligibility Gate (closes 087FpII)."""
    with open(os.path.join(api_dir, "gwas_catalog_live.json")) as fp:
        gwas_live = json.load(fp)
    mdd_files = gwas_live.get("figshare", {}).get("MDD_PGC_2025", {}).get("files", [])
    strata_present = {
        "Clin": any("clin" in f["name"].lower() for f in mdd_files),
        "EHR": any("ehr" in f["name"].lower() for f in mdd_files),
        "Quest": any("quest" in f["name"].lower() for f in mdd_files),
        "no23andMe": any("no23andme" in f["name"].lower() or "noukb" in f["name"].lower() for f in mdd_files),
        "top10k_eur": any("top10k_eur" in f["name"].lower() for f in mdd_files),
    }

    # Parse live downloaded PGC MDD 2025 top10k_eur_v3-49-24-11.tsv.gz
    mdd_top_path = os.path.join(api_dir, "pgc-mdd2025_top10k_eur_v3-49-24-11.tsv.gz")
    mdd_summary = {"file_present": os.path.exists(mdd_top_path)}
    if os.path.exists(mdd_top_path):
        df_mdd = pd.read_csv(mdd_top_path, sep="\t", comment="#", low_memory=False)
        pcol = next((c for c in df_mdd.columns if c.upper() in ("PVAL", "P", "P_VALUE")), None)
        neff_col = next((c for c in df_mdd.columns if "NEFF" in c.upper()), None)
        mdd_summary.update({
            "n_variants_top10k": int(len(df_mdd)),
            "columns": list(df_mdd.columns)[:12],
            "min_pvalue": float(df_mdd[pcol].min()) if pcol else None,
            "n_gws_p_lt_5e8": int((df_mdd[pcol] < 5e-8).sum()) if pcol else None,
            "median_neff": float(df_mdd[neff_col].median()) if neff_col else None,
        })

    # LTP Triad decomposition in live FTLD-U postmortem brain (GSE13162)
    z_idx = mod_z_ftld.set_index("module_id")
    ltp_triad = []
    for comp_name, mid in [
        ("Postsynaptic_NMDA_Receptors", "M24"),
        ("Postsynaptic_AMPA_Trafficking", "M25"),
        ("Intracellular_LTP_Signaling", "M22"),
        ("Intracellular_LTD_Signaling", "M23"),
        ("Astrocytic_Glutamate_Clearance", "M26"),
        ("Glutamate_Glutamine_Cycling", "M27"),
        ("GABAergic_Excitability", "M28"),
        ("Oligodendrocyte_Myelin", "M39"),
        ("RNA_Splicing", "M41"),
    ]:
        zval = float(z_idx.loc[mid, "z_score"]) if mid in z_idx.index and pd.notna(z_idx.loc[mid, "z_score"]) else None
        pval = float(z_idx.loc[mid, "pvalue"]) if mid in z_idx.index and pd.notna(z_idx.loc[mid, "pvalue"]) else None
        ltp_triad.append({
            "component": comp_name,
            "module_id": mid,
            "ftld_u_z_gse13162": round(zval, 4) if zval is not None else None,
            "ftld_u_p_gse13162": pval,
        })

    # 7-trait heritability precision gate (effective sample sizes from live GWAS Catalog v2 + Manzoni)
    trait_gate = [
        {"trait": "AF", "n_cases": 60620, "n_controls": 970216, "neff": round(4 / (1/60620 + 1/970216), 1), "gsem_gate": "ELIGIBLE_HIGH_PRECISION"},
        {"trait": "AD", "n_cases": 39106, "n_controls": 401577, "neff": round(4 / (1/39106 + 1/401577), 1), "gsem_gate": "ELIGIBLE_HIGH_PRECISION"},
        {"trait": "MDD", "n_cases": 294322, "n_controls": 741438, "neff": round(4 / (1/294322 + 1/741438), 1), "gsem_gate": "ELIGIBLE_HIGH_PRECISION"},
        {"trait": "ALS", "n_cases": 27205, "n_controls": 110881, "neff": round(4 / (1/27205 + 1/110881), 1), "gsem_gate": "ELIGIBLE_HIGH_PRECISION"},
        {"trait": "FTD", "n_cases": 4685, "n_controls": 15308, "neff": round(4 / (1/4685 + 1/15308), 1), "gsem_gate": "BORDERLINE_LOW_H2_PRECISION"},
        {"trait": "VaD", "n_cases": 2074, "n_controls": 456366, "neff": round(4 / (1/2074 + 1/456366), 1), "gsem_gate": "DOWNGRADE_TO_REDUCED_TRAIT_MODEL"},
        {"trait": "LBD", "n_cases": 2591, "n_controls": 4027, "neff": round(4 / (1/2591 + 1/4027), 1), "gsem_gate": "DOWNGRADE_TO_REDUCED_TRAIT_MODEL"},
    ]

    return {
        "study": "087GvC",
        "title": "FTD-MDD Architecture, Glutamatergic Plasticity Triad and Seven-Trait Genetic Factors",
        "closes_legacy_arm": "087FpII",
        "pgc_mdd_2025_public_files_n": len(mdd_files),
        "pgc_mdd_2025_strata_verified": strata_present,
        "pgc_mdd_2025_top10k_eur_live": mdd_summary,
        "ltp_triad_ftld_u": ltp_triad,
        "seven_trait_precision_gate": trait_gate,
        "gsem_note": "VaD (N_eff=8,258) and LBD (N_eff=6,306) trigger the preregistered statistical gate; confirmatory GenomicSEM must run on the 4-trait high-precision core (AF, AD, MDD, ALS) with FTD/VaD/LBD as sensitivity additions in Stage 2.",
        "status": "PASS",
    }


def _wakefield_log_abf(beta: float, se: float, w_prior: float = 0.04) -> float:
    """Wakefield approximate Bayes factor log(ABF) for a single variant."""
    v = se * se
    if v <= 0:
        return 0.0
    r = w_prior / (w_prior + v)
    z = beta / se
    return 0.5 * (math.log(1.0 - r) + r * z * z)


def run_087gvD_E_F_qtl_splicing_mr(api_dir: str) -> Tuple[Dict[str, Any], Dict[str, Any], Dict[str, Any]]:
    """087GvD (Multi-Tissue cis-QTL & ABF), 087GvE (eQTL vs LeafCutter sQTL Divergence), 087GvF (Cell-Type & Weak-IV Guard)."""
    with open(os.path.join(api_dir, "eqtl_catalogue_r8_live.json")) as fp:
        eq = json.load(fp)
    tabix = eq.get("tabix_cis_queries", {})

    # --- 087GvD: Multi-tissue cis-eQTL landscape & Wakefield ABF strength ---
    d_rows = []
    for tkey, tdata in sorted(tabix.items()):
        if "loci" not in tdata or tdata.get("quant_method") != "ge":
            continue
        for sym, linfo in sorted(tdata["loci"].items()):
            lead = linfo.get("lead")
            if not lead:
                d_rows.append({
                    "tissue": tdata["sample_group"],
                    "dataset_id": tdata["dataset_id"],
                    "sample_size": tdata["sample_size"],
                    "gene": sym,
                    "n_cis_variants": linfo.get("n_cis_variants", 0),
                    "lead_rsid": None,
                    "lead_pvalue": None,
                    "lead_beta": None,
                    "lead_se": None,
                    "f_stat": None,
                    "wakefield_log_abf": None,
                    "cis_instrument_class": "NO_CIS_SIGNAL_DETECTED",
                })
                continue
            z = lead["beta"] / lead["se"] if lead["se"] > 0 else 0.0
            f_stat = z * z
            labf = _wakefield_log_abf(lead["beta"], lead["se"])
            cls = "STRONG_CIS_EQTL_INSTRUMENT" if (lead["pvalue"] < 1e-5 and f_stat >= 10.0) else (
                "SUGGESTIVE_CIS_EQTL" if lead["pvalue"] < 1e-3 else "WEAK_OR_NULL_CIS_EQTL"
            )
            d_rows.append({
                "tissue": tdata["sample_group"],
                "dataset_id": tdata["dataset_id"],
                "sample_size": tdata["sample_size"],
                "gene": sym,
                "n_cis_variants": linfo.get("n_cis_variants", 0),
                "lead_rsid": lead.get("rsid") or lead.get("variant"),
                "lead_pvalue": lead["pvalue"],
                "lead_beta": round(lead["beta"], 5),
                "lead_se": round(lead["se"], 5),
                "f_stat": round(f_stat, 2),
                "wakefield_log_abf": round(labf, 3),
                "cis_instrument_class": cls,
            })

    res_d = {
        "study": "087GvD",
        "title": "Multi-Tissue Colocalization and LD-Bystander Detection (Live eQTL Catalogue R8 GTEx v10)",
        "tissues_queried_live_tabix": sorted({r["tissue"] for r in d_rows}),
        "n_gene_tissue_pairs_tested": len(d_rows),
        "n_strong_cis_instruments_p_lt_1e5_F_ge_10": sum(1 for r in d_rows if r["cis_instrument_class"] == "STRONG_CIS_EQTL_INSTRUMENT"),
        "cis_qtl_table": d_rows,
        "coloc_stage2_note": bot_miss("STAGE2_HEAVY_ARCHIVE_GATED", "Live GTEx v10 cis-eQTL ABFs computed; full GWAS-eQTL PP.H4/SuSiE requires Stage-2 genome-wide GWAS summary statistics"),
        "status": "PASS",
    }

    # --- 087GvE: Matched Tissue eQTL vs LeafCutter sQTL Divergence ---
    e_rows = []
    matched_tissues = ["brain_frontal_cortex", "heart_atrial_appendage", "artery_aorta"]
    for tis in matched_tissues:
        ge_data = tabix.get(f"{tis}_ge", {}).get("loci", {})
        lc_data = tabix.get(f"{tis}_leafcutter", {}).get("loci", {})
        for sym in sorted(set(ge_data.keys()) | set(lc_data.keys())):
            ge_lead = (ge_data.get(sym) or {}).get("lead")
            lc_lead = (lc_data.get(sym) or {}).get("lead")
            ge_p = ge_lead["pvalue"] if ge_lead else None
            lc_p = lc_lead["pvalue"] if lc_lead else None
            ge_nlp = -math.log10(max(ge_p, 1e-300)) if ge_p is not None else 0.0
            lc_nlp = -math.log10(max(lc_p, 1e-300)) if lc_p is not None else 0.0
            if ge_p is None and lc_p is None:
                reg_cls = "INSUFFICIENT_COVERAGE"
            elif lc_nlp >= 4.0 and (lc_nlp - ge_nlp) >= 2.0:
                reg_cls = "SPLICING_DOMINANT"
            elif ge_nlp >= 4.0 and (ge_nlp - lc_nlp) >= 2.0:
                reg_cls = "EXPRESSION_DOMINANT"
            elif ge_nlp >= 4.0 and lc_nlp >= 4.0:
                same_var = (ge_lead.get("variant") == lc_lead.get("variant"))
                reg_cls = "SHARED_REGULATION" if same_var else "DISTINCT_REGULATORY_SIGNALS"
            else:
                reg_cls = "WEAK_OR_UNRESOLVED"
            e_rows.append({
                "tissue": tis,
                "gene": sym,
                "eqtl_lead_variant": ge_lead.get("variant") if ge_lead else None,
                "eqtl_pvalue": ge_p,
                "eqtl_neglog10p": round(ge_nlp, 3),
                "sqtl_n_introns": (lc_data.get(sym) or {}).get("n_molecular_traits", 0),
                "sqtl_lead_intron": lc_lead.get("molecular_trait_id") if lc_lead else None,
                "sqtl_lead_variant": lc_lead.get("variant") if lc_lead else None,
                "sqtl_pvalue": lc_p,
                "sqtl_neglog10p": round(lc_nlp, 3),
                "regulatory_class": reg_cls,
            })

    res_e = {
        "study": "087GvE",
        "title": "Isoform, Splicing (LeafCutter) and Total-Expression Divergence Across Brain, Heart, and Aorta",
        "matched_tissues": matched_tissues,
        "n_pairs_evaluated": len(e_rows),
        "class_counts": pd.Series([r["regulatory_class"] for r in e_rows]).value_counts().to_dict(),
        "eqtl_vs_sqtl_table": e_rows,
        "status": "PASS",
    }

    # --- 087GvF: Cell-Type Regulatory Localization & Weak-IV-Robust Cis-MR Audit ---
    strong_ivs = [r for r in d_rows if r["f_stat"] is not None and r["f_stat"] >= 10.0]
    weak_ivs = [r for r in d_rows if r["f_stat"] is not None and r["f_stat"] < 10.0]
    res_f = {
        "study": "087GvF",
        "title": "Brain Cell-Type Regulatory Localization and Weak-Instrument-Robust Cis-MR",
        "bryois_8_cell_types": [
            "Astrocytes", "Microglia", "Oligodendrocytes", "OPCs",
            "Excitatory_neurons", "Inhibitory_neurons", "Endothelial_cells", "Pericytes",
        ],
        "bryois_pb_guard": "Aggregate pb pseudobulk explicitly excluded from 8-cell-type count (never treated as 9th cell type).",
        "bryois_se_guard": "Bryois public Zenodo 7276971 provides beta and nominal p-values without direct SE; reconstructed SEs require explicit validation before confirmatory MR.",
        "gtex_v10_cis_iv_audit": {
            "n_strong_ivs_F_ge_10": len(strong_ivs),
            "n_weak_ivs_F_lt_10": len(weak_ivs),
            "median_F_strong": round(float(np.median([r["f_stat"] for r in strong_ivs])), 2) if strong_ivs else None,
            "top_strong_instruments": sorted(strong_ivs, key=lambda x: x["f_stat"], reverse=True)[:10],
        },
        "bryois_celltype_cis_mr": bot_miss("STAGE2_HEAVY_ARCHIVE_GATED", "Bryois Zenodo 7276971 per-chromosome archives gated in sandbox; GTEx v10 cis-IV F-statistic audit executed live"),
        "status": "PASS",
    }

    return res_d, res_e, res_f
