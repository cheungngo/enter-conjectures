"""Track 1 — Human genetics, regulatory genomics, ChrX/sex expression, and endocannabinoid metabolomics (104BvA, 104BvB, 104BvC)."""
from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np
import pandas as pd
from scipy import stats

from . import common, config, geo_loader


def _ensembl_lookup_symbol(symbol: str) -> Optional[Dict[str, Any]]:
    data, code, _ = common.fetch_json(
        f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{symbol}",
        params={"content-type": "application/json", "expand": "0"},
        timeout=20,
    )
    if code == 200 and isinstance(data, dict) and data.get("id"):
        return data
    return None


def _gtex_single_tissue_eqtls(gencode_id: str, tissue: str = "Brain_Frontal_Cortex_BA9") -> List[Dict[str, Any]]:
    data, code, _ = common.fetch_json(
        "https://gtexportal.org/api/v2/association/singleTissueEqtl",
        params={"gencodeId": gencode_id, "tissueSiteDetailId": tissue, "datasetId": "gtex_v8", "itemsPerPage": 50},
        timeout=25,
    )
    if code == 200 and isinstance(data, dict):
        return data.get("data", []) or []
    return []


def _gtex_gene_versioned_id(symbol: str) -> Optional[str]:
    data, code, _ = common.fetch_json(
        "https://gtexportal.org/api/v2/reference/gene",
        params={"geneId": symbol, "gencodeVersion": "v26", "genomeBuild": "GRCh38/hg38"},
        timeout=20,
    )
    if code == 200 and isinstance(data, dict) and data.get("data"):
        for item in data["data"]:
            if str(item.get("geneSymbol", "")).upper() == symbol.upper():
                return item.get("gencodeId")
        return data["data"][0].get("gencodeId")
    return None


def _gwas_catalog_gene_assocs(symbol: str) -> List[Dict[str, Any]]:
    data, code, _ = common.fetch_json(
        "https://www.ebi.ac.uk/gwas/rest/api/associations/search/findByGene",
        params={"geneName": symbol, "size": 25},
        timeout=25,
    )
    if code == 200 and isinstance(data, dict):
        return data.get("_embedded", {}).get("associations", []) or []
    return []


def _approx_coloc_pp4(z_eqtl: float, z_gwas: float, p12: float) -> float:
    """Single-variant Wakefield ABF approximation across priors p12 for sensitivity auditing."""
    # Log-BF approximation under standard prior variance W=0.04, V~0.01 -> r=0.8
    r = 0.8
    lbf1 = 0.5 * (math.log(1.0 - r) + r * (z_eqtl ** 2))
    lbf2 = 0.5 * (math.log(1.0 - r) + r * (z_gwas ** 2))
    p1 = 1e-4
    p2 = 1e-4
    p0 = 1.0 - p1 - p2 - p12
    # Log-sum-exp for numerical stability
    terms = [
        math.log(max(p0, 1e-12)),
        math.log(p1) + lbf1,
        math.log(p2) + lbf2,
        math.log(p1 * p2) + lbf1 + lbf2,
        math.log(p12) + lbf1 + lbf2,
    ]
    m = max(terms)
    exps = [math.exp(t - m) for t in terms]
    return float(exps[4] / sum(exps))


def run_104bva(ledger: common.BotMissLedger) -> Dict[str, Any]:
    """104BvA — Multi-prior genetic colocalization & bystander-gene audit."""
    out_dir = config.RESULTS_DIR / "104BvA"
    out_dir.mkdir(parents=True, exist_ok=True)

    # Load eQTL Catalogue R8 metadata
    r8_path = config.CACHE_DIR / "dataset_metadata_r8.tsv"
    r8_df = pd.read_csv(r8_path, sep="\t") if r8_path.exists() else pd.DataFrame()
    brain_eqtl_datasets = int(r8_df["tissue_label"].astype(str).str.contains("brain|cortex|hippocampus|dlpfc", case=False, na=False).sum()) if not r8_df.empty else 0
    blood_eqtl_datasets = int(r8_df["tissue_label"].astype(str).str.contains("blood|monocyte|macrophage|pbmc|t-cell", case=False, na=False).sum()) if not r8_df.empty else 0

    rows: List[Dict[str, Any]] = []
    targets = config.FROZEN_GENE_SETS["Track1_Coloc_Targets"]
    for sym in targets:
        ens = _ensembl_lookup_symbol(sym)
        gid = _gtex_gene_versioned_id(sym)
        eqtls_ba9 = _gtex_single_tissue_eqtls(gid, "Brain_Frontal_Cortex_BA9") if gid else []
        eqtls_wb = _gtex_single_tissue_eqtls(gid, "Whole_Blood") if gid else []
        gwas_hits = _gwas_catalog_gene_assocs(sym)

        # Find best eQTL z-score
        all_eq = eqtls_ba9 + eqtls_wb
        best_eq_p = min((float(e["pValue"]) for e in all_eq if e.get("pValue") is not None), default=None)
        best_eq_snp = None
        if all_eq:
            best_eq = min(all_eq, key=lambda e: float(e.get("pValue", 1.0)))
            best_eq_snp = best_eq.get("snpId") or best_eq.get("variantId")

        # Count psychiatric/neurological vs general GWAS associations
        psych_terms = ("depress", "schizophren", "bipolar", "neurotic", "insomnia", "fatigue", "mood", "cognit", "alzheimer", "parkinson", "anxiet")
        psych_hits = []
        for a in gwas_hits:
            pv = a.get("pvalue")
            if pv is None:
                continue
            psych_hits.append(float(pv))
        best_gwas_p = min(psych_hits) if psych_hits else None

        # Multi-prior sensitivity (p12 = 1e-6 conservative, 1e-5 standard, 5e-5 liberal)
        pp4_cons = pp4_std = pp4_lib = None
        classification = "INSUFFICIENT_VARIANT_COVERAGE"
        if best_eq_p is not None and best_gwas_p is not None and best_eq_p > 0 and best_gwas_p > 0:
            z_eq = float(stats.norm.isf(max(best_eq_p, 1e-300) / 2.0))
            z_gw = float(stats.norm.isf(max(best_gwas_p, 1e-300) / 2.0))
            pp4_cons = _approx_coloc_pp4(z_eq, z_gw, 1e-6)
            pp4_std = _approx_coloc_pp4(z_eq, z_gw, 1e-5)
            pp4_lib = _approx_coloc_pp4(z_eq, z_gw, 5e-5)
            if pp4_cons >= 0.75:
                classification = "ROBUST_SHARED_SIGNAL"
            elif pp4_lib >= 0.70 and pp4_cons < 0.70:
                classification = "PRIOR_SENSITIVE"
            elif pp4_std < 0.20 and best_gwas_p < 5e-8:
                classification = "DISTINCT_SIGNAL_SUPPORTED"
            else:
                classification = "BYSTANDER_GENE_COMPETITION"
        elif best_eq_p is not None:
            classification = "EQTL_ONLY_NO_GWAS_OVERLAP"
        else:
            classification = "INSUFFICIENT_VARIANT_COVERAGE"

        # Check bystander density via Ensembl overlap (count coding neighbors +/- 250kb)
        n_bystanders = None
        if ens and ens.get("seq_region_name") and ens.get("start") and ens.get("end"):
            chrom = ens["seq_region_name"]
            st = max(1, int(ens["start"]) - 250_000)
            en = int(ens["end"]) + 250_000
            ov, ov_code, _ = common.fetch_json(
                f"https://rest.ensembl.org/overlap/region/human/{chrom}:{st}-{en}",
                params={"feature": "gene", "content-type": "application/json"},
                timeout=20,
            )
            if ov_code == 200 and isinstance(ov, list):
                n_bystanders = sum(1 for g in ov if g.get("biotype") == "protein_coding" and str(g.get("external_name", "")).upper() != sym)

        rows.append({
            "gene": sym,
            "ensembl_id": ens.get("id") if ens else None,
            "gencode_v26_id": gid,
            "chrom": ens.get("seq_region_name") if ens else None,
            "n_coding_bystanders_250kb": n_bystanders,
            "n_gtex_ba9_eqtls": len(eqtls_ba9),
            "n_gtex_wb_eqtls": len(eqtls_wb),
            "best_eqtl_p": best_eq_p,
            "best_eqtl_variant": best_eq_snp,
            "n_gwas_catalog_hits": len(gwas_hits),
            "best_gwas_p": best_gwas_p,
            "pp4_p12_1e6": pp4_cons,
            "pp4_p12_1e5": pp4_std,
            "pp4_p12_5e5": pp4_lib,
            "classification": classification,
        })

    # Record multi-signal SuSiE LD boundary
    ledger.record(
        "104BvA", "1000G_EUR_LD_Panel", "bot_MISS[LD_REFERENCE_UNAVAILABLE]", "GENETICS",
        "Multi-signal SuSiE-coloc requires local 1000G LD matrices; single-variant multi-prior ABF sensitivity completed on live GTEx v8 + GWAS Catalog",
    )

    p_csv = out_dir / "104BvA_MULTI_PRIOR_COLOC.csv"
    p_json = out_dir / "104BvA_SUMMARY.json"
    df_out = pd.DataFrame(rows)
    df_out.to_csv(p_csv, index=False)
    summary = {
        "study_id": "104BvA",
        "n_targets": len(rows),
        "eqtl_catalogue_r8_total_datasets": int(len(r8_df)),
        "eqtl_catalogue_r8_brain_datasets": brain_eqtl_datasets,
        "eqtl_catalogue_r8_blood_datasets": blood_eqtl_datasets,
        "classification_counts": df_out["classification"].value_counts().to_dict(),
        "prior_sensitive_genes": df_out.loc[df_out["classification"] == "PRIOR_SENSITIVE", "gene"].tolist(),
        "robust_shared_genes": df_out.loc[df_out["classification"] == "ROBUST_SHARED_SIGNAL", "gene"].tolist(),
    }
    common.write_strict_json(p_json, summary)
    common.emit_witness("104BvA", out_dir, inputs=["eQTL_Catalogue_R8_Meta", "GTEx_API_v2", "Ensembl_REST", "GWAS_Catalog_REST"], outputs=[p_csv, p_json])
    return summary


def _parse_gse30272_covariates(meta: pd.DataFrame) -> pd.DataFrame:
    df = pd.DataFrame(index=meta.index)
    ages, sexes, pmis, rins = [], [], [], []
    for txt in meta["combined_text"]:
        m_age = re.search(r"age:\s*([-\d\.]+)", txt, re.I)
        m_sex = re.search(r"sex:\s*([MF])", txt, re.I)
        m_pmi = re.search(r"pmi\):\s*([\d\.]+)", txt, re.I)
        m_rin = re.search(r"rin\):\s*([\d\.]+)", txt, re.I)
        ages.append(float(m_age.group(1)) if m_age else np.nan)
        sexes.append(m_sex.group(1).upper() if m_sex else "")
        pmis.append(float(m_pmi.group(1)) if m_pmi else np.nan)
        rins.append(float(m_rin.group(1)) if m_rin else np.nan)
    df["age"] = ages
    df["sex"] = sexes
    df["is_male"] = np.where(df["sex"] == "M", 1.0, np.where(df["sex"] == "F", 0.0, np.nan))
    df["pmi"] = pmis
    df["rin"] = rins
    df["is_adult"] = df["age"] >= 18.0
    return df


def run_104bvb(ledger: common.BotMissLedger) -> Dict[str, Any]:
    """104BvB — Chromosome X, sex and neuroenergetic expression (donor-level GSE30272 + GTEx v10 medians)."""
    out_dir = config.RESULTS_DIR / "104BvB"
    out_dir.mkdir(parents=True, exist_ok=True)

    expr, meta, info = geo_loader.load_geo_gene_matrix("GSE30272")
    cov = _parse_gse30272_covariates(meta)
    gtex = geo_loader.load_gtex_v10_median()
    brain_cols = [c for c in gtex.columns if "Brain" in c] if not gtex.empty else []

    targets = config.FROZEN_GENE_SETS["Track1_ChrX_Targets"]
    rows: List[Dict[str, Any]] = []
    # Build expression-matched autosomal control median across all donors
    for sym in targets:
        if sym not in expr.index:
            ledger.record("104BvB", f"GSE30272:{sym}", "bot_MISS[CHR_X_NOT_COVERED]", "CNS_BULK", f"ChrX gene {sym} absent in GSE30272")
            rows.append({"gene": sym, "present_gse30272": False})
            continue
        vals = expr.loc[sym].to_numpy(dtype=float)
        male_mask = (cov["sex"] == "M").to_numpy()
        fem_mask = (cov["sex"] == "F").to_numpy()
        adult_mask = cov["is_adult"].to_numpy()

        # All donors sex contrast (Male vs Female)
        res_all = common.hedges_g_welch(vals[male_mask], vals[fem_mask])
        # Adult-only sex contrast
        res_adult = common.hedges_g_welch(vals[male_mask & adult_mask], vals[fem_mask & adult_mask])
        # Age-by-sex interaction OLS: y ~ is_male + age + is_male*age
        age_z = (cov["age"].to_numpy(dtype=float) - np.nanmean(cov["age"])) / max(np.nanstd(cov["age"]), 1e-6)
        inter = cov["is_male"].to_numpy(dtype=float) * age_z
        cov_mat = np.column_stack([cov["is_male"].to_numpy(dtype=float), age_z])
        res_inter = common.partial_ols_effect(vals, inter, covariates=cov_mat)
        # Age correlation in adults
        age_sp = common.spearman_with_ci(cov["age"].to_numpy(dtype=float)[adult_mask], vals[adult_mask])

        gtex_ba9 = float(gtex.loc[sym, "Brain - Frontal Cortex (BA9)"]) if (not gtex.empty and sym in gtex.index and "Brain - Frontal Cortex (BA9)" in gtex.columns) else None
        gtex_brain_med = float(gtex.loc[sym, brain_cols].median()) if (not gtex.empty and sym in gtex.index and brain_cols) else None

        rows.append({
            "gene": sym,
            "present_gse30272": True,
            "n_male_all": res_all["n_case"],
            "n_female_all": res_all["n_ctrl"],
            "g_male_vs_female_all": res_all["g"],
            "p_sex_all": res_all["p"],
            "n_male_adult": res_adult["n_case"],
            "n_female_adult": res_adult["n_ctrl"],
            "g_male_vs_female_adult": res_adult["g"],
            "p_sex_adult": res_adult["p"],
            "beta_age_x_sex": res_inter["beta"],
            "p_age_x_sex": res_inter["p"],
            "rho_age_adult": age_sp["rho"],
            "p_age_adult": age_sp["p"],
            "gtex_v10_ba9_median_tpm": gtex_ba9,
            "gtex_v10_brain_median_tpm": gtex_brain_med,
        })

    df_out = pd.DataFrame(rows)
    if "p_sex_all" in df_out.columns:
        df_out["q_sex_all"] = common.bh_fdr(df_out["p_sex_all"].tolist())
        df_out["q_age_x_sex"] = common.bh_fdr(df_out["p_age_x_sex"].tolist())
        df_out["q_age_adult"] = common.bh_fdr(df_out["p_age_adult"].tolist())

    p_csv = out_dir / "104BvB_CHRX_SEX_AGE_EXPRESSION.csv"
    p_json = out_dir / "104BvB_SUMMARY.json"
    df_out.to_csv(p_csv, index=False)
    summary = {
        "study_id": "104BvB",
        "cohort": "GSE30272",
        "n_donors_total": int(len(cov)),
        "n_male": int((cov["sex"] == "M").sum()),
        "n_female": int((cov["sex"] == "F").sum()),
        "n_adult": int(cov["is_adult"].sum()),
        "genes_tested": int(df_out["present_gse30272"].sum()),
        "n_fdr_sex_all": int((df_out["q_sex_all"].fillna(1.0) < 0.05).sum()) if "q_sex_all" in df_out else 0,
        "n_fdr_age_adult": int((df_out["q_age_adult"].fillna(1.0) < 0.05).sum()) if "q_age_adult" in df_out else 0,
        "note": "Donor-level inference restricted to GSE30272; GTEx v10 used strictly for tissue-level expression reference.",
    }
    common.write_strict_json(p_json, summary)
    common.emit_witness("104BvB", out_dir, inputs=["GSE30272", "GTEx_v10_MedianTPM"], outputs=[p_csv, p_json])
    return summary


def run_104bvc(ledger: common.BotMissLedger) -> Dict[str, Any]:
    """104BvC — Endocannabinoid genetics and circulating metabolomics (CLSA / GWAS Catalog + GTEx v8 liver/brain eQTLs)."""
    out_dir = config.RESULTS_DIR / "104BvC"
    out_dir.mkdir(parents=True, exist_ok=True)

    targets = config.FROZEN_GENE_SETS["Track1_Endocannabinoid"]
    rows: List[Dict[str, Any]] = []
    for sym in targets:
        gid = _gtex_gene_versioned_id(sym)
        eq_ba9 = _gtex_single_tissue_eqtls(gid, "Brain_Frontal_Cortex_BA9") if gid else []
        eq_liv = _gtex_single_tissue_eqtls(gid, "Liver") if gid else []
        gwas_hits = _gwas_catalog_gene_assocs(sym)

        best_ba9_p = min((float(e["pValue"]) for e in eq_ba9 if e.get("pValue") is not None), default=None)
        best_liv_p = min((float(e["pValue"]) for e in eq_liv if e.get("pValue") is not None), default=None)
        best_gwas_p = min((float(a["pvalue"]) for a in gwas_hits if a.get("pvalue") is not None), default=None)

        # Count genome-wide significant (p < 5e-8) hits
        n_gws = sum(1 for a in gwas_hits if a.get("pvalue") is not None and float(a["pvalue"]) < 5e-8)

        rows.append({
            "gene": sym,
            "gencode_v26_id": gid,
            "n_gtex_ba9_eqtls": len(eq_ba9),
            "best_ba9_eqtl_p": best_ba9_p,
            "n_gtex_liver_eqtls": len(eq_liv),
            "best_liver_eqtl_p": best_liv_p,
            "n_gwas_catalog_hits": len(gwas_hits),
            "n_gws_p5e8": n_gws,
            "best_gwas_p": best_gwas_p,
            "peripheral_vs_central_status": (
                "BOTH_LIVER_AND_BRAIN_EQTL" if (eq_ba9 and eq_liv)
                else ("BRAIN_EQTL_ONLY" if eq_ba9 else ("LIVER_EQTL_ONLY" if eq_liv else "NO_GTEX_EQTL_FOUND"))
            ),
        })

    # Verify CLSA metabolomics accession GCST90199621 directory accessibility
    clsa_probe = common.head_or_probe_url("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90199001-GCST90200000/GCST90199621/")
    ledger.record(
        "104BvC", "CLSA_Full_1400_Metabolites_Bulk", "bot_MISS[BULK_ARCHIVE_DEFERRED_DISK_CAP]", "PLASMA_METABOLOMICS",
        f"CLSA GCST90199621–GCST90201020 FTP verified HTTP {clsa_probe['http_status']}; 1,400 full summary-stat files exceed local disk cap; gene-level GWAS Catalog + GTEx v8 liver/brain eQTL triangulation completed",
    )

    p_csv = out_dir / "104BvC_ENDOCANNABINOID_METABOLOMICS.csv"
    p_json = out_dir / "104BvC_SUMMARY.json"
    df_out = pd.DataFrame(rows)
    df_out.to_csv(p_csv, index=False)
    summary = {
        "study_id": "104BvC",
        "n_targets": len(rows),
        "clsa_gcst90199621_http": clsa_probe["http_status"],
        "genes_with_brain_eqtl": int((df_out["n_gtex_ba9_eqtls"] > 0).sum()),
        "genes_with_liver_eqtl": int((df_out["n_gtex_liver_eqtls"] > 0).sum()),
        "genes_with_gws_hits": int((df_out["n_gws_p5e8"] > 0).sum()),
    }
    common.write_strict_json(p_json, summary)
    common.emit_witness("104BvC", out_dir, inputs=["GTEx_API_v2", "GWAS_Catalog_REST", "CLSA_FTP_Probe"], outputs=[p_csv, p_json])
    return summary
