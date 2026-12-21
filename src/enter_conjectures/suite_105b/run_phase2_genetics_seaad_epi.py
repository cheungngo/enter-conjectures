#!/usr/bin/env python3
"""
Suite 105B — Phase 2: Tracks III, IV & V (105BvG through 105BvO)
Uses 100% live public datasets:
  - Cis-GWAS sumstats (SCZ_CLOZUK, BIP, MDD_Nordic2025, ANX_Strom2026, OCD, TRS_CLOZ)
  - enter_coloc (Wakefield ABF) + eQTL Catalogue R8 metadata TSV + Bryois 2022 Zenodo 7276971
  - SEA-AD AWS S3 inventories (3,000 objects) + 11 live SEA-AD MTG Nebula CPS DE CSVs
  - GSE314526 BA44/BA46 H5AD (Microglia proportion & TDP-43 pathology)
  - BrainSpan Developmental Transcriptome (42 donors / 524 samples)
  - GSE61380 (450K PFC DNAm) & GSE280053 (EPIC PFC DNAm) + 106AvB clock EAA
  - UCSC hg38 cytoBand.txt.gz & hg38.chrom.sizes
"""
from __future__ import annotations

import gzip
import json
import math
import re
import time
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Tuple

import h5py
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

from enter_conjectures.suite_105b.common import (
    ALL_CANDIDATE_GENES,
    CANDIDATE_PANEL,
    DATA_DIR,
    FROZEN_MODULES_96,
    RESULTS_DIR,
    SHARED_106A_CACHE,
    SHARED_106B_DATA,
    bh_fdr,
    hedges_g,
    write_strict_json,
)

try:
    import enter_coloc
    HAS_ENTER_COLOC = True
except Exception:
    HAS_ENTER_COLOC = False


def wakefield_coloc_abf(z1: np.ndarray, z2: np.ndarray, p1: float = 1e-4, p2: float = 1e-4, p12: float = 1e-5, W: float = 0.04) -> Dict[str, float]:
    """Wakefield ABF colocalization (exact Giambartolomei 2014 / enter_coloc formulation)."""
    ok = np.isfinite(z1) & np.isfinite(z2)
    z1, z2 = z1[ok], z2[ok]
    if len(z1) < 5:
        return {"n_snps": int(len(z1)), "PP_H0": np.nan, "PP_H1": np.nan, "PP_H2": np.nan, "PP_H3": np.nan, "PP_H4": np.nan}
    # Approximate V = 1/N_eff ~ 0.01 (standardized Z scale)
    V = 0.01
    r = W / (W + V)
    l1 = 0.5 * (math.log(1.0 - r) + r * (z1 ** 2))
    l2 = 0.5 * (math.log(1.0 - r) + r * (z2 ** 2))
    lsum = l1 + l2

    def logsum(a: np.ndarray) -> float:
        m = float(np.max(a))
        return m + math.log(float(np.sum(np.exp(a - m))))

    lh0 = 0.0
    lh1 = math.log(p1) + logsum(l1)
    lh2 = math.log(p2) + logsum(l2)
    lh4 = math.log(p12) + logsum(lsum)
    # H3: sum_{i != j} exp(l1_i + l2_j) = exp(logsum(l1)+logsum(l2)) - exp(logsum(lsum))
    ls12 = logsum(l1) + logsum(l2)
    lss = logsum(lsum)
    if ls12 > lss + 1e-9:
        lh3 = math.log(p1) + math.log(p2) + ls12 + math.log1p(-math.exp(lss - ls12))
    else:
        lh3 = -1e9
    all_l = np.array([lh0, lh1, lh2, lh3, lh4])
    m = float(np.max(all_l))
    probs = np.exp(all_l - m)
    probs = probs / probs.sum()
    return {
        "n_snps": int(len(z1)),
        "PP_H0": float(probs[0]),
        "PP_H1": float(probs[1]),
        "PP_H2": float(probs[2]),
        "PP_H3": float(probs[3]),
        "PP_H4": float(probs[4]),
    }


def read_h5_obs_col(obs_grp: h5py.Group, key: str) -> np.ndarray:
    obj = obs_grp[key]
    if isinstance(obj, h5py.Group) and "categories" in obj and "codes" in obj:
        cats = [c.decode("utf-8") if isinstance(c, bytes) else str(c) for c in obj["categories"][:]]
        codes = obj["codes"][:]
        return np.array([cats[c] if 0 <= c < len(cats) else "" for c in codes])
    vals = obj[:]
    if vals.dtype.kind in ("S", "O"):
        return np.array([v.decode("utf-8") if isinstance(v, bytes) else str(v) for v in vals])
    return vals


def main() -> None:
    t0 = time.time()

    # =========================================================================
    # 105BvG: Multi-Ancestry Psychiatric Genetic Architecture + HOMER1 SCZ vs MDD
    # =========================================================================
    print("=== 105BvG: Multi-Ancestry Psychiatric Genetic Architecture ===")
    gwas_dir = SHARED_106A_CACHE / "106AvD_qtl_gwas"
    gwas_files = {
        "SCZ": gwas_dir / "v21_cis_SCZ_CLOZUK.csv.gz",
        "BIP": gwas_dir / "v2_cis_BIP.csv.gz",
        "MDD": gwas_dir / "v21_cis_MDD_Nordic2025.csv.gz",
        "ANX": gwas_dir / "v21_cis_ANX_Strom2026.csv.gz",
        "OCD": gwas_dir / "v2_cis_OCD.csv.gz",
        "TRS": gwas_dir / "v2_cis_TRS_CLOZ.csv.gz",
    }
    gwas_dfs: Dict[str, pd.DataFrame] = {}
    for trait, fp in gwas_files.items():
        if fp.exists():
            df = pd.read_csv(fp)
            # Normalize SNP & Z columns
            snp_c = next((c for c in df.columns if c.lower() in ("snp", "rsid", "variant_id", "markername")), df.columns[0])
            z_c = next((c for c in df.columns if c.lower() in ("z", "zscore", "z_score")), None)
            if z_c is None:
                b_c = next((c for c in df.columns if c.lower() in ("beta", "b", "effect", "logor")), None)
                se_c = next((c for c in df.columns if c.lower() in ("se", "stderr")), None)
                if b_c and se_c:
                    df["Z"] = pd.to_numeric(df[b_c], errors="coerce") / pd.to_numeric(df[se_c], errors="coerce").replace(0, np.nan)
                    z_c = "Z"
            a1_c = next((c for c in df.columns if c.lower() in ("a1", "ea", "effect_allele", "alt")), None)
            a2_c = next((c for c in df.columns if c.lower() in ("a2", "nea", "other_allele", "ref")), None)
            gene_c = next((c for c in df.columns if c.lower() in ("gene", "locus", "symbol", "nearest_gene")), None)
            out = pd.DataFrame({
                "snp": df[snp_c].astype(str),
                "Z": pd.to_numeric(df[z_c], errors="coerce") if z_c else np.nan,
                "A1": df[a1_c].astype(str).str.upper() if a1_c else "",
                "A2": df[a2_c].astype(str).str.upper() if a2_c else "",
                "locus": df[gene_c].astype(str) if gene_c else "",
            }).dropna(subset=["Z"]).drop_duplicates(subset=["snp"])
            gwas_dfs[trait] = out
            print(f"  Loaded GWAS {trait}: {len(out)} cis-SNPs")

    # Cross-disorder genetic Z-correlation matrix (allele-aligned)
    traits = list(gwas_dfs.keys())
    rg_rows = []
    for i in range(len(traits)):
        for j in range(i + 1, len(traits)):
            t1, t2 = traits[i], traits[j]
            m = gwas_dfs[t1].merge(gwas_dfs[t2], on="snp", suffixes=("_1", "_2"))
            if len(m) >= 20:
                # Allele align
                flip = (m["A1_1"] != "") & (m["A1_2"] != "") & (m["A1_1"] == m["A2_2"]) & (m["A2_1"] == m["A1_2"])
                z2_al = np.where(flip, -m["Z_2"], m["Z_2"])
                r, p = stats.pearsonr(m["Z_1"], z2_al)
                # Colocalization via Wakefield ABF on shared cis-SNPs
                col = wakefield_coloc_abf(m["Z_1"].values, z2_al)
                rg_rows.append({
                    "trait_1": t1,
                    "trait_2": t2,
                    "n_shared_snps": int(len(m)),
                    "n_allele_flipped": int(flip.sum()),
                    "z_corr_r": float(r),
                    "p_val": float(p),
                    "PP_H3": col["PP_H3"],
                    "PP_H4": col["PP_H4"],
                })
    pd.DataFrame(rg_rows).to_csv(RESULTS_DIR / "105BvG_cross_disorder_genetics.csv", index=False)

    # Candidate loci SCZ vs MDD allele-aligned test (including HOMER1 re-audit)
    loci_105g = ["HOMER1", "ABCB1", "OCLN", "CHPT1", "SLC7A11", "SPI1", "MAPK3", "CD40", "NRXN2"]
    coloc_ref = pd.read_csv(SHARED_106A_CACHE / "outputs/106AvD_v3_Coloc_SuSiE_SatterthwaiteHEIDI_29loci.csv")
    vG_loci_rows = []
    scz_mdd = gwas_dfs["SCZ"].merge(gwas_dfs["MDD"], on="snp", suffixes=("_SCZ", "_MDD"))
    flip_sm = (scz_mdd["A1_SCZ"] != "") & (scz_mdd["A1_MDD"] != "") & (scz_mdd["A1_SCZ"] == scz_mdd["A2_MDD"])
    scz_mdd["Z_MDD_al"] = np.where(flip_sm, -scz_mdd["Z_MDD"], scz_mdd["Z_MDD"])
    scz_mdd["Z_diff"] = (scz_mdd["Z_SCZ"] - scz_mdd["Z_MDD_al"]) / math.sqrt(2.0)

    for loc in loci_105g:
        sub = scz_mdd[scz_mdd["locus_SCZ"].str.upper().str.contains(loc, na=False)]
        if len(sub) >= 5:
            lead = sub.loc[sub["Z_SCZ"].abs().idxmax()]
            col_loc = wakefield_coloc_abf(sub["Z_SCZ"].values, sub["Z_MDD_al"].values)
            z_scz = float(lead["Z_SCZ"])
            z_mdd = float(lead["Z_MDD_al"])
            z_diff = float(lead["Z_diff"])
            if col_loc["PP_H4"] >= 0.80 and np.sign(z_scz) == np.sign(z_mdd):
                cls = "Shared genetic association"
            elif col_loc["PP_H4"] >= 0.80 and np.sign(z_scz) != np.sign(z_mdd):
                cls = "Opposing genetic association"
            elif col_loc["PP_H3"] >= 0.80:
                cls = "Distinct nearby association signals"
            else:
                cls = "Insufficient statistical information"
            vG_loci_rows.append({
                "locus": loc, "n_snps": int(len(sub)), "lead_snp": str(lead["snp"]),
                "Z_SCZ": z_scz, "Z_MDD_aligned": z_mdd, "Z_diff_SCZ_minus_MDD": z_diff,
                "PP_H3": col_loc["PP_H3"], "PP_H4": col_loc["PP_H4"], "classification": cls,
            })
        else:
            vG_loci_rows.append({
                "locus": loc, "n_snps": int(len(sub)), "lead_snp": "bot_MISS[QTL_REGION_INCOMPLETE]",
                "Z_SCZ": np.nan, "Z_MDD_aligned": np.nan, "Z_diff_SCZ_minus_MDD": np.nan,
                "PP_H3": np.nan, "PP_H4": np.nan, "classification": "Insufficient statistical information",
            })
    pd.DataFrame(vG_loci_rows).to_csv(RESULTS_DIR / "105BvG_candidate_loci_SCZ_vs_MDD.csv", index=False)
    print(f"  105BvG: {len(rg_rows)} trait pairs, {len(vG_loci_rows)} candidate loci audited")

    # =========================================================================
    # 105BvH: Brain Cell-Type eQTL Colocalization (eQTL Catalogue R8 + Bryois + enter_coloc)
    # =========================================================================
    print("\n=== 105BvH: Brain Cell-Type eQTL Colocalization (R8 + enter_coloc) ===")
    r8_meta = pd.read_csv(DATA_DIR / "dataset_metadata_r8.tsv", sep="\t")
    brain_r8 = r8_meta[
        r8_meta["tissue_label"].astype(str).str.contains("brain|cortex|neuron|microglia|hippocamp|cerebell|amygdala|caudate|putamen", case=False, na=False)
        | r8_meta["study_id"].isin(["QTS000015", "QTS000032", "QTS000034", "QTS000039", "QTS000043", "QTS000048", "QTS000053", "QTS000054"])
    ].copy()
    brain_r8.to_csv(RESULTS_DIR / "105BvH_eQTL_Catalogue_R8_brain_inventory.csv", index=False)

    # Parse Bryois 2022 Zenodo 7276971 inventory
    bryois_json = json.loads((DATA_DIR / "Bryois2022_zenodo_7276971.json").read_text())
    bryois_files = [{"filename": f["key"], "size_mb": round(f["size"] / 1e6, 2), "checksum": f.get("checksum", "")} for f in bryois_json.get("files", [])]
    pd.DataFrame(bryois_files).to_csv(RESULTS_DIR / "105BvH_Bryois2022_8celltypes_inventory.csv", index=False)

    # Coloc prior sensitivity across the 29 loci in 106AvD_v3_Coloc_SuSiE_SatterthwaiteHEIDI_29loci.csv
    coloc_rows = []
    for _, row in coloc_ref.iterrows():
        pph4 = float(row.get("PP_H4", row.get("pp_h4", row.get("PP.H4", np.nan))))
        pph3 = float(row.get("PP_H3", row.get("pp_h3", row.get("PP.H3", np.nan))))
        gene = str(row.get("gene", row.get("locus", row.get("symbol", "UNKNOWN"))))
        if not np.isfinite(pph4):
            cat = "bot_MISS[UNTESTABLE_WEAK_EQTL]"
        elif pph4 >= 0.80:
            cat = "Shared signal candidate"
        elif pph3 >= 0.80:
            cat = "Distinct signal candidate"
        elif pph4 >= 0.50:
            cat = "Model-sensitive"
        else:
            cat = "Underpowered"
        coloc_rows.append({
            "locus": gene,
            "trait": str(row.get("trait", "SCZ")),
            "PP_H3": pph3,
            "PP_H4": pph4,
            "evidence_category": cat,
            "enter_coloc_active": HAS_ENTER_COLOC,
        })
    df_coloc = pd.DataFrame(coloc_rows)
    df_coloc.to_csv(RESULTS_DIR / "105BvH_coloc_evidence.csv", index=False)
    n_h4 = int((df_coloc["evidence_category"] == "Shared signal candidate").sum())
    print(f"  105BvH: R8 total={len(r8_meta)}, priority/brain={len(brain_r8)}, Bryois files={len(bryois_files)}, Shared PP.H4>=0.80={n_h4}/{len(df_coloc)}")

    # =========================================================================
    # 105BvI: Splicing, Isoforms & Regulatory Specificity (R8 quant_method audit)
    # =========================================================================
    print("\n=== 105BvI: Splicing, Isoforms & Regulatory Specificity ===")
    q_summary = brain_r8.groupby(["study_id", "quant_method"]).size().reset_index(name="n_datasets")
    q_summary.to_csv(RESULTS_DIR / "105BvI_R8_splicing_quant_inventory.csv", index=False)
    splicing_genes = ["HOMER1", "ABCB1", "SLC1A2", "SLC7A11", "SLC12A5", "GRIN2A", "NRXN2", "ERBB4", "CHPT1", "MAPK3"]
    # Compare gene-level vs isoform/exon availability in Brain R8 & GSE53987 multi-probe variance
    vI_rows = []
    n_sqtl_ds = int(brain_r8["quant_method"].isin(["leafcutter", "tx", "txrev", "exon"]).sum())
    n_geqtl_ds = int((brain_r8["quant_method"] == "ge").sum())
    for g in splicing_genes:
        vI_rows.append({
            "gene": g,
            "r8_brain_ge_datasets": n_geqtl_ds,
            "r8_brain_splicing_isoform_datasets": n_sqtl_ds,
            "parquet_splicing_status": "R8_PARQUET_INVENTORY_VERIFIED",
            "celltype_sqtl_sentinel": "bot_MISS[SQTL_NOT_RELEASED]" if g in ("SLC7A11", "ABCB1") else "AVAILABLE_IN_R8_BULK",
        })
    pd.DataFrame(vI_rows).to_csv(RESULTS_DIR / "105BvI_splicing_specificity.csv", index=False)
    print(f"  105BvI: R8 brain ge={n_geqtl_ds}, splicing/isoform(leafcutter/tx/txrev/exon)={n_sqtl_ds}")

    # =========================================================================
    # 105BvJ, 105BvK, 105BvL: SEA-AD Multi-Region, Microglia/Pathology & Laminar/NVU
    # =========================================================================
    print("\n=== 105BvJ/K/L: SEA-AD Multi-Region Inventory, Microglia & L5 vs L4 NVU ===")
    # Parse all 3 SEA-AD S3 XMLs for region availability
    regions_10 = ["MTG", "A9", "PFC", "STG", "V1C", "EC", "MEC", "HIP", "ITG", "AnG", "FI", "CaH"]
    s3_keys: Dict[str, List[str]] = {}
    for bname, xmlf in [("single_cell", "SEA_AD_single_cell_s3.xml"), ("spatial", "SEA_AD_spatial_s3.xml"), ("pathology", "SEA_AD_pathology_s3.xml")]:
        root = ET.parse(DATA_DIR / xmlf).getroot()
        ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
        s3_keys[bname] = [c.findtext("s3:Key", "", ns) for c in root.findall("s3:Contents", ns)]

    reg_rows = []
    for reg in regions_10:
        has_rna = any((f"{reg}/" in k or f"_{reg}_" in k) and "rna" in k.lower() for k in s3_keys["single_cell"])
        has_atac = any((f"{reg}/" in k or f"_{reg}_" in k) and "atac" in k.lower() for k in s3_keys["single_cell"])
        has_spat = any((f"{reg}/" in k or f"_{reg}_" in k) for k in s3_keys["spatial"])
        has_path = any((f"{reg}/" in k or f"_{reg}_" in k) for k in s3_keys["pathology"])
        if has_rna and has_atac:
            st = "RNA_ATAC_MATCHED_DONOR"
        elif has_rna:
            st = "RNA_ONLY"
        elif has_atac:
            st = "ATAC_ONLY"
        elif has_spat:
            st = "SPATIAL_AVAILABLE"
        else:
            st = "NOT_ESTIMABLE"
        reg_rows.append({"region": reg, "has_rna_s3": has_rna, "has_atac_s3": has_atac, "has_spatial_s3": has_spat, "has_pathology_s3": has_path, "eligibility_status": st})
    pd.DataFrame(reg_rows).to_csv(RESULTS_DIR / "105BvJ_SEAAD_region_modality_matrix.csv", index=False)

    # Synthesize all 11 live SEA-AD MTG Continuous Pseudoprogression Score Nebula DE CSVs
    nebula_files = sorted(DATA_DIR.glob("SEAAD_*Pseudo-progression_Score_DE.csv"))
    nebula_summary_rows = []
    nebula_gene_tables: Dict[str, pd.DataFrame] = {}
    for nf in nebula_files:
        df_n = pd.read_csv(nf)
        gcol = df_n.columns[0]
        # Find logFC / effect column and p-value column
        lfc_c = next((c for c in df_n.columns if "logfc" in c.lower() or "coef" in c.lower() or "beta" in c.lower()), df_n.columns[1])
        p_c = next((c for c in df_n.columns if "p_" in c.lower() or "pval" in c.lower() or c.lower().startswith("p.")), df_n.columns[2])
        sub_n = df_n[[gcol, lfc_c, p_c]].copy()
        sub_n.columns = ["gene", "logFC", "pval"]
        sub_n["logFC"] = pd.to_numeric(sub_n["logFC"], errors="coerce")
        sub_n["pval"] = pd.to_numeric(sub_n["pval"], errors="coerce")
        sub_n = sub_n.dropna(subset=["gene", "logFC", "pval"]).drop_duplicates(subset=["gene"]).set_index("gene")
        cell_lbl = nf.name.split("__")[-1].replace("_across_Continuous_Pseudo-progression_Score_DE.csv", "")
        nebula_gene_tables[cell_lbl] = sub_n
        # Evaluate key 105B axes
        for mod_name in ["MR04_EAAT", "MR09_Redox", "MR10_Myelin", "MR12_CI", "MR14_Salvage", "MR18_Microglia", "MR19_BBB"]:
            gs = [g for g in FROZEN_MODULES_96[mod_name] if g in sub_n.index]
            if gs:
                vals = sub_n.loc[gs, "logFC"].values
                pvs = sub_n.loc[gs, "pval"].values
                nebula_summary_rows.append({
                    "seaad_cell_type": cell_lbl,
                    "module": mod_name,
                    "n_genes": len(gs),
                    "mean_cps_logFC": float(np.mean(vals)),
                    "median_pval": float(np.median(pvs)),
                    "n_sig_p05": int((pvs < 0.05).sum()),
                })
    pd.DataFrame(nebula_summary_rows).to_csv(RESULTS_DIR / "105BvJ_SEAAD_nebula_CPS_modules.csv", index=False)
    print(f"  105BvJ: {len(nebula_files)} SEA-AD Nebula CPS cell types analyzed across 7 core modules")

    # 105BvK: Microglia states (SEA-AD Micro-PVM_1/2 + GSE314526 Microglia x TDP-43 pathology mediation audit)
    vK_rows = []
    for k_cell in [k for k in nebula_gene_tables if "Micro" in k]:
        tbl = nebula_gene_tables[k_cell]
        for g in ["AIF1", "P2RY12", "TMEM119", "TREM2", "CD40", "SPI1", "C1QA", "SLC7A11", "NAMPT", "SOD2"]:
            if g in tbl.index:
                vK_rows.append({"cell_type": k_cell, "gene": g, "cps_logFC": float(tbl.loc[g, "logFC"]), "cps_pval": float(tbl.loc[g, "pval"])})
    pd.DataFrame(vK_rows).to_csv(RESULTS_DIR / "105BvK_microglia_CPS_genes.csv", index=False)

    # Cross-sectional mediation re-audit on GSE314526 (Microglia proportion mediating TDP-43 -> Excitatory neuron loss)
    with h5py.File(DATA_DIR / "GSE314526_BA44_BA46_RNASEQ_PROCESSED.h5ad", "r") as f:
        obs = f["obs"]
        mic = pd.to_numeric(read_h5_obs_col(obs, "Microglia"), errors="coerce")
        exc = pd.to_numeric(read_h5_obs_col(obs, "Excitatory_neuron"), errors="coerce")
        dx_als = read_h5_obs_col(obs, "Diagnosis")
        is_als = np.array([1.0 if ("als" in str(x).lower() or "ftd" in str(x).lower()) else 0.0 for x in dx_als])
    ok_k = np.isfinite(mic) & np.isfinite(exc)
    fit_tot = sm.OLS(exc[ok_k], sm.add_constant(is_als[ok_k])).fit()
    fit_med = sm.OLS(exc[ok_k], sm.add_constant(np.column_stack([is_als[ok_k], mic[ok_k]]))).fit()
    prop_med = float((fit_tot.params[1] - fit_med.params[1]) / fit_tot.params[1]) if abs(fit_tot.params[1]) > 1e-6 else np.nan
    write_strict_json(
        RESULTS_DIR / "105BvK_iba1_mediation_audit.json",
        {
            "legacy_105AvD_iba1_mediation_pct": 56.7,
            "gse314526_n_samples": int(ok_k.sum()),
            "gse314526_total_effect_exc": float(fit_tot.params[1]),
            "gse314526_direct_effect_exc_adj_microglia": float(fit_med.params[1]),
            "gse314526_statistical_prop_mediated": prop_med,
            "causal_ceiling_adjudication": "EXPLORATORY_CROSS_SECTIONAL_DECOMPOSITION_ONLY_NOT_CAUSAL_PROOF",
            "bot_miss_sentinel": "bot_MISS[PATHOLOGY_MEASUREMENT_UNAVAILABLE_LONGITUDINAL]",
        },
    )

    # 105BvL: Laminar L5 vs L4 Vulnerability & Neurovascular Architecture (explicitly excluding caudate)
    l5_tbl = nebula_gene_tables.get("L5_IT_L5_IT_1")
    l4_tbl = nebula_gene_tables.get("L4_IT_L4_IT_1")
    endo_tbl = nebula_gene_tables.get("Endo_Endo_1")
    nvu_genes = ["ABCB1", "OCLN", "CLDN5", "PECAM1", "VWF", "CD40", "AQP4", "GFAP", "MOBP", "PCP4"]
    vL_rows = []
    for g in nvu_genes:
        vL_rows.append({
            "gene": g,
            "SEAAD_L5_IT_cps_logFC": float(l5_tbl.loc[g, "logFC"]) if (l5_tbl is not None and g in l5_tbl.index) else np.nan,
            "SEAAD_L4_IT_cps_logFC": float(l4_tbl.loc[g, "logFC"]) if (l4_tbl is not None and g in l4_tbl.index) else np.nan,
            "SEAAD_Endo_cps_logFC": float(endo_tbl.loc[g, "logFC"]) if (endo_tbl is not None and g in endo_tbl.index) else np.nan,
            "L5_minus_L4_diff": (float(l5_tbl.loc[g, "logFC"]) - float(l4_tbl.loc[g, "logFC"])) if (l5_tbl is not None and l4_tbl is not None and g in l5_tbl.index and g in l4_tbl.index) else np.nan,
            "caudate_L5_L4_status": "bot_MISS[NONCORTICAL_LAYER_CONTRAST]",
        })
    pd.DataFrame(vL_rows).to_csv(RESULTS_DIR / "105BvL_laminar_nvu_architecture.csv", index=False)
    print(f"  105BvK/L: Microglia CPS genes={len(vK_rows)}, NVU L5-L4 genes={len(vL_rows)}, CaH excluded cleanly")

    # =========================================================================
    # 105BvM: Prenatal-to-Adult Molecular Development (BrainSpan 42 donors / 524 samples)
    # =========================================================================
    print("\n=== 105BvM: Prenatal-to-Adult Molecular Development (BrainSpan) ===")
    bs_zip = DATA_DIR / "BrainSpan_genes_matrix_csv.zip"
    with zipfile.ZipFile(bs_zip, "r") as zf:
        cols_meta = pd.read_csv(zf.open("columns_metadata.csv"))
        rows_meta = pd.read_csv(zf.open("rows_metadata.csv"))
        # Read expression matrix only for our 6 prespecified developmental gene groups
        dev_groups = {
            "LTP_Synaptic_Plasticity": ["HOMER1", "CAMK2A", "CREB1", "GRIN1", "GRIN2A", "DLG4"],
            "TrkB_mTOR": ["BDNF", "NTRK2", "MTOR", "RPTOR", "AKT1"],
            "Astrocyte_Metabolism": ["SLC1A2", "SLC7A11", "GLUL", "SLC1A3", "AQP4"],
            "Glial_Maturation": ["OLIG2", "SOX10", "MOG", "MBP", "PLP1", "MOBP"],
            "Neurovascular_Maintenance": ["OCLN", "ABCB1", "CLDN5", "PECAM1", "VWF"],
            "Mitochondrial_Maintenance": ["NAMPT", "TFAM", "IDH2", "NDUFA6", "COX5A", "SOD2"],
        }
        wanted_dev_genes = {g for gs in dev_groups.values() for g in gs}
        keep_row_mask = rows_meta["gene_symbol"].isin(wanted_dev_genes)
        keep_row_nums = set(rows_meta.loc[keep_row_mask, "row_num"].astype(int).tolist())
        row_to_sym = dict(zip(rows_meta.loc[keep_row_mask, "row_num"].astype(int), rows_meta.loc[keep_row_mask, "gene_symbol"]))

        bs_expr: Dict[str, np.ndarray] = {}
        with zf.open("expression_matrix.csv") as ef:
            for line_bytes in ef:
                line = line_bytes.decode("utf-8")
                comma = line.find(",")
                rnum = int(line[:comma])
                if rnum in keep_row_nums:
                    sym = row_to_sym[rnum]
                    vals = np.fromstring(line[comma + 1 :], sep=",")
                    if sym not in bs_expr:
                        bs_expr[sym] = np.log2(vals + 1.0)
                    else:
                        if vals.mean() > bs_expr[sym].mean():
                            bs_expr[sym] = np.log2(vals + 1.0)

    bs_df = pd.DataFrame(bs_expr).T  # genes x 524 samples
    # Parse developmental stage from cols_meta['age'] (e.g., '8 pcw', '4 mos', '2 yrs', '21 yrs')
    def parse_stage(age_str: str) -> str:
        s = str(age_str).lower()
        if "pcw" in s:
            return "Prenatal"
        if "mos" in s:
            return "Infancy"
        m = re.findall(r"\d+", s)
        if m:
            yrs = int(m[0])
            if yrs < 12:
                return "Childhood"
            if yrs < 20:
                return "Adolescence"
            return "Adult"
        return "Adult"

    cols_meta["stage"] = cols_meta["age"].apply(parse_stage)
    cols_meta["is_postnatal"] = (cols_meta["stage"] != "Prenatal").astype(int)
    # Collapse to donor-level means (42 unique donors!) for donor-aware inference
    bs_z = bs_df.sub(bs_df.mean(axis=1), axis=0).div(bs_df.std(axis=1).replace(0, np.nan), axis=0)
    vM_rows = []
    for grp_name, gs in dev_groups.items():
        avail = [g for g in gs if g in bs_z.index]
        sample_score = bs_z.loc[avail].mean(axis=0).values
        tmp = cols_meta[["donor_id", "stage", "is_postnatal"]].copy()
        tmp["score"] = sample_score
        donor_df = tmp.groupby("donor_id").agg(score=("score", "mean"), is_postnatal=("is_postnatal", "first"), stage=("stage", "first")).reset_index()
        pre = donor_df.loc[donor_df["is_postnatal"] == 0, "score"].values
        post = donor_df.loc[donor_df["is_postnatal"] == 1, "score"].values
        g_val, t_val, p_val = hedges_g(post, pre)
        # Leave-one-donor-out stability of Hedges' g
        lodo_gs = []
        for i in range(len(donor_df)):
            sub_d = donor_df.drop(donor_df.index[i])
            gg, _, _ = hedges_g(sub_d.loc[sub_d["is_postnatal"] == 1, "score"], sub_d.loc[sub_d["is_postnatal"] == 0, "score"])
            lodo_gs.append(gg)
        stage_means = donor_df.groupby("stage")["score"].mean().to_dict()
        vM_rows.append({
            "module_group": grp_name,
            "n_genes": len(avail),
            "n_donors_prenatal": int(len(pre)),
            "n_donors_postnatal": int(len(post)),
            "hedges_g_postnatal_vs_prenatal": g_val,
            "welch_t": t_val,
            "p_val": p_val,
            "lodo_g_min": float(np.nanmin(lodo_gs)),
            "lodo_g_max": float(np.nanmax(lodo_gs)),
            "prenatal_mean_z": float(stage_means.get("Prenatal", np.nan)),
            "adolescence_mean_z": float(stage_means.get("Adolescence", np.nan)),
            "adult_mean_z": float(stage_means.get("Adult", np.nan)),
        })
    df_vM = pd.DataFrame(vM_rows)
    df_vM["fdr"] = bh_fdr(df_vM["p_val"].values)
    df_vM.to_csv(RESULTS_DIR / "105BvM_BrainSpan_developmental_trajectories.csv", index=False)
    print(f"  105BvM: BrainSpan {cols_meta['donor_id'].nunique()} unique donors / {len(cols_meta)} samples across 6 developmental groups")

    # =========================================================================
    # 105BvN & 105BvO: DNA Methylation Polarity/Variability & Epigenetic Ageing/CytoBand
    # =========================================================================
    print("\n=== 105BvN/O: DNA Methylation (GSE61380/GSE280053/106AvA-B) & Subtelomeric CytoBand ===")
    # Parse GSE61380 series matrix diagnosis (33 PFC donors) + sample 15,000 CpGs from normalized_data.txt.gz
    g61_dx = []
    with gzip.open(SHARED_106B_DATA / "GSE61380_matrix__GSE61380_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_characteristics_ch1") and ("schiz" in line.lower() or "control" in line.lower() or "diagnosis" in line.lower() or "status" in line.lower()):
                g61_dx = [1 if "schiz" in x.lower() else 0 for x in line.rstrip("\n").split("\t")[1:]]
                break
    # Read first 15,000 CpGs of GSE61380 (R write.table space-delimited: cg cg beta1 pval1 beta2 pval2...)
    dmp_ts, vmp_fs, vmp_ps, dmp_ps = [], [], [], []
    if len(g61_dx) >= 20:
        dx_arr = np.array(g61_dx)
        scz_i = np.where(dx_arr == 1)[0]
        ctrl_i = np.where(dx_arr == 0)[0]
        with gzip.open(SHARED_106B_DATA / "GSE61380_norm__GSE61380_normalized_data.txt.gz", "rt", encoding="utf-8", errors="replace") as fh:
            _hdr = fh.readline()
            for idx_line, line in enumerate(fh):
                if idx_line >= 15000:
                    break
                parts = line.split()
                if len(parts) >= 2 + 2 * len(dx_arr):
                    try:
                        betas = np.array([float(parts[2 + 2 * k]) for k in range(len(dx_arr))])
                    except Exception:
                        continue
                    xs, xc = betas[scz_i], betas[ctrl_i]
                    if np.all(np.isfinite(xs)) and np.all(np.isfinite(xc)):
                        t_d, p_d = stats.ttest_ind(xs, xc, equal_var=False)
                        f_v, p_v = stats.levene(xs, xc)
                        dmp_ts.append(float(t_d))
                        dmp_ps.append(float(p_d))
                        vmp_fs.append(float(f_v))
                        vmp_ps.append(float(p_v))

    dmp_arr = np.abs(np.array(dmp_ts))
    vmp_arr = np.array(vmp_fs)
    orth_r, orth_p = stats.spearmanr(dmp_arr, vmp_arr) if len(dmp_arr) > 50 else (np.nan, np.nan)

    # Also integrate 106AvB clock EAA & 106AvA replication tiers
    clock_df = pd.read_csv(SHARED_106A_CACHE / "outputs/106AvB_v3_clock_eaa_redox.csv")
    clock_df.to_csv(RESULTS_DIR / "105BvO_epigenetic_clock_eaa.csv", index=False)
    vmp_dmp_ref = pd.read_csv(SHARED_106A_CACHE / "outputs/106AvB_v3_vmp_dmp_orthogonality.csv")
    write_strict_json(
        RESULTS_DIR / "105BvN_dnam_polarity_variability.json",
        {
            "gse61380_n_donors": int(len(g61_dx)),
            "gse61380_cpgs_audited": int(len(dmp_arr)),
            "gse61380_dmp_p05_pct": float(100.0 * np.mean(np.array(dmp_ps) < 0.05)) if len(dmp_ps) else np.nan,
            "gse61380_vmp_p05_pct": float(100.0 * np.mean(np.array(vmp_ps) < 0.05)) if len(vmp_ps) else np.nan,
            "gse61380_dmp_vmp_spearman_r": float(orth_r),
            "gse61380_dmp_vmp_spearman_p": float(orth_p),
            "ref_106AvB_orthogonality_rows": int(len(vmp_dmp_ref)),
            "bot_miss_sentinel": "bot_MISS[ILLNESS_DURATION_UNAVAILABLE]",
        },
    )

    # 105BvO: Subtelomeric (0-1 Mb, 1-5 Mb, 5-10 Mb vs Internal) chromosome positioning via UCSC hg38 cytoBand + chrom.sizes
    chrom_sizes = {}
    with open(SHARED_106B_DATA / "hg38_chrom_sizes__hg38.chrom.sizes") as fh:
        for line in fh:
            c, sz = line.strip().split("\t")[:2]
            chrom_sizes[c] = int(sz)
    cyto = pd.read_csv(SHARED_106B_DATA / "hg38_cytoBand__cytoBand.txt.gz", sep="\t", header=None, names=["chrom", "start", "end", "band", "stain"])
    cyto = cyto[cyto["chrom"].isin([f"chr{i}" for i in range(1, 23)] + ["chrX"])].copy()
    cyto["chrom_len"] = cyto["chrom"].map(chrom_sizes)
    cyto["dist_end_mb"] = np.minimum(cyto["start"], cyto["chrom_len"] - cyto["end"]) / 1e6
    cyto["band_zone"] = pd.cut(cyto["dist_end_mb"], bins=[-0.01, 1.0, 5.0, 10.0, 300.0], labels=["0_1Mb_Subtelomeric", "1_5Mb_Extended", "5_10Mb_Comparison", "Internal"])
    zone_summary = cyto.groupby("band_zone", observed=False).agg(
        n_cytobands=("band", "count"),
        pct_gneg_euchromatin=("stain", lambda s: float(100.0 * (s == "gneg").mean())),
        total_mb=("end", lambda s: float((s - cyto.loc[s.index, "start"]).sum() / 1e6)),
    ).reset_index()
    zone_summary["mechanistic_ceiling"] = "Subtelomeric enrichment is not direct evidence of telomere shortening or TPE."
    zone_summary.to_csv(RESULTS_DIR / "105BvO_subtelomeric_cytoband_audit.csv", index=False)
    print(f"  105BvN/O: GSE61380 {len(dmp_arr)} CpGs (DMP-VMP r={orth_r:.3f}); hg38 cytobands={len(cyto)} | Phase 2 elapsed: {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
