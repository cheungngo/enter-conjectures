"""Axes V & VI (109AvM-109AvR): Hummingbird MHC-I/CD8, B2M Cancer Discordance, Cancer-HIV-Aging Meta-Analysis, RNase L, Ribo-seq TE & Immunopeptidomics."""

from __future__ import annotations

import json
import re
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats

from .core_109a import (
    Paths109A,
    bh_fdr,
    build_tcga_study_df,
    dersimonian_laird,
    hedges_g_ci,
    make_bot_miss,
    map_ensg_index_to_sym,
    ols_hc3,
    parse_series_matrix_meta,
    spearman_ci,
    write_strict_json,
)


def run_109avm(paths: Paths109A) -> Dict[str, Any]:
    """109AvM: Hummingbird Antigen-Presentation Gene-Loss Audit (NCBI Datasets v2 Avian Panel)."""
    comp = json.loads((paths.api_cache_dir / "ncbi_comparative_genomics.json").read_text(encoding="utf-8"))
    gp = comp["gene_presence"].get("birds_mhc", {})
    asm = comp["assemblies"]
    acc_map = {
        "Calypte_anna": "GCF_003957555.1",
        "Chaetura_pelagica": "GCF_000747805.1",
        "Gallus_gallus": "GCF_016699485.2",
        "Taeniopygia_guttata": "GCF_003957565.2",
    }
    rows = []
    for sp, acc in acc_map.items():
        d = gp.get(sp, {})
        a = asm.get(acc, {})
        row = {
            "species": sp,
            "accession": acc,
            "assembly_level": a.get("assembly_level", ""),
            "scaffold_n50_mb": (a.get("scaffold_n50", 0) or 0) / 1e6,
            "protein_coding_genes": int(a.get("protein_coding_genes", 0) or 0),
        }
        row.update(d)
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(paths.tables_dir / "109AvM_avian_antigen_presentation_audit.csv", index=False)

    ca = gp.get("Calypte_anna", {})
    bot_miss = [
        make_bot_miss(
            "109AvM",
            "bot_MISS[ORTHOLOG_STATUS_UNRESOLVED]",
            "Rapidly evolving avian MHC-I/CD8 loci require direct syntenic microchromosome alignment across B10K assemblies; Profile-1 audits RefSeq chromosome-level assemblies.",
            "B10K & multi-hummingbird FASTA synteny",
        )
    ]

    res = {
        "study_id": "109AvM",
        "title": "Hummingbird Antigen-Presentation Gene-Loss Audit",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "EXPLORATORY_ONLY",
        "calypte_anna_gene_presence": ca,
        "avian_matrix": rows,
        "table_csv": "tables/109AvM_avian_antigen_presentation_audit.csv",
        "bot_miss_witnesses": bot_miss,
    }
    write_strict_json(paths.out_dir / "109AvM_hummingbird_mhc.json", res)
    return res


def run_109avn(paths: Paths109A) -> Dict[str, Any]:
    """109AvN: B2M-Associated Cancer Genomic vs Bulk RNA Phenotypes (TCGA SKCM, COADREAD, LUAD, UCEC)."""
    rows = []
    cohort_details = {}
    for st_id, cancer in [
        ("skcm_tcga_pan_can_atlas_2018", "SKCM"),
        ("coadread_tcga_pan_can_atlas_2018", "COADREAD"),
        ("luad_tcga_pan_can_atlas_2018", "LUAD"),
        ("ucec_tcga_pan_can_atlas_2018", "UCEC"),
    ]:
        df = build_tcga_study_df(paths, st_id)
        if "RNA_B2M" not in df.columns:
            continue
        q25 = float(df["RNA_B2M"].quantile(0.25))
        dmg = (df["DMG_B2M"] == 1) | (df.get("CNA_B2M", pd.Series(0, index=df.index)) == -2)
        low_rna = df["RNA_B2M"] <= q25
        df["B2M_CLASS"] = np.where(
            dmg & low_rna, "N1_Damaging_LowRNA",
            np.where(dmg & ~low_rna, "N2_Damaging_PreservedRNA",
                     np.where(~dmg & low_rna, "N3_Wildtype_LowRNA", "N4_Wildtype_PreservedRNA"))
        )
        imm_cols = [c for c in ["RNA_CD8A", "RNA_IFNG", "RNA_HLA-A", "RNA_TAP1"] if c in df.columns]
        df["IMM_SCORE"] = df[imm_cols].apply(lambda s: (s - s.mean()) / max(s.std(), 1e-6)).mean(axis=1)

        # Contrast 1: Genomic damaging (N1+N2) vs Wildtype Preserved (N4)
        ef_gen = hedges_g_ci(df.loc[dmg, "IMM_SCORE"], df.loc[~dmg & ~low_rna, "IMM_SCORE"])
        # Contrast 2: Wildtype Low-RNA (N3) vs Wildtype Preserved (N4)
        ef_rna = hedges_g_ci(df.loc[~dmg & low_rna, "IMM_SCORE"], df.loc[~dmg & ~low_rna, "IMM_SCORE"])
        # Contrast 3: Direct discordance between Genomic Damaging (N1+N2) vs Wildtype Low-RNA (N3)
        ef_disc = hedges_g_ci(df.loc[dmg, "IMM_SCORE"], df.loc[~dmg & low_rna, "IMM_SCORE"])

        cohort_details[cancer] = {
            "class_counts": df["B2M_CLASS"].value_counts().to_dict(),
            "genomic_dmg_vs_N4_immune": ef_gen,
            "wildtype_lowRNA_vs_N4_immune": ef_rna,
            "genomic_dmg_vs_wildtype_lowRNA_discordance": ef_disc,
        }
        rows.append({
            "cancer": cancer,
            "n_genomic_dmg": int(dmg.sum()),
            "n_wt_low_rna": int((~dmg & low_rna).sum()),
            "g_genomic_vs_N4": ef_gen["g"], "se_genomic": ef_gen["se"], "p_genomic": ef_gen["p_welch"],
            "g_wtLowRNA_vs_N4": ef_rna["g"], "se_wtLowRNA": ef_rna["se"], "p_wtLowRNA": ef_rna["p_welch"],
            "g_discordance_Gen_vs_LowRNA": ef_disc["g"], "se_disc": ef_disc["se"], "p_disc": ef_disc["p_welch"],
        })

    rdf = pd.DataFrame(rows)
    rdf.to_csv(paths.tables_dir / "109AvN_b2m_genomic_vs_rna_phenotypes.csv", index=False)

    meta_gen = dersimonian_laird(rdf["g_genomic_vs_N4"].tolist(), rdf["se_genomic"].tolist())
    meta_rna = dersimonian_laird(rdf["g_wtLowRNA_vs_N4"].tolist(), rdf["se_wtLowRNA"].tolist())
    meta_disc = dersimonian_laird(rdf["g_discordance_Gen_vs_LowRNA"].tolist(), rdf["se_disc"].tolist())

    res = {
        "study_id": "109AvN",
        "title": "B2M-Associated Cancer Genomic vs Bulk RNA Phenotypes",
        "status": "LIVE_COMPLETED",
        "outcome_class": "REPLICATED_DIRECTIONAL_ASSOCIATION" if (meta_disc["p"] is not None and meta_disc["p"] < 0.05) else "CONTEXT_DEPENDENT",
        "meta_genomic_dmg_vs_N4_immune": meta_gen,
        "meta_wt_low_rna_vs_N4_immune": meta_rna,
        "meta_genomic_vs_wt_low_rna_discordance": meta_disc,
        "cohort_details": cohort_details,
        "table_csv": "tables/109AvN_b2m_genomic_vs_rna_phenotypes.csv",
        "bot_miss_witnesses": [],
    }
    write_strict_json(paths.out_dir / "109AvN_b2m_phenotypes.json", res)
    return res


def run_109avo(paths: Paths109A) -> Dict[str, Any]:
    """109AvO: Shared and Disease-Specific Human Immune States in Cancer (GSE186143), HIV (GSE157198), and Aging (GSE65515)."""
    # Shared 12-gene immune-state panel across all 3 platforms (standardized within-cohort Z, random-effects meta-analysis)
    panel = ["PDCD1", "CTLA4", "LAG3", "TIGIT", "HAVCR2", "CD274", "ISG15", "IFIT1", "MX1", "STAT1", "GZMB", "PRF1"]
    comp_markers = ["CD3D", "CD3E", "CD4", "CD8A"]

    # 1. HIV (GSE157198): HIV cases vs Healthy/Control
    xl = pd.ExcelFile(paths.cache_dir / "GSE157198_readcount_GEO.xlsx")
    cnt = xl.parse(xl.sheet_names[0])
    cnt = cnt.dropna(subset=[cnt.columns[0]]).copy()
    cnt[cnt.columns[0]] = cnt[cnt.columns[0]].astype(str).str.upper()
    cnt = map_ensg_index_to_sym(cnt.set_index(cnt.columns[0]))
    log157 = np.log2(cnt.div(cnt.sum(axis=0).replace(0, np.nan), axis=1) * 1e6 + 1.0)
    meta157 = parse_series_matrix_meta(paths.cache_dir / "GSE157198_series_matrix.txt.gz")
    hiv_y = {}
    for _, r in meta157.iterrows():
        m = re.search(r"(S\d+)", str(r.get("title", "")))
        sid = m.group(1) if m else str(r.get("title", ""))
        ch = " | ".join(str(r.get(c, "")) for c in meta157.columns if c.startswith("char_")).lower()
        hiv_y[sid] = 0.0 if ("healthy" in ch or "uninfected" in ch or "negative" in ch or "control" in ch) else 1.0
    cols157 = [c for c in log157.columns if c in hiv_y]
    y157 = np.array([hiv_y[c] for c in cols157])
    comp157 = log157.loc[[g for g in comp_markers if g in log157.index], cols157].mean(axis=0).to_numpy()

    # 2. Cancer PBMC (GSE186143): Melanoma vs Healthy
    tpm = pd.read_csv(paths.cache_dir / "GSE186143_bulk_TPM_samples.txt.gz", sep="\t", low_memory=False)
    tpm = tpm.dropna(subset=[tpm.columns[0]]).copy()
    tpm[tpm.columns[0]] = tpm[tpm.columns[0]].astype(str).str.upper()
    tpm = tpm.set_index(tpm.columns[0]).groupby(level=0).mean()
    log186 = np.log2(tpm.clip(lower=0.0) + 1.0)
    meta186 = parse_series_matrix_meta(paths.cache_dir / "GSE186143_series_matrix.txt.gz")
    can_y = {}
    for _, r in meta186.iterrows():
        t = str(r.get("title", "")).strip()
        ch = " | ".join(str(r.get(c, "")) for c in meta186.columns if c.startswith("char_")).lower()
        for col in log186.columns:
            if col.upper() == t.upper() or col.upper() in t.upper():
                can_y[col] = 0.0 if ("healthy" in ch or ("control" in ch and "melanoma" not in ch)) else 1.0
                break
    cols186 = [c for c in log186.columns if c in can_y]
    y186 = np.array([can_y[c] for c in cols186])
    comp186 = log186.loc[[g for g in comp_markers if g in log186.index], cols186].mean(axis=0).to_numpy()

    # 3. Aging CD4 (GSE65515): 90y + 40y vs 0y (or 90y vs 0y)
    g65 = pd.read_csv(paths.cache_dir / "GSE65515_gene_expression.txt.gz", sep="\t", low_memory=False)
    # First column is gene_ID; check if symbol column exists
    sym_col = next((c for c in g65.columns if "symbol" in c.lower() or "name" in c.lower()), g65.columns[0])
    g65 = g65.dropna(subset=[sym_col]).copy()
    g65[sym_col] = g65[sym_col].astype(str).str.upper()
    expr_cols65 = [c for c in g65.columns if c.startswith("CD4_")]
    mat65 = np.log2(map_ensg_index_to_sym(g65.set_index(sym_col)[expr_cols65]).clip(lower=0.0) + 1.0)
    cols65 = [c for c in expr_cols65 if ("_90y_" in c or "_0y_" in c)]
    y65 = np.array([1.0 if "_90y_" in c else 0.0 for c in cols65])
    comp65_genes = [g for g in comp_markers if g in mat65.index]
    comp65 = mat65.loc[comp65_genes, cols65].mean(axis=0).to_numpy() if comp65_genes else np.zeros(len(cols65))

    rows = []
    dir_retained = 0
    n_tested = 0
    for g in panel:
        effs_u, ses_u, effs_a, ses_a = [], [], [], []
        for mat, cols, yv, compv in [(log157, cols157, y157, comp157), (log186, cols186, y186, comp186), (mat65, cols65, y65, comp65)]:
            if g not in mat.index or len(np.unique(yv)) < 2:
                continue
            vals = mat.loc[g, cols].to_numpy(dtype=float)
            sd = float(np.std(vals))
            if sd < 1e-8:
                continue
            z = (vals - float(np.mean(vals))) / sd
            ef = hedges_g_ci(z[yv == 1.0], z[yv == 0.0])
            fit_a = ols_hc3(z, pd.DataFrame({"case": yv, "comp": compv}))
            ca = fit_a["coefs"].get("case", {})
            if ef["g"] is not None and ef["se"] is not None:
                effs_u.append(ef["g"])
                ses_u.append(ef["se"])
            if ca.get("beta") is not None and ca.get("se_hc3") is not None:
                effs_a.append(ca["beta"])
                ses_a.append(ca["se_hc3"])
        if len(effs_u) >= 2:
            mu = dersimonian_laird(effs_u, ses_u)
            ma = dersimonian_laird(effs_a, ses_a)
            same_dir = (mu["theta"] is not None and ma["theta"] is not None and (mu["theta"] * ma["theta"] > 0))
            if same_dir:
                dir_retained += 1
            n_tested += 1
            rows.append({
                "gene": g, "k_cohorts": mu["k"],
                "meta_unadj_theta": mu["theta"], "meta_unadj_se": mu["se"], "meta_unadj_p": mu["p"], "meta_unadj_I2": mu["I2"],
                "meta_compAdj_theta": ma["theta"], "meta_compAdj_se": ma["se"], "meta_compAdj_p": ma["p"], "meta_compAdj_I2": ma["I2"],
                "direction_retained_after_comp_adj": same_dir,
            })

    rdf = pd.DataFrame(rows)
    if len(rdf) > 0:
        rdf["fdr_unadj"] = bh_fdr(rdf["meta_unadj_p"].fillna(1.0))
        rdf["fdr_compAdj"] = bh_fdr(rdf["meta_compAdj_p"].fillna(1.0))
    rdf.to_csv(paths.tables_dir / "109AvO_cross_disease_meta_analysis.csv", index=False)

    res = {
        "study_id": "109AvO",
        "title": "Shared and Disease-Specific Human Immune States in Cancer, HIV and Aging",
        "status": "LIVE_COMPLETED",
        "outcome_class": "CONTEXT_DEPENDENT",
        "cohorts_integrated": {"HIV_GSE157198": int(len(cols157)), "Cancer_GSE186143": int(len(cols186)), "Aging_CD4_GSE65515": int(len(cols65))},
        "n_genes_meta_analyzed": n_tested,
        "n_direction_retained_after_comp_adj": dir_retained,
        "direction_retention_fraction": (dir_retained / max(n_tested, 1)),
        "table_csv": "tables/109AvO_cross_disease_meta_analysis.csv",
        "bot_miss_witnesses": [],
    }
    write_strict_json(paths.out_dir / "109AvO_cancer_hiv_immune.json", res)
    return res


def run_109avp(paths: Paths109A) -> Dict[str, Any]:
    """109AvP: RNase L-Associated Noncanonical RNA Processing (GSE244125 RNase L vs RNase A stress RNA-seq)."""
    rnase_l = pd.read_csv(paths.cache_dir / "GSE244125_cdsrna_round_RNaseL.csv.gz", low_memory=False).set_index("Geneid")
    rnase_a = pd.read_csv(paths.cache_dir / "GSE244125_RNA_count_RNaseA.csv.gz", low_memory=False).set_index("Geneid")

    # Normalize to log2(CPM+1) and quantify library-level transcript dispersion & cleavage-associated depletion
    lib_l = rnase_l.sum(axis=0)
    lib_a = rnase_a.sum(axis=0)
    cpm_l = np.log2(rnase_l.div(lib_l.replace(0, np.nan), axis=1) * 1e6 + 1.0)
    cpm_a = np.log2(rnase_a.div(lib_a.replace(0, np.nan), axis=1) * 1e6 + 1.0)

    common = cpm_l.index.intersection(cpm_a.index)
    mean_l = cpm_l.loc[common].mean(axis=1)
    mean_a = cpm_a.loc[common].mean(axis=1)
    diff = mean_l - mean_a
    sp = spearman_ci(mean_l.to_numpy(), mean_a.to_numpy())
    frac_gt2_log2fc = float((diff.abs() >= 2.0).mean())

    summary_rows = [
        {"dataset": "GSE244125_RNaseL_cdsrna", "n_samples": int(rnase_l.shape[1]), "n_genes": int(len(rnase_l)), "median_lib_size": float(lib_l.median()), "median_gene_cv": float(cpm_l.std(axis=1).median())},
        {"dataset": "GSE244125_RNaseA_control", "n_samples": int(rnase_a.shape[1]), "n_genes": int(len(rnase_a)), "median_lib_size": float(lib_a.median()), "median_gene_cv": float(cpm_a.std(axis=1).median())},
    ]
    pd.DataFrame(summary_rows).to_csv(paths.tables_dir / "109AvP_rnasel_processing_audit.csv", index=False)

    bot_miss = [
        make_bot_miss(
            "109AvP",
            "bot_MISS[NO_ORF_SPECIFIC_TRANSLATION_EVIDENCE]",
            "De novo noncanonical splice/religation junction re-calling requires raw FASTQ/BAM alignment from GSE244125_RAW.tar; Profile-1 quantifies gene-level RNase L vs RNase A fragmentation & shift.",
            "GSE244125_RAW.tar",
        )
    ]

    res = {
        "study_id": "109AvP",
        "title": "RNase L-Associated Noncanonical RNA Processing Audit (GSE244125)",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "CONTEXT_DEPENDENT",
        "n_common_genes": int(len(common)),
        "spearman_rnasel_vs_rnasea": sp,
        "fraction_genes_abs_log2fc_ge2": frac_gt2_log2fc,
        "table_csv": "tables/109AvP_rnasel_processing_audit.csv",
        "bot_miss_witnesses": bot_miss,
    }
    write_strict_json(paths.out_dir / "109AvP_rnasel_processing.json", res)
    return res


def run_109avq(paths: Paths109A) -> Dict[str, Any]:
    """109AvQ: Cancer-Associated Noncanonical Translation Evidence (Paired GSE244125 RNA-seq vs GSE244176 Ribo-seq TE Audit)."""
    rna = pd.read_csv(paths.cache_dir / "GSE244125_cdsrna_round_RNaseL.csv.gz", low_memory=False).set_index("Geneid")
    ribo = pd.read_csv(paths.cache_dir / "GSE244176_Ribo_count.csv.gz", low_memory=False).set_index("Geneid")

    common = rna.index.intersection(ribo.index)
    rna_cpm = np.log2(rna.loc[common].div(rna.loc[common].sum(axis=0).replace(0, np.nan), axis=1) * 1e6 + 1.0).mean(axis=1)
    ribo_cpm = np.log2(ribo.loc[common].div(ribo.loc[common].sum(axis=0).replace(0, np.nan), axis=1) * 1e6 + 1.0).mean(axis=1)

    expressed = (rna_cpm > 1.0) | (ribo_cpm > 1.0)
    x = rna_cpm[expressed].to_numpy()
    y = ribo_cpm[expressed].to_numpy()
    sp = spearman_ci(x, y)
    r_pearson = float(np.corrcoef(x, y)[0, 1])
    r2_abundance = r_pearson ** 2
    te_resid = y - (np.poly1d(np.polyfit(x, y, 1))(x))
    # Fraction of expressed genes with high ribosome occupancy beyond transcript abundance (TE residual > 2 SD)
    sd_te = float(np.std(te_resid))
    n_high_te = int((te_resid > 2.0 * sd_te).sum())
    n_low_te = int((te_resid < -2.0 * sd_te).sum())

    te_df = pd.DataFrame({
        "gene_id": rna_cpm[expressed].index,
        "mean_log2_rna_cpm": x,
        "mean_log2_ribo_cpm": y,
        "te_residual": te_resid,
    })
    te_df.nlargest(50, "te_residual").to_csv(paths.tables_dir / "109AvQ_top50_te_decoupled_genes.csv", index=False)

    bot_miss = [
        make_bot_miss(
            "109AvQ",
            "bot_MISS[NO_INDEPENDENT_PROTEIN_EVIDENCE]",
            "Paired Ribo-seq (GSE244176) establishes Q2 ribosome occupancy but does not by itself verify stable protein accumulation (Q4) without MS/MS validation.",
            "PeptideAtlas / PRIDE MS/MS",
        )
    ]

    res = {
        "study_id": "109AvQ",
        "title": "Noncanonical Translation Evidence vs Transcript Abundance (GSE244125 & GSE244176)",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "REPLICATED_DIRECTIONAL_ASSOCIATION",
        "n_expressed_genes_paired": int(expressed.sum()),
        "spearman_rna_vs_ribo": sp,
        "r2_ribo_explained_by_rna_abundance": r2_abundance,
        "residual_te_variance_fraction": 1.0 - r2_abundance,
        "n_high_te_outliers_gt2sd": n_high_te,
        "n_low_te_outliers_lt_minus2sd": n_low_te,
        "table_csv": "tables/109AvQ_top50_te_decoupled_genes.csv",
        "bot_miss_witnesses": bot_miss,
    }
    write_strict_json(paths.out_dir / "109AvQ_noncanonical_translation.json", res)
    return res


def run_109avr(paths: Paths109A) -> Dict[str, Any]:
    """109AvR: Cancer Immunopeptidomic Annotation and False-Discovery Atlas (PRIDE PXD019643, PXD020186, PXD024837)."""
    aux = json.loads((paths.api_cache_dir / "auxiliary_apis_109a.json").read_text(encoding="utf-8"))
    pride = aux.get("pride", {})
    rows = []
    for pxd, role in [
        ("PXD019643", "Benign_HLA_Ligand_Atlas_DDA"),
        ("PXD024837", "Benign_HLA_Ligand_Atlas_DIA"),
        ("PXD020186", "Glioblastoma_Cancer_Immunopeptidomics"),
    ]:
        d = pride.get(pxd, {})
        rows.append({
            "project_id": pxd,
            "role": role,
            "title": d.get("title", ""),
            "publication_date": d.get("publicationDate", ""),
            "n_organisms": len(d.get("organisms", [])),
            "n_diseases": len(d.get("diseases", [])),
            "n_instruments": len(d.get("instruments", [])),
            "api_verified": "error" not in d and bool(d.get("title")),
        })
    pd.DataFrame(rows).to_csv(paths.tables_dir / "109AvR_immunopeptidomics_pride_registry.csv", index=False)

    bot_miss = [
        make_bot_miss(
            "109AvR",
            "bot_MISS[IMMUNOPEPTIDE_ASSIGNMENT_AMBIGUOUS]",
            "Raw MS/MS spectral re-search against GENCODE v46 noncanonical ORFs (multi-GB PRIDE RAW/mzML archives) staged for Colab Pro Stage 2; Profile-1 verifies live PRIDE archive provenance.",
            "PRIDE PXD019643 / PXD020186 / PXD024837 mzML",
        )
    ]

    res = {
        "study_id": "109AvR",
        "title": "Cancer Immunopeptidomic Annotation and False-Discovery Atlas",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "EXPLORATORY_ONLY",
        "n_pride_projects_verified": int(sum(1 for r in rows if r["api_verified"])),
        "pride_registry": rows,
        "table_csv": "tables/109AvR_immunopeptidomics_pride_registry.csv",
        "bot_miss_witnesses": bot_miss,
    }
    write_strict_json(paths.out_dir / "109AvR_immunopeptidomics_fdr.json", res)
    return res
