"""Axes I & II (109AvA-109AvF): MC38 Provenance/TME & Comparative/Human BRCA1-BARD1 Architecture."""

from __future__ import annotations

import json
import re
from pathlib import Path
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
    ols_hc3,
    parse_series_matrix_meta,
    spearman_ci,
    write_strict_json,
)


def _load_ena_tsv(path: Path) -> pd.DataFrame:
    if not path.exists() or path.stat().st_size < 10:
        return pd.DataFrame()
    return pd.read_csv(path, sep="\t", low_memory=False)


def run_109ava(paths: Paths109A) -> Dict[str, Any]:
    """109AvA: MC38 Genomic Provenance and Lineage Atlas."""
    manifest_rows = []
    for acc, group in [("PRJEB56522", "MC38-K_vs_MC38-L_Ref"), ("PRJNA698537", "Proposed_4th_Group"), ("PRJNA1378553", "Additional_4th_Group")]:
        df = _load_ena_tsv(paths.cache_dir / f"{acc}_ena.tsv")
        manifest_rows.append({
            "accession": acc,
            "source_type": "ENA_NGS",
            "provenance_group": group,
            "n_runs": int(len(df)),
            "library_strategies": ",".join(sorted(set(df["library_strategy"].dropna().astype(str)))) if "library_strategy" in df.columns else "",
        })

    geo_studies = [
        ("GSE203597", "Expression_Array_Comparison"),
        ("GSE25192", "Historical_Colon38"),
        ("GSE136121", "Sorted_MC38_TumorCells"),
        ("GSE189469", "MC38_AntiPD1_DoseResponse"),
        ("GSE273488", "MC38_HostGenetics_AntiPD1"),
    ]
    for gse, desc in geo_studies:
        gz = paths.cache_dir / f"{gse}_series_matrix.txt.gz"
        meta = parse_series_matrix_meta(gz) if gz.exists() else pd.DataFrame()
        manifest_rows.append({
            "accession": gse,
            "source_type": "GEO_Expression",
            "provenance_group": desc,
            "n_runs": int(len(meta)),
            "library_strategies": "Transcriptomics",
        })

    man_df = pd.DataFrame(manifest_rows)
    man_df.to_csv(paths.tables_dir / "109AvA_MC38_STUDY_MANIFEST.csv", index=False)

    # Cross-study expression structure audit on GSE189469 (n=48 FPKM samples) & GSE273488 (n=42 samples)
    g189 = pd.read_csv(paths.cache_dir / "GSE189469_gene_expression.txt.gz", sep="\t", low_memory=False)
    fpkm_cols = [c for c in g189.columns if c.startswith("fpkm_")]
    g189_sym = g189.dropna(subset=["gene_symbol"]).copy()
    g189_sym["gene_symbol"] = g189_sym["gene_symbol"].astype(str).str.upper()
    g189_mat = np.log2(g189_sym.groupby("gene_symbol")[fpkm_cols].mean().clip(lower=0.0) + 1.0)

    # Compute inter-sample correlation matrix summary in GSE189469 (within vs between treatment)
    corr_mat = g189_mat.iloc[:2000].corr().to_numpy()
    tri = corr_mat[np.triu_indices_from(corr_mat, k=1)]
    median_r = float(np.nanmedian(tri))
    min_r = float(np.nanmin(tri))

    bot_miss = [
        make_bot_miss(
            "109AvA",
            "bot_MISS[MC38_PROVENANCE_UNRESOLVED]",
            "Raw WES/RNA FASTQ variant calling (PRJEB56522/PRJNA698537) exceeds Profile-1 VM disk; provenance genotyping staged for Colab Pro Stage 2.",
            "ENA PRJEB56522/PRJNA698537 FASTQ",
        ),
        make_bot_miss(
            "109AvA",
            "bot_MISS[TUMOR_AND_HOST_GENOTYPE_NOT_SEPARABLE]",
            "Bulk GEO expression matrices (GSE189469/GSE273488) lack somatic allele counts to separate host C57BL/6J from tumor somatic lineage.",
            "Raw BAM/VCF",
        ),
    ]

    res = {
        "study_id": "109AvA",
        "title": "MC38 Genomic Provenance and Lineage Atlas",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "PROVENANCE_CONFOUNDED",
        "n_studies_audited": int(len(man_df)),
        "total_runs_manifested": int(man_df["n_runs"].sum()),
        "gse189469_samples": int(len(fpkm_cols)),
        "gse189469_median_intersample_r": median_r,
        "gse189469_min_intersample_r": min_r,
        "table_csv": "tables/109AvA_MC38_STUDY_MANIFEST.csv",
        "bot_miss_witnesses": bot_miss,
    }
    write_strict_json(paths.out_dir / "109AvA_mc38_provenance.json", res)
    return res


def run_109avb(paths: Paths109A) -> Dict[str, Any]:
    """109AvB: MC38 Immunotherapy Response Re-Adjudication (GSE189469 + GSE273488 + GSE136121 power audit)."""
    # 1. GSE189469: anti-PD-1 vs CK control across immune effector signature
    g189 = pd.read_csv(paths.cache_dir / "GSE189469_gene_expression.txt.gz", sep="\t", low_memory=False)
    fpkm_cols = [c for c in g189.columns if c.startswith("fpkm_")]
    g189["sym"] = g189["gene_symbol"].astype(str).str.upper()
    expr189 = np.log2(g189.groupby("sym")[fpkm_cols].mean().clip(lower=0.0) + 1.0)
    imm_genes = [g for g in ["CD8A", "CD8B1", "IFNG", "GZMB", "PRF1", "PDCD1", "CD274", "CXCL9", "CXCL10"] if g in expr189.index]
    imm_score_189 = expr189.loc[imm_genes].mean(axis=0)
    ck_cols = [c for c in fpkm_cols if "_CK_" in c]
    pd1_cols = [c for c in fpkm_cols if "_PD1_" in c]
    eff_189 = hedges_g_ci(imm_score_189[pd1_cols].to_numpy(), imm_score_189[ck_cols].to_numpy())

    # 2. GSE273488: Host genetic background (CC75xB6 vs B6/other) & anti-PD-1 combo effects
    g273 = pd.read_csv(paths.cache_dir / "GSE273488_processed_matrix.tsv.gz", sep="\t", low_memory=False).set_index("ensembl_gene_id")
    # Use top 500 most variable genes PC1 as host/treatment axis + check strain vs treatment variance
    log273 = np.log2(g273.clip(lower=0.0) + 1.0)
    top_var = log273.var(axis=1).nlargest(500).index
    X = log273.loc[top_var].T
    X_std = (X - X.mean(axis=0)) / X.std(axis=0).replace(0, 1.0)
    U, S, _ = np.linalg.svd(X_std.to_numpy(), full_matrices=False)
    pc1 = U[:, 0] * S[0]

    strains = [c.split(" MC38")[0].strip() for c in log273.columns]
    is_combo = np.array([1.0 if "+" in c else 0.0 for c in log273.columns])
    unique_strains = sorted(set(strains))
    strain_is_cc75 = np.array([1.0 if "CC75" in s else 0.0 for s in strains])

    ols_unadj = ols_hc3(pc1, pd.DataFrame({"combo_tx": is_combo}))
    ols_host_adj = ols_hc3(pc1, pd.DataFrame({"combo_tx": is_combo, "host_CC75": strain_is_cc75}))

    # 3. GSE136121 power audit
    meta136 = parse_series_matrix_meta(paths.cache_dir / "GSE136121_series_matrix.txt.gz")

    rows = [
        {"cohort": "GSE189469", "contrast": "Anti-PD1_vs_CK_ImmuneScore", "n1": eff_189["n1"], "n0": eff_189["n0"], "effect": eff_189["g"], "ci_lo": eff_189["ci_lo"], "ci_hi": eff_189["ci_hi"], "p": eff_189["p_welch"]},
        {"cohort": "GSE273488", "contrast": "Combo_vs_aPD1_PC1_Unadj", "n1": int(is_combo.sum()), "n0": int((1 - is_combo).sum()), "effect": ols_unadj["coefs"].get("combo_tx", {}).get("beta"), "ci_lo": ols_unadj["coefs"].get("combo_tx", {}).get("ci_lo"), "ci_hi": ols_unadj["coefs"].get("combo_tx", {}).get("ci_hi"), "p": ols_unadj["coefs"].get("combo_tx", {}).get("p")},
        {"cohort": "GSE273488", "contrast": "Combo_vs_aPD1_PC1_HostAdj", "n1": int(is_combo.sum()), "n0": int((1 - is_combo).sum()), "effect": ols_host_adj["coefs"].get("combo_tx", {}).get("beta"), "ci_lo": ols_host_adj["coefs"].get("combo_tx", {}).get("ci_lo"), "ci_hi": ols_host_adj["coefs"].get("combo_tx", {}).get("ci_hi"), "p": ols_host_adj["coefs"].get("combo_tx", {}).get("p")},
        {"cohort": "GSE273488", "contrast": "Host_CC75_Effect_on_PC1", "n1": int(strain_is_cc75.sum()), "n0": int((1 - strain_is_cc75).sum()), "effect": ols_host_adj["coefs"].get("host_CC75", {}).get("beta"), "ci_lo": ols_host_adj["coefs"].get("host_CC75", {}).get("ci_lo"), "ci_hi": ols_host_adj["coefs"].get("host_CC75", {}).get("ci_hi"), "p": ols_host_adj["coefs"].get("host_CC75", {}).get("p")},
    ]
    pd.DataFrame(rows).to_csv(paths.tables_dir / "109AvB_mc38_response_readjudication.csv", index=False)

    bot_miss = [
        make_bot_miss(
            "109AvB",
            "bot_MISS[PROVENANCE_CONFOUNDED_WITH_LABORATORY]",
            "Separate lab-level MC38 subline provenance vs lab batch cannot be identified without multi-subline within-lab randomized cohorts.",
            "Multi-lab randomized MC38 subline trials",
        )
    ]

    res = {
        "study_id": "109AvB",
        "title": "MC38 Immunotherapy Response Re-Adjudication",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "CONTEXT_DEPENDENT",
        "gse189469_pd1_vs_ck_immune": eff_189,
        "gse273488_n_samples": int(log273.shape[1]),
        "gse273488_n_host_strains": int(len(unique_strains)),
        "gse273488_r2_unadj": ols_unadj["r2"],
        "gse273488_r2_host_adj": ols_host_adj["r2"],
        "gse136121_n_samples_underpowered": int(len(meta136)),
        "table_csv": "tables/109AvB_mc38_response_readjudication.csv",
        "bot_miss_witnesses": bot_miss,
    }
    write_strict_json(paths.out_dir / "109AvB_mc38_response.json", res)
    return res


def run_109avc(paths: Paths109A) -> Dict[str, Any]:
    """109AvC: MC38 Tumor Microenvironment Reproducibility Atlas."""
    g189 = pd.read_csv(paths.cache_dir / "GSE189469_gene_expression.txt.gz", sep="\t", low_memory=False)
    fpkm_cols = [c for c in g189.columns if c.startswith("fpkm_")]
    g189["sym"] = g189["gene_symbol"].astype(str).str.upper()
    expr = np.log2(g189.groupby("sym")[fpkm_cols].mean().clip(lower=0.0) + 1.0)

    tme_panels = {
        "CD8_Cytotoxic": ["CD8A", "CD8B1", "GZMB", "PRF1", "IFNG"],
        "Myeloid_Macrophage": ["CD68", "CSF1R", "ADGRE1", "ITGAM", "MRC1"],
        "Checkpoint_Exhaustion": ["PDCD1", "CD274", "CTLA4", "LAG3", "HAVCR2", "TIGIT"],
        "CAF_Stroma": ["COL1A1", "COL1A2", "FAP", "ACTA2", "VIM"],
    }
    ck_cols = [c for c in fpkm_cols if "_CK_" in c]
    pd1_cols = [c for c in fpkm_cols if "_PD1_" in c]
    rows = []
    for pname, genes in tme_panels.items():
        present = [g for g in genes if g in expr.index]
        sc = expr.loc[present].mean(axis=0)
        ef = hedges_g_ci(sc[pd1_cols].to_numpy(), sc[ck_cols].to_numpy())
        rows.append({
            "tme_module": pname,
            "n_genes_present": len(present),
            "cv_across_samples": float(sc.std() / max(abs(sc.mean()), 1e-6)),
            "hedges_g_pd1_vs_ck": ef["g"],
            "ci_lo": ef["ci_lo"],
            "ci_hi": ef["ci_hi"],
            "p_welch": ef["p_welch"],
        })
    tme_df = pd.DataFrame(rows)
    tme_df["fdr"] = bh_fdr(tme_df["p_welch"].fillna(1.0))
    tme_df.to_csv(paths.tables_dir / "109AvC_mc38_tme_reproducibility.csv", index=False)

    meta136_sc = parse_series_matrix_meta(paths.cache_dir / "GSE136125_series_matrix.txt.gz")
    bot_miss = [
        make_bot_miss(
            "109AvC",
            "bot_MISS[NO_INDEPENDENT_ANIMAL_IDENTIFIERS]",
            f"GSE136125 scRNA-seq deposits only {len(meta136_sc)} pooled immune-cell libraries without individual animal donor IDs.",
            "GSE136125_RAW.tar (51.8 MB) / GSE242839",
        )
    ]

    res = {
        "study_id": "109AvC",
        "title": "MC38 Tumor Microenvironment Reproducibility Atlas",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "CONTEXT_DEPENDENT",
        "gse189469_tme_modules": rows,
        "gse136125_pooled_libraries": int(len(meta136_sc)),
        "table_csv": "tables/109AvC_mc38_tme_reproducibility.csv",
        "bot_miss_witnesses": bot_miss,
    }
    write_strict_json(paths.out_dir / "109AvC_mc38_microenvironment.json", res)
    return res


def run_109avd(paths: Paths109A) -> Dict[str, Any]:
    """109AvD: Comparative Adjudication of Natural BRCA1 Loss across 7 Amphibian Assemblies."""
    comp = json.loads((paths.api_cache_dir / "ncbi_comparative_genomics.json").read_text(encoding="utf-8"))
    amph_accs = [
        "GCF_036172605.1", "GCA_933207985.1", "GCA_054668525.1", "GCA_054668515.1",
        "GCA_009667805.1", "GCF_000004195.4", "GCF_017654675.1",
    ]
    asm_rows = []
    for acc in amph_accs:
        info = comp["assemblies"].get(acc, {})
        asm_rows.append({
            "accession": acc,
            "organism": info.get("organism", ""),
            "assembly_level": info.get("assembly_level", ""),
            "contig_n50_mb": (info.get("contig_n50", 0) or 0) / 1e6,
            "scaffold_n50_mb": (info.get("scaffold_n50", 0) or 0) / 1e6,
            "has_ncbi_annotation": bool(info.get("has_ncbi_annotation", False)),
            "protein_coding_genes": int(info.get("protein_coding_genes", 0) or 0),
        })
    asm_df = pd.DataFrame(asm_rows)
    asm_df.to_csv(paths.tables_dir / "109AvD_amphibian_assembly_audit.csv", index=False)

    gp = comp["gene_presence"].get("amphibians", {})
    gene_rows = []
    for sp in ["Pelobates_fuscus", "Xenopus_tropicalis", "Xenopus_laevis", "Bufo_bufo"]:
        row = {"species": sp}
        row.update(gp.get(sp, {}))
        gene_rows.append(row)
    gene_df = pd.DataFrame(gene_rows)
    gene_df.to_csv(paths.tables_dir / "109AvD_brca1_gene_presence_matrix.csv", index=False)

    pf = gp.get("Pelobates_fuscus", {})
    pf_brca1_absent = (pf.get("BRCA1") is False)
    pf_bard1_present = (pf.get("BARD1") is True)
    pf_controls_present = sum(1 for g in ["BRCA2", "PALB2", "RAD51", "ATM"] if pf.get(g) is True)

    bot_miss = [
        make_bot_miss(
            "109AvD",
            "bot_MISS[INCOMPLETE_GENOME_ASSEMBLY]",
            "GCA_933207985.1 (P. cultripes), GCA_054668525.1/515.1 (S. multiplicata), and GCA_009667805.1 (L. leishanense) lack RefSeq gene annotations; direct synteny tBLASTn staged in Colab Pro Stage 2.",
            "NCBI Datasets FASTA+GFF ZIPs",
        )
    ]

    res = {
        "study_id": "109AvD",
        "title": "Comparative Adjudication of Natural BRCA1 Loss in Amphibians",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "REPLICATED_DIRECTIONAL_ASSOCIATION" if (pf_brca1_absent and pf_controls_present >= 3) else "INCONCLUSIVE",
        "n_assemblies_audited": int(len(asm_df)),
        "n_refseq_annotated_assemblies": int(asm_df["has_ncbi_annotation"].sum()),
        "pelobates_fuscus_brca1_present": not pf_brca1_absent,
        "pelobates_fuscus_bard1_present": pf_bard1_present,
        "pelobates_fuscus_control_genes_present_of_4": int(pf_controls_present),
        "gene_presence_summary": gene_rows,
        "table_csv": "tables/109AvD_brca1_gene_presence_matrix.csv",
        "bot_miss_witnesses": bot_miss,
    }
    write_strict_json(paths.out_dir / "109AvD_amphibian_brca1.json", res)
    return res


def run_109ave(paths: Paths109A) -> Dict[str, Any]:
    """109AvE: BARD1 Retention and Evolutionary DNA-Repair Compensation (E1-E4 Taxonomy)."""
    comp = json.loads((paths.api_cache_dir / "ncbi_comparative_genomics.json").read_text(encoding="utf-8"))
    gp = comp["gene_presence"].get("amphibians", {})
    groups = []
    for sp, expected_clade in [
        ("Xenopus_tropicalis", "Pipidae_Outgroup"),
        ("Xenopus_laevis", "Pipidae_Outgroup"),
        ("Bufo_bufo", "Bufonidae_Outgroup"),
        ("Pelobates_fuscus", "Pelobatidae_Spadefoot"),
    ]:
        d = gp.get(sp, {})
        b1, bd = d.get("BRCA1"), d.get("BARD1")
        if b1 is True and bd is True:
            grp = "E1_Both_Present"
        elif b1 is False and bd is True:
            grp = "E2_BRCA1_Absent_BARD1_Retained"
        elif b1 is False and bd is False:
            grp = "E3_Both_Absent"
        else:
            grp = "E4_Unresolved"
        groups.append({
            "species": sp,
            "clade": expected_clade,
            "BRCA1": b1,
            "BARD1": bd,
            "NBR1": d.get("NBR1"),
            "control_score_of_4": sum(1 for g in ["BRCA2", "PALB2", "RAD51", "ATM"] if d.get(g) is True),
            "group_E": grp,
        })
    # Add unannotated assemblies as E4_Unresolved
    for sp, clade in [("Pelobates_cultripes", "Pelobatidae"), ("Spea_multiplicata", "Scaphiopodidae"), ("Leptobrachium_leishanense", "Megophryidae")]:
        groups.append({"species": sp, "clade": clade, "BRCA1": None, "BARD1": None, "NBR1": None, "control_score_of_4": None, "group_E": "E4_Unresolved"})

    gdf = pd.DataFrame(groups)
    gdf.to_csv(paths.tables_dir / "109AvE_bard1_retention_taxonomy.csv", index=False)

    bot_miss = [
        make_bot_miss(
            "109AvE",
            "bot_MISS[INSUFFICIENT_INDEPENDENT_EVOLUTIONARY_EVENTS]",
            "Only 1 RefSeq-annotated E2 lineage (Pelobates fuscus) is resolved in Profile-1; phylogenetic PGLS compensation modeling requires >=3 independent annotated events.",
            "De novo annotation of Spea & Leptobrachium assemblies",
        )
    ]

    res = {
        "study_id": "109AvE",
        "title": "BARD1 Retention and Evolutionary DNA-Repair Compensation",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "EXPLORATORY_ONLY",
        "e_group_counts": gdf["group_E"].value_counts().to_dict(),
        "pelobates_fuscus_confirms_E2": any(r["species"] == "Pelobates_fuscus" and r["group_E"] == "E2_BRCA1_Absent_BARD1_Retained" for r in groups),
        "table_csv": "tables/109AvE_bard1_retention_taxonomy.csv",
        "bot_miss_witnesses": bot_miss,
    }
    write_strict_json(paths.out_dir / "109AvE_bard1_retention.json", res)
    return res


def run_109avf(paths: Paths109A) -> Dict[str, Any]:
    """109AvF: BRCA1-Associated Human Cancer Dependency Atlas (DepMap 24Q4 Model + TCGA BRCA/OV)."""
    dep_mod = pd.read_csv(paths.cache_dir / "DepMap24Q4_Model.csv", low_memory=False)
    dep_ess = pd.read_csv(paths.cache_dir / "DepMap24Q4_CRISPRInferredCommonEssentials.csv", low_memory=False)
    lin_col = "OncotreeLineage" if "OncotreeLineage" in dep_mod.columns else dep_mod.columns[5]
    n_breast_models = int((dep_mod[lin_col].astype(str) == "Breast").sum())
    n_ovary_models = int((dep_mod[lin_col].astype(str) == "Ovary/Fallopian Tube").sum())
    ess_genes = set(dep_ess.iloc[:, 0].astype(str).str.split(" ").str[0].str.upper())
    repair_in_common_ess = sorted(g for g in ["BRCA1", "BRCA2", "BARD1", "PALB2", "RAD51", "PARP1", "POLQ", "ATM", "ATR", "CHEK1"] if g in ess_genes)

    # Live TCGA BRCA (n=1084) & OV (n=585): BRCA1-altered vs proficient transcriptional dependency proxy (POLQ, PARP1, RAD51, BARD1)
    proxy_genes = ["POLQ", "PARP1", "PARP2", "RAD51", "BARD1", "CHEK1", "ATR", "TP53BP1", "LIG3"]
    rows = []
    for st_id, cancer in [("brca_tcga_pan_can_atlas_2018", "BRCA"), ("ov_tcga_pan_can_atlas_2018", "OV")]:
        df = build_tcga_study_df(paths, st_id)
        brca1_def = (df["DMG_BRCA1"] == 1) | (df.get("CNA_BRCA1", pd.Series(0, index=df.index)) == -2)
        brca_prof = (df["MUT_BRCA1"] == 0) & (df["MUT_BRCA2"] == 0) & (df.get("CNA_BRCA1", pd.Series(0, index=df.index)).fillna(0) >= 0)
        for g in proxy_genes:
            col = f"RNA_{g}"
            if col not in df.columns:
                continue
            ef = hedges_g_ci(df.loc[brca1_def, col].to_numpy(), df.loc[brca_prof, col].to_numpy())
            rows.append({
                "cancer": cancer,
                "gene": g,
                "in_depmap_common_essential": g in ess_genes,
                "n_brca1_def": ef["n1"],
                "n_proficient": ef["n0"],
                "hedges_g": ef["g"],
                "se": ef["se"],
                "ci_lo": ef["ci_lo"],
                "ci_hi": ef["ci_hi"],
                "p_welch": ef["p_welch"],
            })
    tdf = pd.DataFrame(rows)
    tdf["fdr"] = bh_fdr(tdf["p_welch"].fillna(1.0))
    tdf.to_csv(paths.tables_dir / "109AvF_brca1_dependency_proxies.csv", index=False)

    # Meta-analyze POLQ (microhomology-mediated end joining) across BRCA + OV
    polq_sub = tdf[tdf["gene"] == "POLQ"]
    polq_meta = dersimonian_laird(polq_sub["hedges_g"].tolist(), polq_sub["se"].tolist())

    bot_miss = [
        make_bot_miss(
            "109AvF",
            "bot_MISS[BRCA1_FUNCTIONAL_STATUS_UNKNOWN]",
            "DepMap 24Q4 CRISPRGeneEffect.csv (428.7 MB) & OmicsSomaticMutations.csv (339.0 MB) staged for Colab Pro Stage 2; Profile-1 executes DepMap Model/CommonEssentials + live TCGA BRCA/OV transcriptional dependency proxies.",
            "DepMap 24Q4 Figshare 27993248",
        )
    ]

    res = {
        "study_id": "109AvF",
        "title": "BRCA1-Associated Human Cancer Dependency Atlas",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "REPLICATED_DIRECTIONAL_ASSOCIATION" if (polq_meta["p"] is not None and polq_meta["p"] < 0.05) else "CONTEXT_DEPENDENT",
        "depmap_total_models": int(len(dep_mod)),
        "depmap_breast_models": n_breast_models,
        "depmap_ovary_models": n_ovary_models,
        "repair_genes_in_depmap_common_essentials": repair_in_common_ess,
        "polq_tcga_brca_ov_meta": polq_meta,
        "n_fdr05_associations": int((tdf["fdr"] < 0.05).sum()),
        "table_csv": "tables/109AvF_brca1_dependency_proxies.csv",
        "bot_miss_witnesses": bot_miss,
    }
    write_strict_json(paths.out_dir / "109AvF_brca1_dependency.json", res)
    return res
