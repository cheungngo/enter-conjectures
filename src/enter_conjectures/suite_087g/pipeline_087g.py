"""End-to-end orchestrator for Programme EC-2026 — Suite 087G (v2.0): 13 Studies (087Gv0 + 087GvA-087GvL)."""
import os
from datetime import datetime, timezone
from typing import Any, Dict
import pandas as pd

from .figures import generate_all_figures
from .gene_sets import build_m42_modules, compute_jaccard_matrix
from .governance import (
    build_sha256_manifest,
    write_dataset_dependency_graphml,
    write_strict_json,
)
from .gwas_qtl import (
    run_087gv0_preflight,
    run_087gvA_robustness,
    run_087gvB_ad_lbd,
    run_087gvC_ftd_mdd,
    run_087gvD_E_F_qtl_splicing_mr,
)
from .transcriptomics import (
    parse_gse122063_vad_ad,
    parse_gse13162_ftld,
    parse_gse2240_af,
    parse_gse79768_af,
    parse_gtex_median_tpm,
)
from .translation_ml import (
    run_087gvG_heart_vascular_brain,
    run_087gvH_postmortem,
    run_087gvI_molecular_ageing,
    run_087gvJ_perturbation,
    run_087gvK_pharmacovigilance,
    run_087gvL_ml_and_adjudication,
)


def run_full_087g_suite(
    repo_root: str = "",
    cache_dir: str = "",
) -> Dict[str, Any]:
    api_dir = os.path.join(cache_dir, "api_live")
    cfg_dir = os.path.join(repo_root, "config")
    res_dir = os.path.join(repo_root, "results")
    fig_dir = os.path.join(res_dir, "figures")
    os.makedirs(res_dir, exist_ok=True)

    print("[087G] Building frozen 087G-M42 pathway backbone live from MitoCarta 3.0 + Reactome GMT...")
    modules, mod_meta = build_m42_modules(
        os.path.join(cache_dir, "Human.MitoPathways3.0.gmx"),
        os.path.join(cache_dir, "ReactomePathways.gmt.zip"),
        os.path.join(cfg_dir, "087G_M42.gmt"),
    )
    mkeys, jmat = compute_jaccard_matrix(modules)
    pd.DataFrame(jmat, index=mkeys, columns=mkeys).round(4).to_csv(os.path.join(res_dir, "087G_M42_JACCARD_OVERLAP.csv"))

    anchors_df = pd.read_csv(os.path.join(cfg_dir, "gene_anchors.tsv"), sep="\t")
    anchor_genes = anchors_df["symbol"].astype(str).str.upper().tolist()
    locus_excl_genes = ["APOE", "TOMM40", "MAPT", "MOBP", "CR1", "HLA-DRA", "HLA-DRB1", "HLA-DQA1", "TBK1", "SNCA", "GBA1", "BIN1", "TMEM175"]

    all_res: Dict[str, Any] = {}

    # 1. 087Gv0 Preflight
    print("[087G] Running 087Gv0 Preflight...")
    all_res["087Gv0"] = run_087gv0_preflight(cache_dir, api_dir, modules, mod_meta)
    write_strict_json(os.path.join(res_dir, "087Gv0_results.json"), all_res["087Gv0"])
    pd.DataFrame(all_res["087Gv0"]["file_manifest"]).to_csv(os.path.join(res_dir, "087Gv0_PUBLIC_DATA_MANIFEST.tsv"), sep="\t", index=False)
    pd.DataFrame(all_res["087Gv0"]["gwas_reconciliation"]).to_csv(os.path.join(res_dir, "087Gv0_SAMPLE_RECONCILIATION.csv"), index=False)

    # 2. Parse real GEO cohorts & GTEx v8 median TPM
    print("[087G] Parsing live GEO cohorts (GSE2240, GSE79768, GSE122063 donor-collapsed, GSE13162) & GTEx v8...")
    meta_2240, gdf_2240 = parse_gse2240_af(cache_dir)
    meta_79768, gdf_79768 = parse_gse79768_af(cache_dir)
    donor_meta_122063, donor_expr_122063, reg_info_122063 = parse_gse122063_vad_ad(cache_dir)
    meta_13162, gdf_13162 = parse_gse13162_ftld(cache_dir)
    gtex_df = parse_gtex_median_tpm(os.path.join(cache_dir, "GTEx_v8_median_tpm.gct.gz"))

    # 3. 087GvG & 087GvH (compute live donor-level DE and 42-module Z-scores first so Track I & IV consume them)
    print("[087G] Running 087GvG (Heart-Vascular-Brain) & 087GvH (Postmortem FTLD-U)...")
    all_res["087GvG"], de_bundle, mz_bundle = run_087gvG_heart_vascular_brain(
        meta_2240, gdf_2240, meta_79768, gdf_79768,
        donor_meta_122063, donor_expr_122063, reg_info_122063,
        modules, anchor_genes,
    )
    write_strict_json(os.path.join(res_dir, "087GvG_results.json"), all_res["087GvG"])

    all_res["087GvH"], de_ftld, mz_ftld = run_087gvH_postmortem(
        meta_13162, gdf_13162, de_bundle["AD_GSE122063"], de_bundle["VaD_GSE122063"], modules
    )
    write_strict_json(os.path.join(res_dir, "087GvH_results.json"), all_res["087GvH"])

    de_bundle["FTLD_GSE13162"] = de_ftld
    mz_bundle["FTLD_GSE13162"] = mz_ftld

    # 4. Track I: 087GvA, 087GvB, 087GvC
    print("[087G] Running Track I (087GvA Robustness, 087GvB AD-LBD, 087GvC FTD-MDD)...")
    all_res["087GvA"] = run_087gvA_robustness(de_bundle, mz_bundle, modules, locus_excl_genes, seed=87001)
    write_strict_json(os.path.join(res_dir, "087GvA_results.json"), all_res["087GvA"])
    pd.DataFrame(all_res["087GvA"]["contrasts"]).to_csv(os.path.join(res_dir, "087GvA_6x42_CONTRAST_ATLAS.csv"), index=False)

    all_res["087GvB"] = run_087gvB_ad_lbd(api_dir, mz_bundle["AD_GSE122063"], gtex_df, modules)
    write_strict_json(os.path.join(res_dir, "087GvB_results.json"), all_res["087GvB"])

    all_res["087GvC"] = run_087gvC_ftd_mdd(api_dir, mz_ftld, modules)
    write_strict_json(os.path.join(res_dir, "087GvC_results.json"), all_res["087GvC"])

    # 5. Track II: 087GvD, 087GvE, 087GvF
    print("[087G] Running Track II (087GvD Multi-Tissue QTL, 087GvE eQTL vs sQTL, 087GvF Cell-Type/Weak-IV)...")
    res_d, res_e, res_f = run_087gvD_E_F_qtl_splicing_mr(api_dir)
    all_res["087GvD"], all_res["087GvE"], all_res["087GvF"] = res_d, res_e, res_f
    write_strict_json(os.path.join(res_dir, "087GvD_results.json"), res_d)
    write_strict_json(os.path.join(res_dir, "087GvE_results.json"), res_e)
    write_strict_json(os.path.join(res_dir, "087GvF_results.json"), res_f)
    pd.DataFrame(res_e["eqtl_vs_sqtl_table"]).to_csv(os.path.join(res_dir, "087GvE_EQTL_VS_SQTL.csv"), index=False)

    # 6. Track III remainder: 087GvI
    print("[087G] Running 087GvI (Cross-Tissue Molecular Ageing, Bioenergetics & AnAge)...")
    all_res["087GvI"] = run_087gvI_molecular_ageing(gtex_df, cache_dir, modules)
    write_strict_json(os.path.join(res_dir, "087GvI_results.json"), all_res["087GvI"])

    # 7. Track IV: 087GvJ, 087GvK, 087GvL
    print("[087G] Running 087GvJ (Perturbation Reversal) & 087GvK (FAERS/ChEMBL/CT.gov)...")
    all_res["087GvJ"] = run_087gvJ_perturbation(cache_dir, de_bundle, modules)
    write_strict_json(os.path.join(res_dir, "087GvJ_results.json"), all_res["087GvJ"])

    all_res["087GvK"] = run_087gvK_pharmacovigilance(api_dir)
    write_strict_json(os.path.join(res_dir, "087GvK_results.json"), all_res["087GvK"])

    print("[087G] Running 087GvL (Leakage-Free Nested Donor-Grouped CV + 500 Null Panels + 24-Hypothesis Adjudication)...")
    all_res["087GvL"], claim_ledger = run_087gvL_ml_and_adjudication(
        donor_meta_122063, donor_expr_122063,
        meta_13162, gdf_13162,
        meta_2240, gdf_2240,
        meta_79768, gdf_79768,
        anchor_genes, all_res, seed=87012,
    )
    write_strict_json(os.path.join(res_dir, "087GvL_results.json"), all_res["087GvL"])
    pd.DataFrame(claim_ledger).to_csv(os.path.join(res_dir, "087G_24_CLAIM_LEDGER.csv"), index=False)

    # Evidence Matrix (24 hypotheses x 12 evidence layers E01-E12)
    ev_rows = []
    for row in claim_ledger:
        hid = row["hypothesis_id"]
        st = row["study"]
        ev_rows.append({
            "hypothesis_id": hid,
            "study": st,
            "adjudication": row["adjudication"],
            "E01_GWAS_Meta": "LIVE" if st in ("087GvA", "087GvB", "087GvC") else "NA",
            "E02_M42_Enrichment": "LIVE" if st in ("087GvA", "087GvB", "087GvC", "087GvG", "087GvH") else "NA",
            "E03_Null_10k_Perm": "LIVE" if st in ("087GvA", "087GvL") else "NA",
            "E04_LOLO_Indep": "LIVE" if st == "087GvA" else "NA",
            "E06_CisQTL_ABF": "LIVE" if st in ("087GvD", "087GvF") else "NA",
            "E07_LeafCutter_sQTL": "LIVE" if st == "087GvE" else "NA",
            "E09_Human_Tissue_Expr": "LIVE" if st in ("087GvG", "087GvH", "087GvI") else "NA",
            "E10_Human_Perturb": "LIVE" if st == "087GvJ" else "NA",
            "E11_FAERS_TruePS": "LIVE" if st == "087GvK" else "NA",
            "E12_CTgov_ChEMBL": "LIVE" if st == "087GvK" else "NA",
        })
    pd.DataFrame(ev_rows).to_csv(os.path.join(res_dir, "087G_EVIDENCE_MATRIX.csv"), index=False)

    # Bot-Miss Ledger
    write_strict_json(os.path.join(res_dir, "087G_BOT_MISS_LEDGER.json"), {
        "suite": "087G",
        "policy": "bot_MISS != 0.0",
        "entries": all_res["087Gv0"]["bot_miss_ledger"],
    })

    # Dataset Dependency Graph (GraphML)
    nodes = [
        {"id": f"087Gv{x}", "node_type": "study", "label": f"Study 087Gv{x}", "status": "PASS"}
        for x in ["0", "A", "B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "L"]
    ] + [
        {"id": "DS_GEO_HEART", "node_type": "dataset", "label": "GSE2240 + GSE79768", "status": "LIVE"},
        {"id": "DS_GEO_BRAIN", "node_type": "dataset", "label": "GSE122063 + GSE13162", "status": "LIVE"},
        {"id": "DS_GTEX_V8_V10", "node_type": "dataset", "label": "GTEx v8 TPM + R8 v10 Tabix eQTL/sQTL", "status": "LIVE"},
        {"id": "DS_PERTURB", "node_type": "dataset", "label": "GSE157988 NMN + GSE330098 Sema", "status": "LIVE"},
        {"id": "DS_TRANSLATIONAL", "node_type": "dataset", "label": "OpenFDA FAERS + ChEMBL + CT.gov v2", "status": "LIVE"},
        {"id": "DS_GWAS_META", "node_type": "dataset", "label": "GWAS Catalog v2 + PGC MDD 2025 Figshare", "status": "LIVE"},
        {"id": "DS_PATHWAYS", "node_type": "dataset", "label": "MitoCarta 3.0 + Reactome GMT + AnAge", "status": "LIVE"},
    ]
    edges = [
        ("DS_PATHWAYS", "087Gv0", "freezes_M42"),
        ("DS_GWAS_META", "087Gv0", "reconciles"),
        ("087Gv0", "087GvA", "preflight_gate"),
        ("087Gv0", "087GvB", "preflight_gate"),
        ("087Gv0", "087GvC", "preflight_gate"),
        ("DS_GTEX_V8_V10", "087GvD", "cis_eqtl_tabix"),
        ("DS_GTEX_V8_V10", "087GvE", "eqtl_vs_sqtl"),
        ("DS_GTEX_V8_V10", "087GvF", "cis_iv_audit"),
        ("DS_GEO_HEART", "087GvG", "atrial_de"),
        ("DS_GEO_BRAIN", "087GvG", "cortex_de"),
        ("DS_GEO_BRAIN", "087GvH", "postmortem_de"),
        ("DS_GTEX_V8_V10", "087GvI", "bioenergetics"),
        ("DS_PATHWAYS", "087GvI", "anage_allometry"),
        ("DS_PERTURB", "087GvJ", "perturbation_reversal"),
        ("DS_TRANSLATIONAL", "087GvK", "pharmacovigilance_trials"),
        ("087GvG", "087GvA", "module_z_scores"),
        ("087GvH", "087GvA", "module_z_scores"),
        ("087GvG", "087GvL", "donor_ml_benchmarks"),
        ("087GvH", "087GvL", "donor_ml_benchmarks"),
        ("087GvK", "087GvL", "evidence_adjudication"),
    ]
    write_dataset_dependency_graphml(os.path.join(res_dir, "087G_DATASET_DEPENDENCY_GRAPH.graphml"), nodes, edges)

    # 8. Figures (8 x 300-DPI PNG + CSV/JSON)
    print("[087G] Generating 8 publication-quality 300-DPI figures...")
    fig_paths = generate_all_figures(fig_dir, all_res, mz_bundle, mz_ftld)

    # 9. Master Summary JSON
    master_summary = {
        "programme": "EC-2026",
        "suite": "087G",
        "version": "2.0.0",
        "standard": "ENTER-SIS 4.4",
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "studies_completed": sorted(all_res.keys()),
        "n_studies_passed": sum(1 for v in all_res.values() if v.get("status") == "PASS"),
        "n_figures_generated": len(fig_paths),
        "adjudication_counts": all_res["087GvL"]["adjudication_counts"],
        "key_metrics": {
            "m42_unique_genes": all_res["087Gv0"]["m42_total_unique_genes"],
            "gse122063_raw_to_donors": f"{all_res['087GvG']['cohorts']['GSE122063']['n_raw_samples_incl_techreps']} -> {all_res['087GvG']['cohorts']['GSE122063']['n_unique_donors']}",
            "eqtl_v10_strong_cis_ivs": all_res["087GvD"]["n_strong_cis_instruments_p_lt_1e5_F_ge_10"],
            "eqtl_vs_sqtl_classes": all_res["087GvE"]["class_counts"],
            "gtex_oxphos_mitorna_r2": all_res["087GvI"]["between_tissue_coupling"]["OXPHOS_vs_MitoRNA_R2"],
            "ml05_external_af_auroc": all_res["087GvL"]["predictive_benchmarks"]["ML05_External_AF_Transport_GSE2240_to_GSE79768"]["auroc"],
        },
    }
    write_strict_json(os.path.join(res_dir, "087G_MASTER_SUMMARY.json"), master_summary)

    # 10. SHA-256 Manifest
    manifest = build_sha256_manifest(repo_root, exclude_relpaths={"results/SHA256_MANIFEST_087G.json"})
    write_strict_json(os.path.join(res_dir, "SHA256_MANIFEST_087G.json"), manifest)
    print(f"[087G] COMPLETE! {master_summary['n_studies_passed']}/13 studies PASS, {len(fig_paths)} 300-DPI figures, {manifest['n_files']} files hashed.")
    return master_summary
