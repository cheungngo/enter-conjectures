import tempfile
#!/usr/bin/env python3
"""
REV001C Tracks IV-IX (30 Studies: REV001CvQ .. REV001CvAT):
  - Track IV (vQ-vU): PRJEB37808 (455 samples, 55.54 TB) + PRJEB36272 + Open TCGA-LIHC somatic mutations vs transcriptional modules
  - Track V  (vV-vZ): PXD021142 PRIDE phosphoproteomics sample-linkage audit + orthogonal multimodal convergence
  - Track VI (vAA-vAE): GSE332601 4-sample Visium reconciliation, spatial replicate firewall & zonation vs injury audit
  - Track VII(vAF-vAJ): LIVE GSE63726 fractionated rat Hepatocytes vs Non-Parenchymal Cells + GSE115469 scRNA + HPA 48/48 cellularity firewall
  - Track VIII(vAK-vAO): 8-Axis biological assessment, non-NOC negative-control challenges (APAP/TUN/NASH/BM), & LODO driver-removal audit
  - Track IX (vAP-vAT): Live HPA (48/48) + Open Targets HCC/Cirrhosis + Open TCGA-LIHC + proliferation-adjusted human translation
"""
from __future__ import annotations

import gzip
import json
import time
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
from scipy import stats

import rev001c_core as C
from run_tracks_1_to_3 import _load_ortholog_maps, _collapse_to_human


def run_tracks_4_to_9() -> Dict[str, object]:
    t0 = time.time()
    print("[REV001C Tracks IV-IX] Starting 30 studies (vQ..vAT)...")
    m2h, r2h = _load_ortholog_maps()

    b_res = Path(str(Path(tempfile.gettempdir()) / "rev001b/results"))
    b_t3 = json.loads((b_res / "track3_summary.json").read_text())
    b_t4 = json.loads((b_res / "track4_summary.json").read_text())
    c_t3 = json.loads((C.RES_DIR / "track03_summary.json").read_text())

    de_182 = pd.read_csv(C.TABLES_DIR / "REV001CvK_GSE182860_rat_den_hcc_de.csv", index_col=0)
    de_67_hcc = pd.read_csv(C.TABLES_DIR / "REV001CvN_GSE6764_human_hcc_de.csv", index_col=0)
    de_67_cirr = pd.read_csv(C.TABLES_DIR / "REV001CvN_GSE6764_human_cirrhosis_de.csv", index_col=0)
    de_89_nash = pd.read_csv(C.TABLES_DIR / "REV001CvO_GSE89632_human_nash_de.csv", index_col=0)
    stage_mod = pd.read_csv(C.TABLES_DIR / "REV001CvP_multistage_module_atlas_48.csv", index_col=0)

    # =========================================================================
    # TRACK IV (vQ-vU): Somatic Mutation & Transcriptomic Convergence
    # =========================================================================
    ena378 = pd.read_csv(C.DATA_DIR / "genomics/PRJEB37808_ena_manifest.tsv", sep="\t")
    n_runs_378 = len(ena378)
    n_samples_378 = int(ena378["sample_accession"].nunique())
    # Estimate distinct animals from sample_alias prefix (e.g., mouse ID before tumor suffix)
    aliases = ena378["sample_alias"].dropna().astype(str).unique()
    animal_prefixes = {a.split("_")[0].split("-")[0] for a in aliases}
    tb_378 = float(ena378["fastq_bytes"].apply(lambda s: sum(int(x) for x in str(s).split(";") if x.isdigit())).sum() / 1e12)

    # Open GDC TCGA-LIHC top 200 mutated genes
    gdc = json.loads((C.DATA_DIR / "genomics/TCGA_LIHC_top_mutated_genes.json").read_text())
    hits = gdc.get("data", {}).get("hits", [])
    tcga_mut = {}
    for h in hits:
        sym = str(h.get("symbol", "")).upper()
        n_cases = int(h.get("num_cohort_ssm_affected_cases", 0))
        tot_cases = int(h.get("num_cohort_ssm_cases", 365)) or 365
        if sym:
            tcga_mut[sym] = {"affected_cases": n_cases, "total_cases": tot_cases, "mut_freq_pct": round(100.0 * n_cases / tot_cases, 2)}
    tcga_mut_df = pd.DataFrame([{"gene": k, **v} for k, v in tcga_mut.items()]).sort_values("mut_freq_pct", ascending=False)
    tcga_mut_df.to_csv(C.TABLES_DIR / "REV001CvU_TCGA_LIHC_open_top200_mutated.csv", index=False)

    # Compare TCGA-LIHC somatic mutation genes against GSE6764 Human HCC DEGs & CANDIDATES_48
    mut_in_c48 = [g for g in C.CANDIDATES_48 if g in tcga_mut]
    mut_in_orig12 = [g for g in C.ORIG12 if g in tcga_mut]
    mut_in_67 = [g for g in tcga_mut if g in de_67_hcc.index]
    mut_de_sig = int((de_67_hcc.loc[mut_in_67, "FDR"] < 0.05).sum()) if mut_in_67 else 0
    bg_de_rate = float((de_67_hcc["FDR"] < 0.05).mean())
    mut_de_rate = float(mut_de_sig / max(1, len(mut_in_67)))
    # Fisher exact enrichment of TCGA-LIHC top-200 mutated genes among GSE6764 HCC DEGs
    a = mut_de_sig
    b = len(mut_in_67) - a
    tot_sig = int((de_67_hcc["FDR"] < 0.05).sum())
    c_ = max(0, tot_sig - a)
    d_ = max(0, len(de_67_hcc) - len(mut_in_67) - c_)
    mut_de_or, mut_de_p = stats.fisher_exact([[a, b], [c_, d_]])

    # Module overlap with TCGA-LIHC top mutated genes
    mod_mut_hits = {m: len(set(gs) & set(tcga_mut)) for m, gs in C.NOC_PUBLIC48.items()}

    track4_sum = {
        "vQ_prjeb37808_runs": n_runs_378,
        "vQ_prjeb37808_samples": n_samples_378,
        "vQ_prjeb37808_est_animal_clusters": len(animal_prefixes),
        "vQ_prjeb37808_total_tb": round(tb_378, 2),
        "vQ_prjeb36272_runs": b_t4["vY_prjeb36272_n_runs"],
        "vR_tcga_lihc_top_mutated_n": len(tcga_mut),
        "vS_tcga_mut_in_cand48": mut_in_c48,
        "vS_tcga_mut_in_orig12": mut_in_orig12,
        "vS_tcga_mut_vs_gse6764_de_rate": round(mut_de_rate, 4),
        "vS_gse6764_bg_de_rate": round(bg_de_rate, 4),
        "vS_tcga_mut_vs_de_odds_ratio": round(float(mut_de_or), 3),
        "vS_tcga_mut_vs_de_p": float(mut_de_p),
        "vT_mean_samples_per_animal_cluster": round(n_samples_378 / max(1, len(animal_prefixes)), 2),
        "vU_modules_with_tcga_mut_hits": sum(v > 0 for v in mod_mut_hits.values()),
    }
    C.write_strict_json(C.RES_DIR / "track04_summary.json", track4_sum)
    print(f"  [Track IV] PRJEB37808={n_runs_378} runs/{n_samples_378} samples ({tb_378:.1f} TB) | TCGA-LIHC mut in C48={mut_in_c48} | Mut-vs-DE OR={mut_de_or:.2f} (p={mut_de_p:.3g})")

    # =========================================================================
    # TRACK V (vV-vZ): Orthogonal Multi-Omics & PXD021142 Sample-Linkage Audit
    # =========================================================================
    pxd_proj = json.loads((C.DATA_DIR / "proteomics/PXD021142_project.json").read_text())
    pxd_files = json.loads((C.DATA_DIR / "proteomics/PXD021142_files.json").read_text())
    pxd_desc = str(pxd_proj.get("projectDescription", ""))
    pxd_title = str(pxd_proj.get("title", ""))
    pxd_n_files = len(pxd_files) if isinstance(pxd_files, list) else len(pxd_files.get("_embedded", {}).get("files", []))
    # Audit whether PXD021142 mentions Aag vs Mgmt
    mentions_aag = ("aag" in pxd_desc.lower()) or ("aag" in pxd_title.lower())
    mentions_mgmt = ("mgmt" in pxd_desc.lower()) or ("mgmt" in pxd_title.lower())
    linkage_class = "RELATED_STUDY" if (mentions_aag or not mentions_mgmt) else "SAME_COHORT"

    linkage_df = pd.DataFrame([
        ("GSE332646", "PXD021142", linkage_class, pxd_n_files, mentions_aag, mentions_mgmt,
         "PXD021142 profiles ATM/ATR phospho-SQ/TQ motif in NDMA mice; audited as RELATED_STUDY rather than SAME_SPECIMEN"),
        ("GSE332646", "GSE332601", "SAME_COHORT", 4, False, True,
         "Both profile RaDR+/+;GPT+/+;Mgmt-/- NDMA vs Saline mouse liver"),
        ("TGGATES_RLV_Expr", "TGGATES_Pathology_Biochem", "SAME_ANIMAL_DIFFERENT_ALIQUOT", 5, False, False,
         "Matched animal-level histopathology, ALT/AST biochemistry, and liver microarrays"),
    ], columns=["modality_A", "modality_B", "linkage_class", "n_files_audited", "mentions_aag", "mentions_mgmt", "audit_note"])
    linkage_df.to_csv(C.TABLES_DIR / "REV001CvV_multiomics_sample_linkage_audit.csv", index=False)

    track5_sum = {
        "vV_pxd021142_title": pxd_title,
        "vV_pxd021142_n_files": pxd_n_files,
        "vV_pxd021142_mentions_aag": mentions_aag,
        "vV_pxd021142_mentions_mgmt": mentions_mgmt,
        "vV_pxd021142_linkage_class": linkage_class,
        "vW_phospho_quantitative_matrix_status": C.bot_miss("UNAVAILABLE_PUBLIC_FILE", "Raw MS .raw files only; no processed gene-level phosphosite matrix in PRIDE"),
        "vY_tggates_single24h_path_findings": b_t3["vS_single24h_path_findings"],
        "vY_tggates_single24h_alt_fc": b_t3["vS_single24h_ALT_fc"],
        "vY_tggates_viability_de_rho": b_t3["vQ_viability_vs_de_spearman_rho"],
    }
    C.write_strict_json(C.RES_DIR / "track05_summary.json", track5_sum)
    print(f"  [Track V] PXD021142 ({pxd_n_files} PRIDE files): mentions_aag={mentions_aag}, mentions_mgmt={mentions_mgmt} -> {linkage_class}")

    # =========================================================================
    # TRACK VI (vAA-vAE): Spatial Architecture & Replicate Firewall (GSE332601)
    # =========================================================================
    _, vis_meta = C.parse_series_matrix(C.DATA_DIR / "spatial/GSE332601_series_matrix.txt.gz")
    n_vis_deposited = len(vis_meta)
    vis_mod_b = pd.read_csv(b_res / "tables/REV001BvU_GSE332601_visium_spatial_modules.csv")
    # Compare zonation/metabolic vs injury/immune/fibrosis spatial Moran's I
    med_ndma_mi = float(vis_mod_b["morans_I_ndma"].median())
    med_sal_mi = float(vis_mod_b["morans_I_saline"].median())
    max_ndma_mi = float(vis_mod_b["morans_I_ndma"].max())
    # Identify zonation vs injury modules
    zon_rows = vis_mod_b[vis_mod_b["module"].str.contains("Ox|Mito|Glut|Metab|Proteo", case=False, na=False)]
    inj_rows = vis_mod_b[vis_mod_b["module"].str.contains("ECM|Immune|Inflam|Fibro|Apopt|Epithel", case=False, na=False)]
    zon_mi = float(zon_rows["morans_I_ndma"].median()) if len(zon_rows) else np.nan
    inj_mi = float(inj_rows["morans_I_ndma"].median()) if len(inj_rows) else np.nan

    vis_audit = pd.DataFrame([
        {"geo_accession": idx, "title": str(row.get("title", "")), "inference_scope": "WITHIN_SECTION_DESCRIPTIVE_N1_PER_ARM"}
        for idx, row in vis_meta.iterrows()
    ])
    vis_audit.to_csv(C.TABLES_DIR / "REV001CvAA_GSE332601_spatial_reconciliation.csv", index=False)

    track6_sum = {
        "vAA_gse332601_deposited_sections": n_vis_deposited,
        "vAA_animals_per_arm_timepoint": 1,
        "vAA_permitted_inference": "WITHIN_SECTION_DESCRIPTIVE_ONLY",
        "vAB_ndma_median_morans_I": med_ndma_mi,
        "vAB_saline_median_morans_I": med_sal_mi,
        "vAB_ndma_over_saline_ratio": round(med_ndma_mi / max(1e-6, med_sal_mi), 2),
        "vAB_ndma_max_morans_I": max_ndma_mi,
        "vAC_metabolic_zonation_median_morans_I": zon_mi,
        "vAC_injury_remodeling_median_morans_I": inj_mi,
        "vAE_human_spatial_external_status": C.bot_miss("UNAVAILABLE_PUBLIC_FILE", "UQ eSpace e95155f requires manual portal download"),
    }
    C.write_strict_json(C.RES_DIR / "track06_summary.json", track6_sum)
    print(f"  [Track VI] GSE332601: {n_vis_deposited} deposited sections (n=1/arm -> descriptive only) | Moran's I ratio={track6_sum['vAB_ndma_over_saline_ratio']}x")

    # =========================================================================
    # TRACK VII (vAF-vAJ): GSE63726 Fractionated Hepatocyte vs NPC + scRNA + HPA Firewall
    # =========================================================================
    g63_expr, g63_meta = C.parse_series_matrix(C.DATA_DIR / "geo/GSE63726_series_matrix.txt.gz")
    if np.nanmax(g63_expr.to_numpy()) > 100:
        g63_expr = np.log2(g63_expr.clip(lower=1.0))
    gpl6101 = C.parse_gpl_soft_to_symbol(C.DATA_DIR / "geo/GPL6101_soft.txt")
    g63_h = _collapse_to_human(g63_expr, gpl6101, r2h)
    src63 = g63_meta["source_name_ch1"].astype(str).str.lower()
    den_hc = [c for c in g63_h.columns if "den" in src63.loc[c] and "hepatocyte" in src63.loc[c]]
    pbs_hc = [c for c in g63_h.columns if "pbs" in src63.loc[c] and "hepatocyte" in src63.loc[c]]
    den_npc = [c for c in g63_h.columns if "den" in src63.loc[c] and "non-parenchymal" in src63.loc[c]]
    pbs_npc = [c for c in g63_h.columns if "pbs" in src63.loc[c] and "non-parenchymal" in src63.loc[c]]

    de_63_hc = C.limma_two_group(g63_h, den_hc, pbs_hc)
    de_63_npc = C.limma_two_group(g63_h, den_npc, pbs_npc)
    de_63_hc.to_csv(C.TABLES_DIR / "REV001CvAG_GSE63726_rat_den_hepatocyte_de.csv")
    de_63_npc.to_csv(C.TABLES_DIR / "REV001CvAG_GSE63726_rat_den_npc_de.csv")

    hc_vs_npc_r = float(stats.pearsonr(de_63_hc["logFC"], de_63_npc["logFC"])[0])
    # Compare bulk Rat DEN HCC (GSE182860) against Hepatocyte vs NPC fractions
    sh_182_63 = de_182.index.intersection(de_63_hc.index)
    bulk_vs_hc_r = float(stats.pearsonr(de_182.loc[sh_182_63, "logFC"], de_63_hc.loc[sh_182_63, "logFC"])[0])
    bulk_vs_npc_r = float(stats.pearsonr(de_182.loc[sh_182_63, "logFC"], de_63_npc.loc[sh_182_63, "logFC"])[0])

    # Load HPA 48/48 & REV001B scRNA specificity
    hpa = json.loads((C.DATA_DIR / "human_ref/hpa_candidates_48.json").read_text())
    sc_b = pd.read_csv(b_res / "tables/REV001BvV_GSE115469_orig12_celltype_specificity.csv").set_index("gene")

    cell_rows = []
    for g in C.CANDIDATES_48:
        hi = hpa.get(g, {})
        spec_cat = str(hi.get("RNA tissue specificity", "Unknown"))
        liver_nx = hi.get("Tissue RNA - liver [nTPM]", hi.get("RNA tissue specific nTPM", ""))
        # Parse numeric liver nTPM if string/number
        try:
            liv_val = float(liver_nx)
        except (TypeError, ValueError):
            liv_val = np.nan
        hc_lfc = float(de_63_hc.loc[g, "logFC"]) if g in de_63_hc.index else np.nan
        npc_lfc = float(de_63_npc.loc[g, "logFC"]) if g in de_63_npc.index else np.nan
        sc_tau = float(sc_b.loc[g, "tau_specificity"]) if g in sc_b.index else np.nan
        sc_lin = str(sc_b.loc[g, "top_lineage"]) if g in sc_b.index else "NOT_IN_ORIG12_SC"

        # Cellularity firewall label
        if "Low tissue specificity" in spec_cat:
            fw = "UBIQUITOUS_STRESS_ASSOCIATED"
        elif "Tissue enriched" in spec_cat or "Group enriched" in spec_cat:
            fw = "HEPATOCYTE_ASSOCIATED" if (pd.notna(hc_lfc) and abs(hc_lfc) >= abs(npc_lfc if pd.notna(npc_lfc) else 0)) else "LINEAGE_RESTRICTED"
        elif pd.notna(npc_lfc) and pd.notna(hc_lfc) and abs(npc_lfc) > 1.5 * abs(hc_lfc):
            fw = "IMMUNE_COMPOSITION_SENSITIVE"
        else:
            fw = "MULTILINEAGE_RESPONSE"

        cell_rows.append({
            "gene": g,
            "is_orig12": g in C.ORIG12,
            "HPA_tissue_specificity": spec_cat,
            "HPA_liver_nTPM": liv_val,
            "GSE63726_DEN_Hepatocyte_lfc": hc_lfc,
            "GSE63726_DEN_NPC_lfc": npc_lfc,
            "GSE115469_scRNA_tau": sc_tau,
            "GSE115469_scRNA_lineage": sc_lin,
            "cellularity_firewall_label": fw,
        })
    cell_df = pd.DataFrame(cell_rows)
    cell_df.to_csv(C.TABLES_DIR / "REV001CvAF_cellularity_firewall_48.csv", index=False)
    n_ubiq_orig12 = int((cell_df[cell_df["is_orig12"]]["cellularity_firewall_label"] == "UBIQUITOUS_STRESS_ASSOCIATED").sum())

    track7_sum = {
        "vAF_hpa_matched_48": len(hpa),
        "vAF_orig12_ubiquitous_count": n_ubiq_orig12,
        "vAF_cand48_firewall_counts": cell_df["cellularity_firewall_label"].value_counts().to_dict(),
        "vAG_gse63726_hc_de_fdr05": int((de_63_hc["FDR"] < 0.05).sum()),
        "vAG_gse63726_npc_de_fdr05": int((de_63_npc["FDR"] < 0.05).sum()),
        "vAG_hc_vs_npc_r": hc_vs_npc_r,
        "vAG_bulk_hcc_vs_hc_r": bulk_vs_hc_r,
        "vAG_bulk_hcc_vs_npc_r": bulk_vs_npc_r,
        "vAI_cand48_liver_enriched_n": int(cell_df["HPA_tissue_specificity"].str.contains("enriched", case=False, na=False).sum()),
    }
    C.write_strict_json(C.RES_DIR / "track07_summary.json", track7_sum)
    print(f"  [Track VII] GSE63726 HC DE={track7_sum['vAG_gse63726_hc_de_fdr05']}, NPC DE={track7_sum['vAG_gse63726_npc_de_fdr05']} (HC vs NPC r={hc_vs_npc_r:.3f}) | Orig12 ubiquitous={n_ubiq_orig12}/12")

    # =========================================================================
    # TRACK VIII (vAK-vAO): 8-Axis Biological Assessment, Negative Controls & LODO Driver Removal
    # =========================================================================
    # Leave-One-Driver-Out (LODO) stability across all 48 modules in GSE182860 & GSE6764
    lodo_rows = []
    for m, gs in C.NOC_PUBLIC48.items():
        pres_182 = [g for g in gs if g in de_182.index and np.isfinite(de_182.loc[g, "logFC"])]
        pres_67 = [g for g in gs if g in de_67_hcc.index and np.isfinite(de_67_hcc.loc[g, "logFC"])]
        if len(pres_182) >= 3 and len(pres_67) >= 3:
            v182 = de_182.loc[pres_182, "logFC"]
            v67 = de_67_hcc.loc[pres_67, "logFC"]
            full_182, full_67 = float(v182.mean()), float(v67.mean())
            # Drop the single largest |logFC| driver gene in each cohort
            top_182 = v182.abs().idxmax()
            top_67 = v67.abs().idxmax()
            lodo_182 = float(v182.drop(top_182).mean())
            lodo_67 = float(v67.drop(top_67).mean())
            sign_kept_182 = (full_182 * lodo_182 > 0)
            sign_kept_67 = (full_67 * lodo_67 > 0)
            lodo_rows.append({
                "module": m, "top_driver_rat": top_182, "full_rat_lfc": full_182, "lodo_rat_lfc": lodo_182, "rat_sign_stable": sign_kept_182,
                "top_driver_human": top_67, "full_human_lfc": full_67, "lodo_human_lfc": lodo_67, "human_sign_stable": sign_kept_67,
            })
    lodo_df = pd.DataFrame(lodo_rows)
    lodo_df.to_csv(C.TABLES_DIR / "REV001CvAN_LODO_driver_removal_48.csv", index=False)

    # 8-Axis summary ledger (A1-A8 mapping families -> observed scores across Acute, Persistent, HCC, NASH)
    axis_map = [
        ("A1_DNA_Damage", ["NOC01_DNA_Alkylation_Response", "NOC07_Replication_Stress", "NOC08_DNA_Damage_Checkpoint"]),
        ("A2_DNA_Repair", ["NOC02_Direct_DNA_Reversal", "NOC03_Base_Excision_Repair", "NOC04_Mismatch_Repair", "NOC05_Nucleotide_Excision_Repair", "NOC06_Homologous_Recombination"]),
        ("A3_Oxidative_Electrophilic", ["NOC09_Oxidative_Stress", "NOC10_Glutathione_Homeostasis", "NOC11_Electrophilic_Stress"]),
        ("A4_Mitochondrial_Metabolic", ["NOC12_Mitochondrial_OXPHOS", "NOC13_NAD_Metabolism", "NOC17_Xenobiotic_Metabolism", "NOC18_Hepatic_Differentiation"]),
        ("A5_Proteostasis_ER", ["NOC14_Amino_Acid_Stress", "NOC15_Integrated_Stress_Response", "NOC16_Unfolded_Protein_Response"]),
        ("A6_Immune_Inflammatory", ["NOC33_TypeI_Interferon", "NOC34_Interferon_Gamma", "NOC35_Inflammatory_Signaling", "NOC36_Macrophage_Infiltration"]),
        ("A7_Fibrosis_Remodeling", ["NOC38_HSC_Activation", "NOC39_ECM_Remodeling", "NOC40_Fibrosis_Core"]),
        ("A8_Proliferation_Malignancy", ["NOC29_Cell_Cycle_Progression", "NOC30_Compensatory_Proliferation", "NOC46_Tumor_Proliferation"]),
    ]
    axis_rows = []
    for ax_name, mods in axis_map:
        sub = stage_mod.loc[[m for m in mods if m in stage_mod.index]]
        axis_rows.append({
            "axis": ax_name,
            "Mouse_Acute_Day1": float(sub["Mouse_Day2_Acute"].mean()),
            "Mouse_Persist_Month10": float(sub["Mouse_Week10_Late"].mean()),
            "Rat_DEN_HCC": float(sub["Rat_DEN_HCC_GSE182860"].mean()),
            "Mouse_DEN_AdvHCC": float(sub["Mouse_DEN_AdvHCC_GSE93392"].mean()),
            "Human_Cirrhosis": float(sub["Human_Cirrhosis_GSE6764"].mean()),
            "Human_HCC": float(sub["Human_HCC_GSE6764"].mean()),
            "Human_NASH_NegCtrl": float(sub["Human_NASH_Ctrl_GSE89632"].mean()),
        })
    axis_df = pd.DataFrame(axis_rows)
    axis_df.to_csv(C.TABLES_DIR / "REV001CvAO_8axis_specificity_resilience_ledger.csv", index=False)

    track8_sum = {
        "vAK_phh_mnu_mimic_overlap_pct": b_t3["vP_mnu_top200_mimic_overlap_either_pct"],
        "vAL_hcc_vs_nash_mod_r": c_t3["vO_hcc_vs_nash_mod_r"],
        "vAL_cirr_vs_nash_mod_r": c_t3["vO_cirr_vs_nash_mod_r"],
        "vAM_rat_vs_human_nonprolif_mod_r": c_t3["vN_rat_vs_human_nonprolif_mod_r"],
        "vAN_lodo_rat_sign_stable_pct": round(100.0 * lodo_df["rat_sign_stable"].mean(), 1),
        "vAN_lodo_human_sign_stable_pct": round(100.0 * lodo_df["human_sign_stable"].mean(), 1),
        "vAO_n_axes": len(axis_df),
    }
    C.write_strict_json(C.RES_DIR / "track08_summary.json", track8_sum)
    print(f"  [Track VIII] LODO stability: Rat={track8_sum['vAN_lodo_rat_sign_stable_pct']}%, Human={track8_sum['vAN_lodo_human_sign_stable_pct']}% | PHH MNU mimic={track8_sum['vAK_phh_mnu_mimic_overlap_pct']}%")

    # =========================================================================
    # TRACK IX (vAP-vAT): Human Genomics & Comparative Disease Context
    # =========================================================================
    ot = json.loads((C.DATA_DIR / "human_ref/opentargets_hcc_cirrhosis.json").read_text())
    ot_hcc = ot.get("HCC", {}).get("scores_48", {})
    ot_cir = ot.get("Cirrhosis", {}).get("scores_48", {})

    hum_rows = []
    for g in C.CANDIDATES_48:
        hum_rows.append({
            "gene": g,
            "is_orig12": g in C.ORIG12,
            "OpenTargets_HCC_score": ot_hcc.get(g),
            "OpenTargets_Cirrhosis_score": ot_cir.get(g),
            "TCGA_LIHC_mut_freq_pct": tcga_mut[g]["mut_freq_pct"] if g in tcga_mut else 0.0,
            "GSE6764_Human_HCC_lfc": float(de_67_hcc.loc[g, "logFC"]) if g in de_67_hcc.index else np.nan,
            "GSE6764_Human_HCC_fdr": float(de_67_hcc.loc[g, "FDR"]) if g in de_67_hcc.index else np.nan,
            "GSE6764_Human_Cirrhosis_lfc": float(de_67_cirr.loc[g, "logFC"]) if g in de_67_cirr.index else np.nan,
            "GSE89632_Human_NASH_lfc": float(de_89_nash.loc[g, "logFC"]) if g in de_89_nash.index else np.nan,
            "human_exposure_validation": "bot_MISS_NO_DIRECT_HUMAN_EXPOSURE_COHORT",
        })
    hum_df = pd.DataFrame(hum_rows)
    hum_df.to_csv(C.TABLES_DIR / "REV001CvAP_human_disease_context_48.csv", index=False)

    track9_sum = {
        "runtime_s": round(time.time() - t0, 2),
        "vAP_hpa_matched": len(hpa),
        "vAR_ot_hcc_matched_48": int(hum_df["OpenTargets_HCC_score"].notna().sum()),
        "vAR_ot_cirrhosis_matched_48": int(hum_df["OpenTargets_Cirrhosis_score"].notna().sum()),
        "vAR_ot_hcc_orig12_matched": int(hum_df[hum_df["is_orig12"]]["OpenTargets_HCC_score"].notna().sum()),
        "vAS_tcga_lihc_mutated_in_48": int((hum_df["TCGA_LIHC_mut_freq_pct"] > 0).sum()),
        "vAT_cand48_sig_gse6764_hcc": int((hum_df["GSE6764_Human_HCC_fdr"] < 0.05).sum()),
        "vAT_orig12_sig_gse6764_hcc": int((hum_df[hum_df["is_orig12"]]["GSE6764_Human_HCC_fdr"] < 0.05).sum()),
        "vAT_human_exposure_status": C.bot_miss("NO_DIRECT_HUMAN_EXPOSURE_COHORT", "Disease-context annotation only; no causal nitrosamine exposure inference"),
    }
    C.write_strict_json(C.RES_DIR / "track09_summary.json", track9_sum)
    print(f"[REV001C Tracks IV-IX] COMPLETE in {track9_sum['runtime_s']}s! OT HCC={track9_sum['vAR_ot_hcc_matched_48']}/48, Orig12 HCC DE={track9_sum['vAT_orig12_sig_gse6764_hcc']}/12")
    return track9_sum


if __name__ == "__main__":
    run_tracks_4_to_9()
