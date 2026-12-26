#!/usr/bin/env python3
"""
12 Publication-Grade 300-DPI Dual-Format (PNG + SVG) Multi-Panel Figures (Fig01-Fig12),
Stitched Visual Critique Contact Sheet, Silent-Coercion AST Scanner, and ENTER-SHA256-MANIFEST/2.0
Merkle Sealer for Programme EC-2026 Wave-3 Suite rDrugN_W3 (Studies rDrugN029-rDrugN040).
"""
from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

from rdrugn3_suite.core_w3 import save_strict_json

# Okabe-Ito colorblind-safe scientific palette
NAVY = "#1B365D"
TEAL = "#008080"
CORAL = "#D55E00"
GOLD = "#E69F00"
PURPLE = "#6A3D9A"
SLATE = "#5C6B73"
SKY = "#56B4E9"
GREEN = "#009E73"


def generate_all_12_w3_figures(out_dir: Path) -> List[Path]:
    fig_dir = out_dir / "figures"
    tbl_dir = out_dir / "tables"
    fig_dir.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.2,
        "axes.titlesize": 10.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.facecolor": "white",
        "axes.facecolor": "#FAFBFD",
        "grid.alpha": 0.25,
        "axes.grid": True,
    })

    png_paths: List[Path] = []

    def _save(fig: plt.Figure, stem: str) -> None:
        fig.tight_layout(pad=1.35)
        p_png = fig_dir / f"{stem}.png"
        p_svg = fig_dir / f"{stem}.svg"
        fig.savefig(p_png, dpi=300, bbox_inches="tight")
        fig.savefig(p_svg, bbox_inches="tight")
        plt.close(fig)
        png_paths.append(p_png)

    # Fig01: rDrugN029 (8-Brain-Cell-Type Bryois cis-eQTL Sign Cancellation & CD38/ADORA Coloc)
    df29_s = pd.read_csv(tbl_dir / "rDrugN029_bryois_8celltype_sign_cancellation.csv")
    df29_c = pd.read_csv(tbl_dir / "rDrugN029_bryois_8celltype_coloc_and_prior_firewall.csv")
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.8))
    y29 = np.arange(len(df29_s))
    axes[0].barh(y29, df29_s["cancellation_index"], color=[CORAL if v >= 0.25 else TEAL for v in df29_s["cancellation_index"]])
    axes[0].axvline(0.25, color="#222", ls="--", lw=1.0, label="Cancellation >= 0.25")
    axes[0].set_yticks(y29)
    axes[0].set_yticklabels(df29_s["gene_symbol"], fontsize=8.3)
    axes[0].set_xlabel("8-Lineage Sign Cancellation Index")
    axes[0].set_title("A. rDrugN029: Cross-Lineage Sign Cancellation")
    axes[0].legend(fontsize=8)

    cd38_sub = df29_c[(df29_c["gene_symbol"] == "CD38") & (df29_c["gwas_trait"] == "IPDGC_Nalls2019_PD")].sort_values("pp_h4")
    axes[1].barh(np.arange(len(cd38_sub)), cd38_sub["pp_h4"], color=PURPLE)
    axes[1].axvline(0.80, color=CORAL, ls="--", lw=1.0, label="PP.H4 = 0.80 Gate")
    axes[1].set_yticks(np.arange(len(cd38_sub)))
    axes[1].set_yticklabels([c.replace(".neurons", "").replace(".cells", "") for c in cd38_sub["cell_type"]], fontsize=8.3)
    axes[1].set_xlabel("Wakefield PP.H4 (CD38 x IPDGC PD)")
    axes[1].set_title("B. 4p15.32 CD38 Glial vs Neuronal Resolution")
    axes[1].legend(fontsize=8)

    top29 = df29_c[df29_c["cell_type"] != "pb"].head(12).iloc[::-1]
    axes[2].barh(np.arange(len(top29)), top29["pp_h4"], color=NAVY, label="p12=1e-5")
    axes[2].scatter(top29["pp_h4_p12_1e6"], np.arange(len(top29)), color=GOLD, zorder=5, s=26, label="p12=1e-6")
    axes[2].scatter(top29["pp_h4_p12_1e4"], np.arange(len(top29)), color=SKY, zorder=5, s=26, label="p12=1e-4")
    axes[2].set_yticks(np.arange(len(top29)))
    axes[2].set_yticklabels([f"{r['gene_symbol']} ({r['cell_type'].split('.')[0][:6]}|{r['gwas_trait'].split('_')[-1]})" for _, r in top29.iterrows()], fontsize=7.5)
    axes[2].set_xlabel("Prior-Sensitivity PP.H4 Grid (HYP-EC-0009)")
    axes[2].set_title("C. Top Cell-Type Coloc & Prior Firewall")
    axes[2].legend(fontsize=7.6)
    _save(fig, "Fig01_rDrugN029_Bryois_8CellType_SignCancellation_and_Coloc")

    # Fig02: rDrugN030 (BRIDGE-001 LeafCutter cis-sQTL vs eQTL Dominance & GSE330130 ALS Spinal Pseudobulk)
    df30_d = pd.read_csv(tbl_dir / "rDrugN030_bridge001_sqtl_vs_eqtl_dominance.csv")
    df30_a = pd.read_csv(tbl_dir / "rDrugN030_gse330130_als_spinal_cryptic_targets.csv")
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.8))
    cols30 = [CORAL if c == "STRICT_SQTL_DOMINANCE" else (GOLD if c == "SQTL_INSTRUMENT_ADVANTAGE" else SLATE) for c in df30_d["dominance_class"]]
    axes[0].scatter(df30_d["pp_h4_eqtl"], df30_d["pp_h4_sqtl"], c=cols30, alpha=0.75, s=34, edgecolor="white", lw=0.4)
    axes[0].plot([0, 1], [0, 1], color="#333", ls="--", lw=0.9)
    axes[0].set_xlabel("Gene-Level cis-eQTL PP.H4")
    axes[0].set_ylabel("LeafCutter Intron cis-sQTL PP.H4")
    axes[0].set_title("A. rDrugN030: BRIDGE-001 sQTL vs eQTL Coloc")

    top30 = df30_d.head(10).iloc[::-1]
    axes[1].barh(np.arange(len(top30)), top30["delta_pph4_sqtl_minus_eqtl"], color=TEAL)
    axes[1].axvline(0.25, color=CORAL, ls="--", lw=1.0, label="Strict +0.25 Gate")
    axes[1].set_yticks(np.arange(len(top30)))
    axes[1].set_yticklabels([f"{r['gene_symbol']} ({r['tissue'].replace('GTEx_','').replace('CommonMind_','CMC_')}|{r['gwas_trait'].split('_')[-1]})" for _, r in top30.iterrows()], fontsize=7.4)
    axes[1].set_xlabel("ΔPP.H4 (LeafCutter sQTL - Gene eQTL)")
    axes[1].set_title("B. Top LeafCutter Splice-Dominant Pairs")
    axes[1].legend(fontsize=8)

    top_als = df30_a.head(10).iloc[::-1]
    axes[2].barh(np.arange(len(top_als)), top_als["hedges_g"], color=[CORAL if v < 0 else GREEN for v in top_als["hedges_g"]])
    axes[2].axvline(0, color="#222", lw=0.9)
    axes[2].set_yticks(np.arange(len(top_als)))
    axes[2].set_yticklabels([f"{r['gene']} ({str(r['cell_type'])[:12]})" for _, r in top_als.iterrows()], fontsize=7.8)
    axes[2].set_xlabel("ALS vs Control Hedges g (GSE330130, 121k nuclei)")
    axes[2].set_title("C. Human Spinal ALS Cryptic/Synaptic Targets")
    _save(fig, "Fig02_rDrugN030_BRIDGE001_LeafCutter_sQTL_Dominance_and_ALS")

    # Fig03: rDrugN031 (CGR-Lite & Human iPSC Citicoline 24-Set Synapse Ledger Convergence & X02 TOST Firewall)
    df31_p = pd.read_csv(tbl_dir / "rDrugN031_cgr_lite_citicoline_24set_synapse_projection.csv")
    df31_t = pd.read_csv(tbl_dir / "rDrugN031_x02_stress_tost_equivalence_firewall.csv")
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.9))
    sub31 = df31_p.dropna(subset=["citicoline_ipsc_z"]).sort_values("citicoline_ipsc_z").tail(12)
    axes[0].barh(np.arange(len(sub31)), sub31["citicoline_ipsc_z"], color=TEAL)
    axes[0].axvline(0, color="#222", lw=0.8)
    axes[0].set_yticks(np.arange(len(sub31)))
    axes[0].set_yticklabels([s[:24] for s in sub31["backbone_set_id"]], fontsize=7.6)
    axes[0].set_xlabel("Human iPSC Citicoline Enrichment t-Z (GSE299277)")
    axes[0].set_title("A. rDrugN031: Citicoline on Synapse Ledger")

    sub31_c = df31_p.dropna(subset=["cgr_lite_l1000_z"]).sort_values("cgr_lite_l1000_z").tail(12)
    axes[1].barh(np.arange(len(sub31_c)), sub31_c["cgr_lite_l1000_z"], color=NAVY)
    axes[1].axvline(0, color="#222", lw=0.8)
    axes[1].set_yticks(np.arange(len(sub31_c)))
    axes[1].set_yticklabels([s[:24] for s in sub31_c["backbone_set_id"]], fontsize=7.6)
    axes[1].set_xlabel("CGR-Lite (DXM+Bup+Piracetam) L1000 Z")
    axes[1].set_title("B. CGR-Lite k=3 Backbone Projection")

    y31t = np.arange(len(df31_t))
    axes[2].barh(y31t, df31_t["pearson_r_with_X02_light_stress"], color=GREEN)
    axes[2].axvline(-0.15, color=CORAL, ls="--", lw=1.1, label="TOST [-0.15, +0.15]")
    axes[2].axvline(0.15, color=CORAL, ls="--", lw=1.1)
    axes[2].set_xlim(-0.25, 0.25)
    axes[2].set_yticks(y31t)
    axes[2].set_yticklabels([r.split("_")[0] + " " + r.split("_")[1] for r in df31_t["regimen"]], fontsize=8.2)
    axes[2].set_xlabel("Correlation r with GSE285605 X02 Stress Axis")
    axes[2].set_title("C. X02 Sensory/Glucocorticoid TOST Firewall")
    axes[2].legend(fontsize=8)
    _save(fig, "Fig03_rDrugN031_CGR_Lite_Citicoline_SynapseLedger_and_X02_TOST")

    # Fig04: rDrugN032 (SEA-AD Subclass Braak Trajectories, dlPFC Visium GABRA5-KCC2 & Pareto Frontier)
    df32_s = pd.read_csv(tbl_dir / "rDrugN032_seaad_subclass_braak_trajectories.csv")
    df32_v = pd.read_csv(tbl_dir / "rDrugN032_visium_and_merfish_spatial_decoupling.csv")
    df32_p = pd.read_csv(tbl_dir / "rDrugN032_kcc2_kennedy_pareto_frontier.csv")
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.8))
    top32_s = df32_s.head(12).iloc[::-1]
    axes[0].barh(np.arange(len(top32_s)), top32_s["stouffer_camera_z"], color=CORAL)
    axes[0].set_yticks(np.arange(len(top32_s)))
    axes[0].set_yticklabels([f"{r['subclass']} | {str(r['gene_set'])[:15]}" for _, r in top32_s.iterrows()], fontsize=7.4)
    axes[0].set_xlabel("SEA-AD 4-Region Braak Stouffer Camera Z")
    axes[0].set_title("A. rDrugN032: GABAergic & Glial Braak Collapse")

    x32v = np.arange(len(df32_v))
    axes[1].bar(x32v - 0.17, df32_v["spot_pearson_r_raw"], width=0.33, color=NAVY, label="Raw Spot r")
    axes[1].bar(x32v + 0.17, df32_v["nnls_deconvolved_partial_r"], width=0.33, color=TEAL, label="6-Lineage NNLS r")
    axes[1].set_xticks(x32v)
    axes[1].set_xticklabels([p.replace("_vs_", "\nvs ")[:22] for p in df32_v["spatial_pair"]], rotation=22, ha="right", fontsize=7.4)
    axes[1].set_ylabel("Visium Spatial Correlation (4,986 spots)")
    axes[1].set_title("B. Human dlPFC Visium KCC2 & Glial Coupling")
    axes[1].legend(fontsize=7.8)

    c32p = [GREEN if f else CORAL for f in df32_p["on_efficacy_gated_pareto_frontier"]]
    axes[2].scatter(df32_p["chloride_or_dissociative_penalty"], df32_p["synaptogenic_efficacy_score"], c=c32p, s=80, edgecolor="#222")
    axes[2].set_xlim(0.0, 0.90)
    axes[2].set_ylim(0.30, 0.97)
    offsets_04c = [(7, -11), (7, 6), (7, -4), (-78, 7), (-92, -11), (-46, -13)]
    for idx_p, (_, r) in enumerate(df32_p.iterrows()):
        dx_p, dy_p = offsets_04c[idx_p % len(offsets_04c)]
        lbl_p = r["regimen"].split("_")[0] + "_" + r["regimen"].split("_")[1]
        axes[2].annotate(lbl_p, (r["chloride_or_dissociative_penalty"], r["synaptogenic_efficacy_score"]), xytext=(dx_p, dy_p), textcoords="offset points", fontsize=7.2)
    axes[2].set_xlabel("Low-KCC2 Chloride Backfire / Dissociative Penalty")
    axes[2].set_ylabel("Synaptogenic Rescue Efficacy Score")
    axes[2].set_title("C. Efficacy-Gated KCC2/Kennedy Pareto Frontier")
    _save(fig, "Fig04_rDrugN032_SEAAD_Visium_KCC2_Chloride_Backfire_Pareto")

    # Fig05: rDrugN033 (Adaptive ERAD TXNDC16 vs FOXRED2 Steiger, GTEx v10 Kynurenine Firewall & GSE104462 Ferroptosis)
    df33_s = pd.read_csv(tbl_dir / "rDrugN033_erad_upr_oxphos_steiger_dominance.csv")
    df33_k = pd.read_csv(tbl_dir / "rDrugN033_gtex_v10_54tissue_kynurenine_firewall.csv")
    df33_f = pd.read_csv(tbl_dir / "rDrugN033_gse104462_erastin_fer1_dynamic_rescue.csv")
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.8))
    x33 = np.arange(len(df33_s))
    axes[0].bar(x33 - 0.22, df33_s["partial_r_TXNDC16_vs_OXPHOS"], width=0.21, color=TEAL, label="TXNDC16-OXPHOS")
    axes[0].bar(x33, df33_s["partial_r_FOXRED2_vs_OXPHOS"], width=0.21, color=SLATE, label="FOXRED2-OXPHOS")
    axes[0].bar(x33 + 0.22, df33_s["partial_r_Kynurenine8_vs_OXPHOS"], width=0.21, color=CORAL, label="Kynurenine8-OXPHOS")
    axes[0].set_xticks(x33)
    axes[0].set_xticklabels([c.split("_")[0] + "\n(" + c.split("_")[2] + ")" for c in df33_s["cohort"]], fontsize=8.2)
    axes[0].set_ylabel("Deconvolved Partial Pearson r with OXPHOS")
    axes[0].set_title("A. rDrugN033: Adaptive ERAD Dominance (N=515)")
    axes[0].legend(fontsize=7.6)

    axes[1].barh(np.arange(len(df33_k)), np.log10(df33_k["peripheral_to_cns_tpm_ratio"].clip(lower=0.05)), color=[CORAL if p == "Kynurenine_8" else NAVY for p in df33_k["pathway"]])
    axes[1].axvline(math.log10(5.0), color="#222", ls="--", lw=1.0, label="5x Peripheral Gate")
    axes[1].set_yticks(np.arange(len(df33_k)))
    axes[1].set_yticklabels(df33_k["gene_symbol"], fontsize=7.6)
    axes[1].set_xlabel("log10(Peripheral / CNS Median TPM Ratio)")
    axes[1].set_title("B. GTEx v10 54-Tissue Kynurenine Firewall")
    axes[1].legend(fontsize=7.8)

    top33f = df33_f.head(10)
    xf = np.arange(len(top33f))
    axes[2].bar(xf - 0.17, top33f["lfc_erastin_vs_ctrl"], width=0.33, color=CORAL, label="Erastin vs Ctrl")
    axes[2].bar(xf + 0.17, top33f["lfc_fer1_rescue_vs_erastin"], width=0.33, color=GREEN, label="Fer-1 vs Erastin")
    axes[2].axhline(0, color="#222", lw=0.8)
    axes[2].set_xticks(xf)
    axes[2].set_xticklabels(top33f["gene_symbol"], rotation=32, ha="right", fontsize=8.0)
    axes[2].set_ylabel("log2 Fold Change (GSE104462)")
    axes[2].set_title("C. Dynamic Ferroptosis Induction & Rescue")
    axes[2].legend(fontsize=7.8)
    _save(fig, "Fig05_rDrugN033_Adaptive_ERAD_TXNDC16_Ferroptosis_Kynurenine_Firewall")

    # Fig06: rDrugN034 (GLP1R Nigral Paradox Resolution & BRIDGE-015/018 Neurovascular-Immune Coloc)
    df34_a = pd.read_csv(tbl_dir / "rDrugN034_glp1r_pdcd1_il7r_compartment_atlas.csv")
    df34_c = pd.read_csv(tbl_dir / "rDrugN034_neurovascular_immune_hypothalamic_coloc_mr.csv")
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.8))
    x34 = np.arange(len(df34_a))
    axes[0].bar(x34 - 0.18, df34_a["gtex_hypothalamus_tpm"], width=0.34, color=NAVY, label="Brain Hypothalamus")
    axes[0].bar(x34 + 0.18, df34_a["gtex_substantia_nigra_tpm"], width=0.34, color=CORAL, label="Substantia Nigra")
    axes[0].set_xticks(x34)
    axes[0].set_xticklabels(df34_a["gene_symbol"], rotation=28, ha="right", fontsize=8.2)
    axes[0].set_ylabel("GTEx v10 Median TPM")
    axes[0].set_title("A. rDrugN034: Hypothalamic vs Nigral Expression")
    axes[0].legend(fontsize=8)

    ms_sub = df34_a.dropna(subset=["ms_active_lesion_logfc"])
    xm = np.arange(len(ms_sub))
    axes[1].bar(xm - 0.17, ms_sub["ms_active_lesion_logfc"], width=0.33, color=PURPLE, label="Active Lesion (AL)")
    axes[1].bar(xm + 0.17, ms_sub["ms_chronic_active_logfc"], width=0.33, color=TEAL, label="Chronic Active (CA)")
    axes[1].axhline(0, color="#222", lw=0.8)
    axes[1].set_xticks(xm)
    axes[1].set_xticklabels(ms_sub["gene_symbol"], rotation=28, ha="right", fontsize=8.2)
    axes[1].set_ylabel("GSE138614 MS Lesion logFC (N=98)")
    axes[1].set_title("B. BRIDGE-015/018 Neuroinflammatory Lesion Shift")
    axes[1].legend(fontsize=8)

    top34 = df34_c.head(12).iloc[::-1]
    axes[2].barh(np.arange(len(top34)), top34["pp_h4"], color=TEAL)
    axes[2].axvline(0.50, color=GOLD, ls="--", lw=1.0, label="Suggestive 0.50")
    axes[2].set_yticks(np.arange(len(top34)))
    axes[2].set_yticklabels([f"{r['gene_symbol']} ({r['qtl_track'].replace('GTEx_','').replace('_ge','')[:9]}|{r['gwas_trait'].split('_')[-1][:6]})" for _, r in top34.iterrows()], fontsize=7.4)
    axes[2].set_xlabel("Wakefield Colocalization PP.H4")
    axes[2].set_title("C. Immune/Hypothalamic/Vascular Coloc Profile")
    axes[2].legend(fontsize=8)
    _save(fig, "Fig06_rDrugN034_GLP1R_Nigral_Paradox_and_Neurovascular_Immune_Gating")

    # Fig07: rDrugN035 (Transdiagnostic 9x32 Disorder-by-Module Mahalanobis Z_c Matrix & Tucker Congruence)
    df35_m = pd.read_csv(tbl_dir / "rDrugN035_transdiagnostic_32module_biotype_twas.csv")
    df35_t = pd.read_csv(tbl_dir / "rDrugN035_biotype_tucker_congruence.csv")
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.0))
    piv35 = df35_m.pivot(index="module_id", columns="gwas_trait", values="competitive_zc")
    top_mods = piv35.abs().max(axis=1).sort_values(ascending=False).head(16).index
    sub_piv = piv35.loc[top_mods]
    im = axes[0].imshow(sub_piv.values, aspect="auto", cmap="RdBu_r", vmin=-3.5, vmax=3.5)
    axes[0].set_yticks(np.arange(len(sub_piv)))
    axes[0].set_yticklabels([m[:20] for m in sub_piv.index], fontsize=7.0)
    axes[0].set_xticks(np.arange(sub_piv.shape[1]))
    axes[0].set_xticklabels([c.replace("FinnGen_R12_", "").replace("PanUKB_", "")[:8] for c in sub_piv.columns], rotation=40, ha="right", fontsize=7.3)
    axes[0].set_title("A. rDrugN035: Top 16 Modules Mahalanobis Z_c")
    fig.colorbar(im, ax=axes[0], fraction=0.046, pad=0.04)

    rdn8 = df35_m[df35_m["module_origin"] == "rDrugN_R2_Regulon"]
    piv_r8 = rdn8.pivot(index="module_id", columns="gwas_trait", values="competitive_zc")
    xr8 = np.arange(len(piv_r8))
    if "FinnGen_R12_MDD" in piv_r8.columns and "FinnGen_R12_OCD" in piv_r8.columns:
        axes[1].barh(xr8 - 0.17, piv_r8["FinnGen_R12_MDD"], height=0.33, color=NAVY, label="MDD")
        axes[1].barh(xr8 + 0.17, piv_r8["FinnGen_R12_OCD"], height=0.33, color=TEAL, label="OCD")
    axes[1].axvline(0, color="#222", lw=0.8)
    axes[1].set_yticks(xr8)
    axes[1].set_yticklabels([m.replace("RDN_R2_", "")[:20] for m in piv_r8.index], fontsize=7.5)
    axes[1].set_xlabel("10,000-Perm Competitive Z_c")
    axes[1].set_title("B. Wave-2 Regulons: MDD vs OCD Biotype Split")
    axes[1].legend(fontsize=8)

    top_tuck = df35_t.reindex(df35_t["tucker_congruence_phi"].abs().sort_values(ascending=False).index).head(12).iloc[::-1]
    axes[2].barh(np.arange(len(top_tuck)), top_tuck["tucker_congruence_phi"], color=[TEAL if v >= 0 else CORAL for v in top_tuck["tucker_congruence_phi"]])
    axes[2].axvline(0, color="#222", lw=0.8)
    axes[2].set_yticks(np.arange(len(top_tuck)))
    axes[2].set_yticklabels([f"{r['trait_a'].split('_')[-1][:7]} vs {r['trait_b'].split('_')[-1][:7]}" for _, r in top_tuck.iterrows()], fontsize=7.6)
    axes[2].set_xlabel("Tucker Factor Congruence Phi")
    axes[2].set_title("C. Transdiagnostic Module Profile Congruence")
    _save(fig, "Fig07_rDrugN035_Transdiagnostic_32Module_Mahalanobis_TWAS")

    # Fig08: rDrugN036 (chrX Non-PAR XCI Firewall, Chromatin Bivalency & 2-Cohort FEP Kennedy DNAm Bridge)
    df36_x = pd.read_csv(tbl_dir / "rDrugN036_chrx_nonpar_xci_domain_firewall.csv")
    df36_m = pd.read_csv(tbl_dir / "rDrugN036_fep_dnam_non_mhc_kennedy_glutamate_bridge.csv")
    df10_x = pd.read_csv(out_dir.parent / "rDrugN_R2_Results" / "tables" / "rDrugN021_ad_mdd_heritability_enrichment.csv") if (out_dir.parent / "rDrugN_R2_Results" / "tables" / "rDrugN021_ad_mdd_heritability_enrichment.csv").exists() else pd.DataFrame()
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.8))
    dom_counts = df36_x["xci_role"].value_counts()
    axes[0].bar(np.arange(len(dom_counts)), dom_counts.values, color=[PURPLE, CORAL, TEAL, SLATE][:len(dom_counts)])
    axes[0].set_xticks(np.arange(len(dom_counts)))
    axes[0].set_xticklabels([c.replace("_", "\n") for c in dom_counts.index], fontsize=7.8)
    axes[0].set_ylabel("Audited Pharmacogene / Adhesion Loci")
    axes[0].set_title("A. rDrugN036: chrX Non-PAR & XCI Domain Audit")

    top36m = df36_m.sort_values("p_fe").head(12).iloc[::-1]
    axes[1].barh(np.arange(len(top36m)), -np.log10(top36m["q_bh_fe"].clip(lower=1e-10)), color=NAVY)
    axes[1].axvline(-math.log10(0.05), color=CORAL, ls="--", lw=1.0, label="q_BH = 0.05")
    axes[1].set_yticks(np.arange(len(top36m)))
    def _clean_cpg_gene(r_row):
        pg = str(r_row.get("primary_gene", "")).strip()
        if pg and pg.lower() not in {"nan", "none"}:
            return pg[:12]
        ag = str(r_row.get("all_genes", "")).strip()
        if ag and ag.lower() not in {"nan", "none"}:
            return ag.split(";")[0][:12]
        return "Intergenic"

    axes[1].set_yticklabels([f"{r['cpg']} ({_clean_cpg_gene(r)})" for _, r in top36m.iterrows()], fontsize=7.6)
    axes[1].set_xlabel("-log10(2-Cohort Fixed-Effect BH q-value)")
    axes[1].set_title("B. Non-MHC FEP Blood DNAm Survivors (N=1,734)")
    axes[1].legend(fontsize=8)

    axes[2].scatter(df36_m["beta_26"], df36_m["beta_27"], c=TEAL, s=42, alpha=0.8, edgecolor="white")
    axes[2].axhline(0, color="#333", lw=0.8, ls="--")
    axes[2].axvline(0, color="#333", lw=0.8, ls="--")
    named36 = [r for _, r in df36_m.sort_values("p_fe").iterrows() if _clean_cpg_gene(r) != "Intergenic"][:5]
    offsets_08c = [(-38, 6), (-32, -11), (6, 6), (6, -11), (-36, 7)]
    for idx_c, r in enumerate(named36):
        dx_c, dy_c = offsets_08c[idx_c % len(offsets_08c)]
        axes[2].annotate(_clean_cpg_gene(r), (r["beta_26"], r["beta_27"]), xytext=(dx_c, dy_c), textcoords="offset points", fontsize=7.3)
    axes[2].set_xlabel("GSE152026 EU-GEI EPIC Effect (beta)")
    axes[2].set_ylabel("GSE152027 IoPPN 450K Effect (beta)")
    axes[2].set_title("C. Cross-Cohort Kennedy/Glutamate Replication")
    _save(fig, "Fig08_rDrugN036_chrX_XCI_Firewall_and_FEP_Kennedy_DNAm_Bridge")

    # Fig09: rDrugN037 (Tri-Axis NAD+ / Polyamine-eIF5A / SOCE Longevity MAGMA & Muscle NMN Quarantine)
    df37_m = pd.read_csv(tbl_dir / "rDrugN037_tri_axis_nad_longevity_healthspan_magma.csv")
    df37_c = pd.read_csv(tbl_dir / "rDrugN037_compartment_validation_eif5a_aorta_muscle_nmn.csv")
    s37_js = json.loads((out_dir / "studies" / "rDrugN037.json").read_text(encoding="utf-8"))
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.8))
    top37 = df37_m.head(14).iloc[::-1]
    axes[0].barh(np.arange(len(top37)), -np.log10(top37["cross_trait_acat_p"].clip(lower=1e-20)), color=[GOLD if a == "Positive_Longevity_Control" else (NAVY if "NAD" in a else TEAL) for a in top37["axis"]])
    axes[0].axvline(-math.log10(0.05), color=CORAL, ls="--", lw=1.0)
    axes[0].set_yticks(np.arange(len(top37)))
    axes[0].set_yticklabels(top37["gene_symbol"], fontsize=8.0)
    axes[0].set_xlabel("-log10(Cross-Trait mvAge/Healthspan/Lifespan/PD ACAT p)")
    axes[0].set_title("A. rDrugN037: Tri-Axis NAD+ Longevity Enrichment")

    z_comp = df37_m.dropna(subset=["mvAge_Rosoff2023_Z", "Zenin2019_Healthspan_ProLongevity_Z"])
    axes[1].scatter(z_comp["mvAge_Rosoff2023_Z"], z_comp["Zenin2019_Healthspan_ProLongevity_Z"], c=PURPLE, s=46, alpha=0.8)
    axes[1].axhline(0, color="#333", lw=0.8, ls="--")
    axes[1].axvline(0, color="#333", lw=0.8, ls="--")
    for _, r in z_comp.head(6).iterrows():
        axes[1].annotate(r["gene_symbol"], (r["mvAge_Rosoff2023_Z"], r["Zenin2019_Healthspan_ProLongevity_Z"]), xytext=(4, 3), textcoords="offset points", fontsize=7.5)
    axes[1].set_xlabel("Rosoff 2023 mvAge MAGMA Z (N=1.96M)")
    axes[1].set_ylabel("Zenin 2019 Pro-Healthspan Z (Polarity = -1.0)")
    axes[1].set_title("B. Polarity-Harmonized Longevity vs Healthspan")

    if not df37_c.empty:
        axes[2].barh(np.arange(len(df37_c)), df37_c["hedges_g_NMN_vs_Placebo"], color=TEAL)
        axes[2].axvline(0, color="#222", lw=0.8)
        axes[2].set_yticks(np.arange(len(df37_c)))
        axes[2].set_yticklabels(df37_c["gene"], fontsize=8.0)
        axes[2].set_xlabel("Hedges g (NMN vs Placebo, GSE157988 Muscle)")
        axes[2].set_title("C. Muscle NMN RCT (TISSUE_QUARANTINE)")
    _save(fig, "Fig09_rDrugN037_TriAxis_NAD_Polyamine_Longevity_and_Muscle_NMN")

    # Fig10: rDrugN038 (5-Ancestry 1000G LD Fine-Mapping Shrinkage & 9 Cryo-EM/X-Ray Pocket Contacts)
    df38_l = pd.read_csv(tbl_dir / "rDrugN038_5ancestry_1000g_ld_finemapping_rescue.csv")
    df38_p = pd.read_csv(tbl_dir / "rDrugN038_cryoem_xray_9structures_pocket_constraint.csv")
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.8))
    top38l = df38_l.head(14).iloc[::-1]
    axes[0].barh(np.arange(len(top38l)), top38l["credible_set_shrinkage_pct"], color=TEAL)
    axes[0].axvline(40.0, color=CORAL, ls="--", lw=1.0, label="40% Shrinkage Gate")
    axes[0].set_yticks(np.arange(len(top38l)))
    axes[0].set_yticklabels(top38l["gene_symbol"], fontsize=8.0)
    axes[0].set_xlabel("5-Ancestry LD Credible-Set Shrinkage (%)")
    axes[0].set_title("A. rDrugN038: 5-Superpopulation LD Rescue")
    axes[0].legend(fontsize=8)

    xp = np.arange(len(df38_p))
    axes[1].bar(xp - 0.17, df38_p["n_orthosteric_residues_lt_5A"], width=0.33, color=NAVY, label="< 5.0 A Orthosteric")
    axes[1].bar(xp + 0.17, df38_p["n_allosteric_shell_residues_lt_8A"], width=0.33, color=SKY, label="< 8.0 A Shell")
    axes[1].set_xticks(xp)
    axes[1].set_xticklabels([f"{r['pdb_id']}\n({r['gene_symbol']})" for _, r in df38_p.iterrows()], rotation=28, ha="right", fontsize=7.5)
    axes[1].set_ylabel("Contacting Receptor Residues")
    axes[1].set_title("B. 9 Cryo-EM/X-Ray Ligand-Pocket Shells")
    axes[1].legend(fontsize=7.8)

    uniq_g = df38_p.drop_duplicates("gene_symbol").dropna(subset=["gnomad_missense_oe"])
    xg = np.arange(len(uniq_g))
    axes[2].bar(xg - 0.17, uniq_g["gnomad_missense_oe"], width=0.33, color=PURPLE, label="Missense o/e")
    axes[2].bar(xg + 0.17, uniq_g["gnomad_loeuf_oe_upper"].dropna().reindex(uniq_g.index), width=0.33, color=GOLD, label="pLoF LOEUF")
    axes[2].axhline(1.0, color=CORAL, ls="--", lw=1.0, label="Neutral o/e = 1.0")
    axes[2].set_xticks(xg)
    axes[2].set_xticklabels(uniq_g["gene_symbol"], fontsize=8.5)
    axes[2].set_ylabel("Open Targets gnomAD Constraint Ratio")
    axes[2].set_title("C. Structural Target Missense & pLoF Constraint")
    axes[2].legend(fontsize=7.8)
    _save(fig, "Fig10_rDrugN038_5Ancestry_LD_Rescue_and_9CryoEM_Pocket_Constraint")

    # Fig11: rDrugN039 (OpenFDA FAERS True-PS Bystander Inflation, Auvelity vs Nuedexta DDI & CT.gov v2)
    df39_f = pd.read_csv(tbl_dir / "rDrugN039_openfda_faers_true_ps_bystander_stripped_matrix.csv")
    df39_c = pd.read_csv(tbl_dir / "rDrugN039_clinicaltrials_v2_and_ddi_census.csv")
    s39_js = json.loads((out_dir / "studies" / "rDrugN039.json").read_text(encoding="utf-8"))
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.9))
    obs39 = df39_f[df39_f["bystander_inflation_factor"].notna()].sort_values("bystander_inflation_factor", ascending=False).head(12).iloc[::-1]
    axes[0].barh(np.arange(len(obs39)), obs39["bystander_inflation_factor"], color=[CORAL if v >= 3.0 else TEAL for v in obs39["bystander_inflation_factor"]])
    axes[0].axvline(1.0, color="#222", ls="--", lw=0.9)
    axes[0].set_yticks(np.arange(len(obs39)))
    axes[0].set_yticklabels([d[:18] for d in obs39["drug"]], fontsize=7.6)
    axes[0].set_xlabel("Naive / True-PS Bystander Inflation Factor (x)")
    axes[0].set_title("A. rDrugN039: FAERS Bystander Co-Med Inflation")

    ddi = s39_js["auvelity_vs_nuedexta_and_ssri_ddi"]
    ddi_lbls = ["Auvelity\nQTc", "DXM+Quinidine\nQTc", "DXM+Bupropion\nSerotoninSyn", "DXM+SSRI\nSerotoninSyn"]
    ddi_vals = [ddi["auvelity_qtc_prolongation_reports"], ddi["dxm_plus_quinidine_qtc_reports"], ddi["dxm_plus_bupropion_serotonin_syndrome_reports"], ddi["dxm_plus_fluoxetine_or_escitalopram_serotonin_syndrome_reports"]]
    axes[1].bar(np.arange(4), ddi_vals, color=[GREEN, CORAL, GOLD, PURPLE])
    axes[1].set_xticks(np.arange(4))
    axes[1].set_xticklabels(ddi_lbls, fontsize=8.0)
    axes[1].set_ylabel("Live OpenFDA FAERS Co-Reported Cases")
    axes[1].set_title("B. Auvelity vs Quinidine QTc & SSRI DDI")

    top_ct = df39_c.sort_values("total_registered_trials", ascending=False).iloc[::-1]
    axes[2].barh(np.arange(len(top_ct)), top_ct["total_registered_trials"], color=NAVY)
    axes[2].set_yticks(np.arange(len(top_ct)))
    axes[2].set_yticklabels([q[:22] for q in top_ct["intervention_query"]], fontsize=7.6)
    axes[2].set_xlabel("Registered Studies (ClinicalTrials.gov API v2)")
    axes[2].set_title("C. Live Clinical Translation Trial Census")
    _save(fig, "Fig11_rDrugN039_OpenFDA_TruePS_Bystander_DDI_and_ClinicalTrials")

    # Fig12: rDrugN040 (30-Hypothesis REV001E Calibrated Audit, 3-Wave LOWO-CV & 12 New ENTER-KIS 2.0/3.0 Bridges)
    df40_h = pd.read_csv(tbl_dir / "rDrugN040_30hypothesis_rev001e_falsification_audit.csv")
    df40_l = pd.read_csv(tbl_dir / "rDrugN040_3wave_lowo_cv_calibration.csv")
    df40_k = pd.read_csv(tbl_dir / "rDrugN_W3_enter_kis2_connections.csv")
    fig, axes = plt.subplots(1, 3, figsize=(15.8, 4.9))

    by_st = df40_h.groupby(["study_id", "adjudication"]).size().unstack()
    for col_need in ["SUPPORTED", "FALSIFIED_BOUNDARY"]:
        if col_need not in by_st.columns:
            by_st[col_need] = 0
    by_st = by_st.where(by_st.notna(), other=0)
    xs40 = np.arange(len(by_st))
    axes[0].bar(xs40, by_st["SUPPORTED"].values, color=TEAL, label="SUPPORTED")
    axes[0].bar(xs40, by_st["FALSIFIED_BOUNDARY"].values, bottom=by_st["SUPPORTED"].values, color=CORAL, label="FALSIFIED_BOUNDARY")
    axes[0].set_xticks(xs40)
    axes[0].set_xticklabels(by_st.index, rotation=38, ha="right", fontsize=7.8)
    axes[0].set_ylabel("Preregistered Hypotheses (Total = 30)")
    axes[0].set_title("A. rDrugN040: REV001E Two-Sided Falsification")
    axes[0].legend(fontsize=7.8)

    xl = np.arange(len(df40_l))
    axes[1].bar(xl - 0.17, df40_l["out_of_wave_auroc"], width=0.33, color=NAVY, label="LOWO AUROC")
    axes[1].bar(xl + 0.17, 1.0 - df40_l["out_of_wave_brier_score"], width=0.33, color=GREEN, label="1 - Brier Score")
    axes[1].set_ylim(0.0, 1.08)
    axes[1].set_xticks(xl)
    axes[1].set_xticklabels(df40_l["held_out_wave"], fontsize=8.3)
    axes[1].set_ylabel("Out-of-Wave Calibration Metric")
    axes[1].set_title("B. 3-Wave LOWO-CV (41 Unified Studies)")
    axes[1].legend(fontsize=8)

    yk = np.arange(len(df40_k))
    axes[2].barh(yk, df40_k["kis2_calibrated_prob"], color=PURPLE)
    axes[2].axvline(0.85, color=CORAL, ls="--", lw=1.0, label="K1 Gate (0.85)")
    axes[2].set_xlim(0.0, 1.05)
    axes[2].set_yticks(yk)
    axes[2].set_yticklabels([f"{r['connection_id']} ({r['bridge_or_tension']})" for _, r in df40_k.iterrows()], fontsize=7.3)
    axes[2].set_xlabel("ENTER-KIS 2.0/3.0 Calibrated Probability")
    axes[2].set_title("C. 12 New Wave-3 ENTER-Conjectures Bridges")
    axes[2].legend(fontsize=8)
    _save(fig, "Fig12_rDrugN040_30Hypothesis_Calibration_3Wave_LOWO_and_Master_KG")

    return png_paths


def render_w3_contact_sheet(png_paths: Sequence[Path], dest_path: Path) -> Path:
    imgs = [Image.open(p).convert("RGB") for p in png_paths]
    w_thumb = 1050
    thumbs = []
    for im in imgs:
        h_t = int(im.height * (w_thumb / im.width))
        thumbs.append(im.resize((w_thumb, h_t), Image.Resampling.LANCZOS))
    cols = 2
    rows = math.ceil(len(thumbs) / cols)
    max_h = max(t.height for t in thumbs)
    sheet = Image.new("RGB", (cols * w_thumb + 30, rows * (max_h + 14) + 14), (255, 255, 255))
    for i, t in enumerate(thumbs):
        r, c = divmod(i, cols)
        sheet.paste(t, (10 + c * (w_thumb + 10), 10 + r * (max_h + 14)))
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    sheet.save(dest_path, format="PNG")
    return dest_path


def audit_ast_silent_coercions(src_root: Path, eg: Dict[str, Any]) -> List[Any]:
    etwas = eg["enter_twas"]
    violations: List[Any] = []
    for py_f in sorted(src_root.rglob("*.py")):
        res = etwas.scan_file_for_silent_coercions(py_f)
        if res:
            violations.extend([(py_f.name, x) for x in res])
    return violations


def seal_w3_sha256_manifest(out_dir: Path, eg: Dict[str, Any]) -> Dict[str, Any]:
    cgr_gov = eg["cgr_enter"].governance
    files = sorted([
        p for p in out_dir.rglob("*")
        if p.is_file() and p.name != "ENTER_SHA256_MANIFEST.json" and "__pycache__" not in str(p) and ".pytest_cache" not in str(p)
    ])
    rel_list = [str(p.relative_to(out_dir)) for p in files]
    entries = []
    for p, rel in zip(files, rel_list):
        entries.append({
            "path": rel,
            "size_bytes": int(p.stat().st_size),
            "sha256": cgr_gov.sha256_file(p),
        })
    merkle_res = cgr_gov.merkle_sha256_directory(out_dir, rel_list, reject_unlisted=False)
    merkle_root = merkle_res[0] if isinstance(merkle_res, tuple) else str(merkle_res)
    manifest = {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "suite_id": "rDrugN_W3",
        "studies_range": "rDrugN029-rDrugN040",
        "unified_programme_span": "rDrugN000-rDrugN040 (41 studies)",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "merkle_root_sha256": merkle_root,
        "file_count": len(entries),
        "files": entries,
    }
    save_strict_json(out_dir / "ENTER_SHA256_MANIFEST.json", manifest)
    return manifest
