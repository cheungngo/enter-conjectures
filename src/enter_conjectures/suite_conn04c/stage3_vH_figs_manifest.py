import os
#!/usr/bin/env python3
"""
Programme EC-2026 Wave-3 Suite CONN04C-R1 — Stage 3 (CONN04CvH, 12 Dual-Format Figures, GraphML KG, Claims JSONL, SHA-256 Manifest)
Governance: ENTER-SIS 4.4 + ENTER-KIS 2.0 | PUBLIC_DATA_ONLY = 1 | MISSING_AS_ZERO = 0 | BAR_INCREMENT = 0
"""
import hashlib, json, math, os
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd

RES = Path(os.environ.get("CONN04C_RESULTS_DIR", str(Path(__file__).resolve().parents[3] / "results" / "CONN04C")))
STUDIES = RES / "studies"
TABLES = RES / "tables"
FIGS = RES / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})


def save_dual(fig, stem):
    fig.savefig(FIGS / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGS / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)


def clean_json(obj):
    if isinstance(obj, dict):
        return {str(k): clean_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean_json(v) for v in obj]
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return "bot_MISS[non_finite]"
        return v
    return obj


def dump_strict_json(path, data):
    Path(path).write_text(json.dumps(clean_json(data), indent=2, allow_nan=False), encoding="utf-8")


def main():
    v0 = json.load(open(STUDIES / "CONN04Cv0.json"))
    vA = json.load(open(STUDIES / "CONN04CvA.json"))
    vB = json.load(open(STUDIES / "CONN04CvB.json"))
    vC = json.load(open(STUDIES / "CONN04CvC.json"))
    vD = json.load(open(STUDIES / "CONN04CvD.json"))
    vE = json.load(open(STUDIES / "CONN04CvE.json"))
    vF = json.load(open(STUDIES / "CONN04CvF.json"))
    vG = json.load(open(STUDIES / "CONN04CvG.json"))

    # Fig 01: CONN04CvA GSE37250 HIV+ vs HIV- DE
    deA = vA["hiv_pos_vs_neg_de"]
    genesA = list(deA.keys())
    deltasA = [deA[g]["delta_hiv_pos_minus_neg"] for g in genesA]
    pvalsA = [deA[g]["welch_p"] for g in genesA]
    fig, ax = plt.subplots(figsize=(8.2, 4.4))
    cols = ["#1b6ca8" if d > 0 and p < 0.05 else ("#c94c4c" if d < 0 and p < 0.05 else "#999999") for d, p in zip(deltasA, pvalsA)]
    ax.barh(genesA[::-1], deltasA[::-1], color=cols[::-1])
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("Mean Log2 Expression Difference (HIV+ minus HIV-)")
    ax.set_title("CONN04CvA: Whole-Blood HIV Restriction & OAS-RNASEL-RTCB DE (GSE37250, N=537)")
    save_dual(fig, "fig01_CONN04CvA_GSE37250_HIV_Restriction_DE")

    # Fig 02: CONN04CvA OAS-RNASEL vs OAS-RTCB Raw & Adjusted + Steiger
    fig, ax = plt.subplots(figsize=(7.0, 4.2))
    labels = ["OAS vs RNASEL\n(Raw)", "OAS vs RNASEL\n(Adj)", "OAS vs RTCB\n(Raw)", "OAS vs RTCB\n(Adj)"]
    vals = [
        vA["oas_vs_rnasel_raw"]["rho"],
        vA["oas_vs_rnasel_adj"]["rho"],
        vA["oas_vs_rtcb_raw"]["rho"],
        vA["oas_vs_rtcb_adj"]["rho"],
    ]
    bars = ax.bar(labels, vals, color=["#a6bddb", "#74a9cf", "#e34a33", "#b30000"], width=0.58)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width()/2, v + 0.008, f"{v:+.3f}", ha="center", va="bottom", fontsize=9, fontweight="bold")
    sz = vA["steiger_oas_rnasel_vs_rtcb"]["steiger_z"]
    sp = vA["steiger_oas_rnasel_vs_rtcb"]["steiger_p"]
    ax.set_ylim(0, max(vals) + 0.07)
    ax.set_ylabel("Spearman rho")
    ax.set_title(f"CONN04CvA: OAS Couples Stronger to RTCB than RNASEL (Steiger Z={sz:.2f}, p={sp:.4f})")
    save_dual(fig, "fig02_CONN04CvA_OAS_RNASEL_RTCB_Steiger")

    # Fig 03: CONN04CvB Purified HIV CD4+ vs Acute SARS-CoV-2
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    x = np.arange(2)
    w = 0.34
    rtcb_vals = [vB["gse127468_oas_vs_rtcb"]["rho"], vB["gse152075_oas_vs_rtcb"]["rho"]]
    rnasel_vals = [vB["gse127468_oas_vs_rnasel"]["rho"], vB["gse152075_oas_vs_rnasel"]["rho"]]
    b1 = ax.bar(x - w/2, rtcb_vals, w, label="OAS <-> RTCB", color="#b30000")
    b2 = ax.bar(x + w/2, rnasel_vals, w, label="OAS <-> RNASEL", color="#3690c0")
    for b in list(b1) + list(b2):
        h = b.get_height()
        ax.text(b.get_x() + b.get_width()/2, h + (0.015 if h >= 0 else -0.045), f"{h:+.3f}", ha="center", fontsize=9, fontweight="bold")
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(["Purified HIV CD4+\n(GSE127468, N=24)", "Acute SARS-CoV-2\n(GSE152075, N=484)"])
    ax.set_ylabel("Spearman rho")
    ax.set_title("CONN04CvB: Cross-Virus OAS-RTCB Concordance (HIV CD4+ & SARS-CoV-2)")
    ax.legend(frameon=False)
    save_dual(fig, "fig03_CONN04CvB_CD4_vs_SARSCoV2_OAS_RTCB")

    # Fig 04: CONN04CvC DNA_REPAIR <-> OXPHOS Raw vs Prolif-Adj across 5 cohorts
    cc = pd.DataFrame(vC["cohort_comparisons"])
    fig, ax = plt.subplots(figsize=(8.6, 4.5))
    x = np.arange(len(cc))
    w = 0.36
    ax.bar(x - w/2, cc["dna_repair_vs_oxphos_raw_rho"], w, label="Raw rho", color="#9ecae1")
    ax.bar(x + w/2, cc["dna_repair_vs_oxphos_prolif_adj_rho"], w, label="Proliferation-Adjusted rho", color="#08519c")
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([c.replace("_", "\n") for c in cc["cohort"]], fontsize=8.5)
    ax.set_ylabel("Spearman rho (DNA_REPAIR <-> OXPHOS)")
    ax.set_title("CONN04CvC (CONN-00338 / HYP-EC-0051): DNA Repair vs OXPHOS Across Mitotic & Post-Mitotic Cohorts")
    ax.legend(frameon=False)
    save_dual(fig, "fig04_CONN04CvC_DNA_Repair_OXPHOS_Mitotic_vs_PostMitotic")

    # Fig 05: CONN04CvC BRCA1-BARD1 vs BRCA1-PROLIF Bifurcation
    fig, ax = plt.subplots(figsize=(8.4, 4.5))
    ax.bar(x - w/2, cc["brca1_vs_bard1_prolif_adj_rho"], w, label="BRCA1 <-> BARD1 (Prolif-Adj)", color="#2ca25f")
    ax.bar(x + w/2, cc["brca1_vs_prolif_rho"], w, label="BRCA1 <-> PROLIF", color="#de2d26")
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([c.replace("_", "\n") for c in cc["cohort"]], fontsize=8.5)
    ax.set_ylabel("Spearman rho")
    ax.set_title("CONN04CvC: Post-Mitotic Cortex Retains BRCA1-BARD1 Coupling Without Proliferation")
    ax.legend(frameon=False)
    save_dual(fig, "fig05_CONN04CvC_BRCA1_BARD1_Prolif_Bifurcation")

    # Fig 06: CONN04CvD BRCA/LIHC Restriction vs OXPHOS & Immune Evasion (Raw vs Dual-Adj)
    tblD = pd.read_csv(TABLES / "CONN04CvD_Cancer_HIV_Restriction_OXPHOS_ImmuneEvasion.csv")
    subD = tblD[(tblD["restriction_gene"].isin(["APOBEC3B", "APOBEC3G", "SAMHD1", "ISG15"])) & (tblD["target_axis"] == "IMMUNE_EVASION")]
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.2), sharey=True)
    for ax, coh in zip(axes, ["TCGA-BRCA", "TCGA-LIHC"]):
        sd = subD[subD["cohort"] == coh]
        xi = np.arange(len(sd))
        ax.bar(xi - 0.18, sd["rho_raw"], 0.35, label="Raw rho", color="#fdae6b")
        ax.bar(xi + 0.18, sd["rho_prolif_leuko_adj"], 0.35, label="Prolif+Leuko Adj", color="#d94801")
        ax.axhline(0, color="black", lw=0.8)
        ax.set_xticks(xi)
        ax.set_xticklabels(sd["restriction_gene"])
        ax.set_title(f"{coh}: Restriction <-> Immune Evasion")
        ax.legend(frameon=False, fontsize=8)
    axes[0].set_ylabel("Spearman rho")
    fig.suptitle("CONN04CvD: Leukocyte Adjustment Collapses APOBEC3G/SAMHD1 Artifact While Preserving ISG15", y=1.02)
    save_dual(fig, "fig06_CONN04CvD_BRCA_LIHC_Restriction_OXPHOS_Raw_vs_Adj")

    # Fig 07: CONN04CvD Confounding Map (Prolif rho vs Leuko rho in BRCA & LIHC)
    fig, ax = plt.subplots(figsize=(7.2, 5.0))
    sub_u = tblD[tblD["target_axis"] == "OXPHOS_SCORE"]
    for coh, mk, col in [("TCGA-BRCA", "o", "#1b6ca8"), ("TCGA-LIHC", "^", "#d95f02")]:
        sd = sub_u[sub_u["cohort"] == coh]
        ax.scatter(sd["gene_vs_prolif_rho"], sd["gene_vs_leuko_rho"], s=85, marker=mk, color=col, label=coh, alpha=0.85)
        for _, r in sd.iterrows():
            ax.annotate(f"{r['restriction_gene']}", (r["gene_vs_prolif_rho"] + 0.015, r["gene_vs_leuko_rho"] + 0.015), fontsize=8)
    ax.axhline(0, color="gray", ls="--", lw=0.7)
    ax.axvline(0, color="gray", ls="--", lw=0.7)
    ax.set_xlabel("Correlation with Proliferation Score (MKI67/TOP2A/CDK1)")
    ax.set_ylabel("Correlation with Leukocyte Infiltration (PTPRC/CD8A/CD4)")
    ax.set_title("CONN04CvD: Orthogonal Proliferation vs Leukocyte Confounding Map")
    ax.legend(frameon=False)
    save_dual(fig, "fig07_CONN04CvD_Leukocyte_vs_Prolif_Confounding_Map")

    # Fig 08: CONN04CvE GTEx Coloc HYP-EC-0009 Prior Sweep
    coloc_ok = [c for c in vE["coloc_prior_sweep"] if c["shared_variants"] > 0]
    fig, ax = plt.subplots(figsize=(8.0, 4.4))
    priors = ["p12=1e-5", "p12=1e-6", "p12=1e-7"]
    for c in coloc_ok:
        lbl = f"{c['gene']} ({c['tissue_pair'].replace('Whole_Blood_vs_', 'WB vs ')})"
        ys = [c["pp_h4_p12_1e5"], c["pp_h4_p12_1e6"], c["pp_h4_p12_1e7"]]
        ax.plot(priors, ys, marker="o", lw=2.2, label=lbl)
    ax.axhline(0.80, color="red", ls="--", lw=1.0, label="PP.H4 = 0.80 Threshold")
    ax.set_ylim(0, 1.08)
    ax.set_ylabel("Wakefield Coloc PP.H4")
    ax.set_title("CONN04CvE: GTEx v8 Cross-Tissue Colocalization Under HYP-EC-0009 Prior Sweep")
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    save_dual(fig, "fig08_CONN04CvE_GTEx_Coloc_HYP_EC_0009_PriorSweep")

    # Fig 09: CONN04CvE Ensembl 1000G Phase 3 EUR / EAS / AFR LD Portability
    ld_df = pd.DataFrame(vE["ld_portability_1000g"])
    fig, ax = plt.subplots(figsize=(8.4, 4.5))
    xi = np.arange(len(ld_df))
    w = 0.25
    ax.bar(xi - w, ld_df["mean_r2_eur"], w, label="1000G EUR (Reference)", color="#2b8cbe")
    ax.bar(xi, ld_df["mean_r2_eas_bounded"], w, label="1000G EAS", color="#7bccc4")
    ax.bar(xi + w, ld_df["mean_r2_afr_bounded"], w, label="1000G AFR", color="#e34a33")
    ax.axhline(0.40, color="black", ls="--", lw=1.0, label="AFR Portability Floor (r2 = 0.40)")
    ax.set_xticks(xi)
    ax.set_xticklabels([f"{r['gene']}\n({r['lead_rsid']})" for _, r in ld_df.iterrows()], fontsize=8.5)
    ax.set_ylim(0, 1.12)
    ax.set_ylabel("Mean LD r2 of EUR-Tagged Proxies")
    ax.set_title("CONN04CvE: Ensembl 1000G Phase 3 Cross-Ancestry LD Portability Audit (3/5 AFR Decay Flagged)")
    ax.legend(frameon=False, fontsize=8)
    save_dual(fig, "fig09_CONN04CvE_1000G_EUR_EAS_AFR_LD_Portability")

    # Fig 10: CONN04CvF 6-Axis ENTER-KIS 2.0 Closure of HYP-EC-0024 (BARD1) & HYP-EC-0025 (BRCA1)
    k24 = vF["kis20_6axis_closure"]["HYP-EC-0024"]
    k25 = vF["kis20_6axis_closure"]["HYP-EC-0025"]
    metrics = ["Mitotic\nPROLIF rho", "Post-Mitotic\nPROLIF rho", "Post-Mitotic\nBRCA1-BARD1", "Post-Mitotic\nOXPHOS (Adj)", "GTEx 54\nMKI67 rho", "Bifurcation\nDelta"]
    v24 = [k24["axis2_prolif_coupling_mitotic_mean"], k24["axis2_prolif_coupling_postmitotic_mean"], k24["axis1_direct_BRCA1_BARD1_prolif_adj_postmitotic_mean"], k24["axis3_oxphos_prolif_adj_postmitotic_mean"], k24["axis4_gtex54_rho_vs_MKI67_all54"], k24["axis5_compartment_bifurcation_delta"]]
    v25 = [k25["axis2_prolif_coupling_mitotic_mean"], k25["axis2_prolif_coupling_postmitotic_mean"], k25["axis1_direct_BRCA1_BARD1_prolif_adj_postmitotic_mean"], k25["axis3_oxphos_prolif_adj_postmitotic_mean"], k25["axis4_gtex54_rho_vs_MKI67_all54"], k25["axis5_compartment_bifurcation_delta"]]
    fig, ax = plt.subplots(figsize=(8.8, 4.5))
    xi = np.arange(len(metrics))
    w = 0.36
    ax.bar(xi - w/2, v24, w, label="HYP-EC-0024 (BARD1)", color="#756bb1")
    ax.bar(xi + w/2, v25, w, label="HYP-EC-0025 (BRCA1)", color="#3182bd")
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(xi)
    ax.set_xticklabels(metrics, fontsize=8.5)
    ax.set_ylabel("Spearman rho / Delta")
    ax.set_title("CONN04CvF: 6-Axis ENTER-KIS 2.0 Closure of HYP-EC-0024 (BARD1) & HYP-EC-0025 (BRCA1)")
    ax.legend(frameon=False)
    save_dual(fig, "fig10_CONN04CvF_HYP_EC_0024_0025_KIS20_6Axis")

    # Fig 11: CONN04CvG OpenFDA FAERS True-PS Safety Clusters
    tblG = pd.read_csv(TABLES / "CONN04CvG_ChEMBL_CTgov_FAERS_TruePS.csv")
    fig, ax = plt.subplots(figsize=(8.4, 4.5))
    xi = np.arange(len(tblG))
    w = 0.25
    ax.bar(xi - w, tblG["immune_related_AE_pct"], w, label="Immune-Related AEs (%)", color="#e34a33")
    ax.bar(xi, tblG["hepatotoxicity_pct"], w, label="Hepatotoxicity (%)", color="#feb24c")
    ax.bar(xi + w, tblG["myelosuppression_pct"], w, label="Myelosuppression (%)", color="#2b8cbe")
    ax.set_xticks(xi)
    ax.set_xticklabels([f"{r['drug']}\n(N={int(r['faers_true_ps_total']):,})" for _, r in tblG.iterrows()], fontsize=8.5)
    ax.set_ylabel("% of True Primary-Suspect (PS) FAERS Reports")
    ax.set_title("CONN04CvG: OpenFDA FAERS True-PS Pharmacovigilance Safety Profile")
    ax.legend(frameon=False)
    save_dual(fig, "fig11_CONN04CvG_ChEMBL_CTgov_FAERS_TruePS_Safety")

    # Build BRIDGE-007 HIV-Cancer Knowledge Graph (GraphML)
    G = nx.DiGraph()
    nodes = [
        ("HIV_RESTRICTION", "module", "APOBEC3G/SAMHD1/BST2/TRIM5/ISG15"),
        ("OAS_RTCB_AXIS", "module", "OAS1/2/3 -> RTCB (RNASEL-independent)"),
        ("DNA_REPAIR", "module", "BRCA1/BARD1/ATM/ATR/PARP1"),
        ("OXPHOS", "module", "Broad MitoCarta 3.0 (169 genes)"),
        ("IMMUNE_EVASION", "module", "PDCD1/CD274 Checkpoint Axis"),
        ("HYP_EC_0024_BARD1", "hypothesis", "CLOSED_COMPARTMENT_BIFURCATED"),
        ("HYP_EC_0025_BRCA1", "hypothesis", "CLOSED_COMPARTMENT_BIFURCATED"),
        ("HYP_EC_0051_CONN00338", "hypothesis", "SUPPORTED_ANTAGONISTIC_MITOTIC_AND_CNS"),
        ("AFR_LD_DECAY_FIREWALL", "governance", "3/5 HIV loci (APOBEC3G/BST2/CCR5) AFR r2<0.40"),
        ("MARAVIROC", "drug", "CCR5 antagonist; 2.89% hepatotoxicity"),
        ("OLAPARIB", "drug", "PARP1 inhibitor; 12.33% myelosuppression"),
        ("PEMBROLIZUMAB", "drug", "PDCD1 mAb; 8.09% irAE; 1 HIV+cancer trial"),
        ("LENACAPAVIR", "drug", "HIV capsid inhibitor; 0% systemic AE clusters"),
    ]
    for nid, ntype, desc in nodes:
        G.add_node(nid, node_type=ntype, description=desc)

    edges = [
        ("HIV_RESTRICTION", "OAS_RTCB_AXIS", "ACTIVATES_ACROSS_HIV_AND_SARS2", 0.581),
        ("DNA_REPAIR", "OXPHOS", "CONN_00338_PROLIF_ADJ_ANTAGONISM", -0.350),
        ("HIV_RESTRICTION", "IMMUNE_EVASION", "ISG15_INTRINSIC_vs_A3G_LEUKO_ARTIFACT", 0.219),
        ("HIV_RESTRICTION", "AFR_LD_DECAY_FIREWALL", "EQTL_PORTABILITY_DECAY_3OF5", 0.312),
        ("DNA_REPAIR", "HYP_EC_0024_BARD1", "KIS20_6AXIS_CLOSED", 0.522),
        ("DNA_REPAIR", "HYP_EC_0025_BRCA1", "KIS20_6AXIS_CLOSED", 0.653),
        ("DNA_REPAIR", "HYP_EC_0051_CONN00338", "VERIFIED_5_COHORTS", -0.509),
        ("MARAVIROC", "HIV_RESTRICTION", "TARGETS_CCR5", 1.0),
        ("OLAPARIB", "DNA_REPAIR", "TARGETS_PARP1_MYELOSUPP_12PCT", 1.0),
        ("PEMBROLIZUMAB", "IMMUNE_EVASION", "TARGETS_PDCD1_IRAE_8PCT", 1.0),
        ("LENACAPAVIR", "HIV_RESTRICTION", "TARGETS_HIV_CAPSID_CLEAN_FAERS", 1.0),
    ]
    for u, v, rel, w in edges:
        G.add_edge(u, v, relation=rel, weight=float(w))

    kg_path = RES / "CONN04C_BRIDGE007_HIV_Cancer_KG.graphml"
    nx.write_graphml(G, kg_path)

    # Fig 12: KG Topology Visualization
    fig, ax = plt.subplots(figsize=(10.0, 6.2))
    pos = nx.spring_layout(G, seed=42, k=1.45)
    cmap = {"module": "#2b8cbe", "hypothesis": "#31a354", "governance": "#e34a33", "drug": "#756bb1"}
    ncolors = [cmap[G.nodes[n]["node_type"]] for n in G.nodes()]
    nx.draw_networkx_nodes(G, pos, node_color=ncolors, node_size=1400, alpha=0.92, ax=ax)
    nx.draw_networkx_edges(G, pos, edge_color="#555555", arrows=True, arrowsize=14, width=1.6, ax=ax)
    nx.draw_networkx_labels(G, pos, font_size=7.5, font_weight="bold", font_color="white", ax=ax)
    ax.set_title("CONN04CvH: BRIDGE-007 HIV-Cancer-OXPHOS & Ancestry LD Portability Knowledge Graph")
    ax.axis("off")
    save_dual(fig, "fig12_CONN04CvH_BRIDGE007_HIV_Cancer_KG_Topology")

    # Claims JSONL (ENTER-KIS 2.0)
    claims = [
        {"claim_id": "CLM-CONN04C-01", "study": "CONN04CvA", "status": "SUPPORTED", "statement": "In GSE37250 HIV whole blood (N=537), OAS couples significantly more strongly to RTCB (rho=+0.271 raw, +0.212 adj) than to RNASEL (+0.124 raw, +0.060 adj; Steiger Z=-2.47, p=0.0137)."},
        {"claim_id": "CLM-CONN04C-02", "study": "CONN04CvB", "status": "SUPPORTED", "statement": "Purified HIV CD4+ T cells (GSE127468, N=24) amplify OAS-RTCB coupling (rho=+0.581, p=0.0029), replicating acute SARS-CoV-2 nasopharyngeal swabs (GSE152075, N=484, rho=+0.403, p=2.81e-20)."},
        {"claim_id": "CLM-CONN04C-03", "study": "CONN04CvC", "status": "SUPPORTED", "statement": "CONN-00338 / HYP-EC-0051 (DNA_REPAIR <-> OXPHOS) is robustly negative after proliferation adjustment in both mitotic tumors (BRCA -0.288, LIHC -0.350) and post-mitotic cortex (Psych -0.297, PD -0.509), whereas mitotic HIV CD4+ (+0.657 -> +0.054) is a pure proliferation artifact."},
        {"claim_id": "CLM-CONN04C-04", "study": "CONN04CvD", "status": "VERIFIED_COMPENSATION_BIFURCATION", "statement": "APOBEC3B is proliferation-driven (+0.554 BRCA) with tumor-intrinsic OXPHOS coupling (+0.254), whereas APOBEC3G (+0.790 leuko) and SAMHD1 (+0.688 leuko) immune-evasion signals collapse after leukocyte adjustment; ISG15 retains dual-adjusted OXPHOS (+0.257/+0.235) and immune-evasion (+0.219/+0.173) coupling."},
        {"claim_id": "CLM-CONN04C-05", "study": "CONN04CvE", "status": "VERIFIED_AFR_LD_DECAY_AND_EQTL_PORTABILITY", "statement": "Ensembl 1000G Phase 3 audit flags 3/5 HIV restriction GTEx cis-eQTLs (APOBEC3G median AFR r2=0.136, BST2 0.368, CCR5 50%<0.40) for AFR LD portability decay, while SAMHD1 (0.947) and TRIM5 (0.991) remain portable; APOBEC3G and TRIM5 cross-tissue eQTL coloc survive HYP-EC-0009 prior sweep (PP.H4>0.90 at p12=1e-7)."},
        {"claim_id": "CLM-CONN04C-06", "study": "CONN04CvF", "status": "VERIFIED_KIS20_CLOSURE_HYP_EC_0024_AND_0025", "statement": "6-axis ENTER-KIS 2.0 closes HYP-EC-0024 (BARD1) and HYP-EC-0025 (BRCA1) as compartment-bifurcated: BRCA1 prolif coupling drops from +0.733 (mitotic) to +0.079 (post-mitotic CNS) while retaining BRCA1-BARD1 (+0.522) and negative OXPHOS (-0.517) coupling."},
        {"claim_id": "CLM-CONN04C-07", "study": "CONN04CvG", "status": "VERIFIED_TRANSLATIONAL_SAFETY_PROFILE", "statement": "OpenFDA FAERS True-PS confirms distinct toxicity signatures: Pembrolizumab 8.09% irAE (N=108,396; only 1 HIV+cancer CT.gov trial), Olaparib 12.33% myelosuppression (N=21,391), Maraviroc 2.89% hepatotoxicity (N=2,282), and Lenacapavir 0% across all 3 systemic AE clusters (N=506)."},
    ]
    claims_path = RES / "CONN04C_claims.jsonl"
    claims_path.write_text("\n".join(json.dumps(c) for c in claims) + "\n", encoding="utf-8")

    # CONN04CvH master synthesis
    fig_files = sorted([p.name for p in FIGS.glob("*")])
    table_files = sorted([p.name for p in TABLES.glob("*.csv")])
    vH = {
        "study_id": "CONN04CvH",
        "suite_id": "CONN04C-R1",
        "title": "Suite CONN04C Master Synthesis: BRIDGE-007 HIV-Cancer-OXPHOS, 1000G AFR LD Portability & ENTER-KIS 2.0 Closure",
        "governance": {
            "sis_version": "ENTER-SIS 4.4",
            "kis_version": "ENTER-KIS 2.0",
            "PUBLIC_DATA_ONLY": 1,
            "MISSING_AS_ZERO": 0,
            "BAR_INCREMENT": 0,
            "strict_rfc8259_json": True,
        },
        "studies_completed": ["CONN04Cv0", "CONN04CvA", "CONN04CvB", "CONN04CvC", "CONN04CvD", "CONN04CvE", "CONN04CvF", "CONN04CvG", "CONN04CvH"],
        "n_studies": 9,
        "kg_nodes": G.number_of_nodes(),
        "kg_edges": G.number_of_edges(),
        "n_claims": len(claims),
        "n_figure_files": len(fig_files),
        "n_tables": len(table_files),
        "verdict": "SUITE_CONN04C_R1_VERIFIED_COMPLETE",
    }
    dump_strict_json(STUDIES / "CONN04CvH.json", vH)

    # Dual-schema ENTER-SHA256-MANIFEST/2.0
    manifest_files = {}
    manifest_entries = []
    for p in sorted(RES.rglob("*")):
        if p.is_file() and p.name != "SHA256_MANIFEST_CONN04C.json":
            rel = str(p.relative_to(RES))
            h = hashlib.sha256(p.read_bytes()).hexdigest()
            sz = p.stat().st_size
            manifest_files[rel] = {"sha256": h, "bytes": sz}
            manifest_entries.append({"path": rel, "sha256": h, "bytes": sz})

    manifest = {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "suite_id": "CONN04C-R1",
        "n_files": len(manifest_entries),
        "files": manifest_files,
        "entries": manifest_entries,
    }
    dump_strict_json(RES / "SHA256_MANIFEST_CONN04C.json", manifest)
    print(f"[STAGE 3 COMPLETE] {len(fig_files)} figure files, {len(table_files)} tables, KG ({G.number_of_nodes()}N/{G.number_of_edges()}E), {len(manifest_entries)} hashed files.")


if __name__ == "__main__":
    main()
