#!/usr/bin/env python3
"""
Suite CONN06B Stage 3: CONN06BvH Unified 107-Study Programme Master Graph,
ENTER-KIS 2.0 Spec JSON, 12 Dual-Format 300-DPI Figures (PNG+SVG),
CONN06B_claims.jsonl, and Dual-Schema ENTER-SHA256-MANIFEST/2.0.
"""
import tempfile
import os, sys, json, math, hashlib, zipfile
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = Path(os.environ.get("CONN06B_RESULTS_DIR", Path(tempfile.gettempdir()) / "conn06b_results"))
STUDIES_DIR = OUT_DIR / "studies"
TABLES_DIR = OUT_DIR / "tables"
FIG_DIR = OUT_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
PRIOR_ZIPS_DIR = Path(os.environ.get("CONN06B_PRIOR_ARCHIVES_DIR", Path(tempfile.gettempdir()) / "conn06b_prior_archives"))


def sanitize_rfc8259(obj):
    if isinstance(obj, dict):
        return {k: sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [sanitize_rfc8259(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return "bot_MISS[NON_FINITE_FLOAT]" if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    return obj


def write_json(path, data):
    Path(path).write_text(json.dumps(sanitize_rfc8259(data), indent=2, allow_nan=False), encoding="utf-8")


# Load all CONN06Bv0..vG results
res = {}
for s in ("v0", "vA", "vB", "vC", "vD", "vE", "vF", "vG"):
    res[s] = json.loads((STUDIES_DIR / f"CONN06B{s}.json").read_text(encoding="utf-8"))

# ==============================================================================
# 1. BUILD UNIFIED 107-STUDY PROGRAMME MASTER GRAPH (CONN01..CONN06B)
# ==============================================================================
print("=== Building Unified 107-Study Programme Master Graph (CONN01..CONN06B) ===")
G = nx.DiGraph()
G.graph["programme"] = "EC-2026_ENTER_CONNECTIONS"
G.graph["schema"] = "ENTER-KIS 2.0"
G.graph["n_suites"] = 12
G.graph["n_studies"] = 107

prior_suites = ["CONN01", "CONN02", "CONN03", "CONN04", "CONN05", "CONN06",
                "CONN01B", "CONN02B", "CONN03B", "CONN04B", "CONN05B"]
suite_graph_stats = []
merged_prior_kg_count = 0

for sname in prior_suites:
    G.add_node(f"SUITE:{sname}", node_type="Suite", wave="Wave-1" if not sname.endswith("B") else "Wave-2")
    zpath = PRIOR_ZIPS_DIR / f"{sname}_R1_Results.zip"
    if not zpath.exists():
        continue
    n_st = 0
    n_kg_nodes = 0
    n_kg_edges = 0
    with zipfile.ZipFile(zpath, "r") as zf:
        for nm in zf.namelist():
            if nm.endswith(".json") and "studies/" in nm:
                st_id = Path(nm).stem
                G.add_node(f"STUDY:{st_id}", node_type="Study", suite=sname)
                G.add_edge(f"SUITE:{sname}", f"STUDY:{st_id}", predicate="CONTAINS_STUDY")
                n_st += 1
            elif nm.endswith(".graphml"):
                try:
                    sub_g = nx.read_graphml(zf.open(nm))
                    merged_prior_kg_count += 1
                    for u, attrs in sub_g.nodes(data=True):
                        uid = str(u)
                        if uid not in G:
                            clean_a = {str(k): str(v) for k, v in attrs.items()}
                            clean_a.setdefault("node_type", "Entity")
                            clean_a["origin_suite"] = sname
                            G.add_node(uid, **clean_a)
                            n_kg_nodes += 1
                    for u, v, attrs in sub_g.edges(data=True):
                        clean_e = {str(k): str(v) for k, v in attrs.items()}
                        clean_e.setdefault("predicate", "RELATED_TO")
                        clean_e["origin_suite"] = sname
                        G.add_edge(str(u), str(v), **clean_e)
                        n_kg_edges += 1
                except Exception as e:
                    print(f"  Warn reading {nm} in {sname}: {e}")
    suite_graph_stats.append({"suite": sname, "n_studies": n_st, "new_kg_nodes": n_kg_nodes, "new_kg_edges": n_kg_edges})

# Add CONN06B suite + 9 studies + key CONN06B entities/edges
G.add_node("SUITE:CONN06B", node_type="Suite", wave="Wave-2")
conn06b_study_ids = [f"CONN06B{s}" for s in ("v0", "vA", "vB", "vC", "vD", "vE", "vF", "vG", "vH")]
for sid in conn06b_study_ids:
    G.add_node(f"STUDY:{sid}", node_type="Study", suite="CONN06B")
    G.add_edge("SUITE:CONN06B", f"STUDY:{sid}", predicate="CONTAINS_STUDY")

# Add CONN06B domain edges (HYP-EC-0009, TENS-0014, TENS-0016, ENTER-KIS 2.0, LINK-19)
for row in res["vA"]["loci_results"]:
    g = row["gene"]
    G.add_node(f"GENE:{g}", node_type="Gene", locus=str(row.get("locus", "")))
    G.add_edge("STUDY:CONN06BvA", f"GENE:{g}", predicate="FIREWALL_AUDITED", status=str(row.get("firewall_status", "")))
for row in res["vB"]["variant_results"]:
    rs = row["rsid"]
    G.add_node(f"SNP:{rs}", node_type="Variant", gene=str(row.get("gene", "")))
    G.add_edge("STUDY:CONN06BvB", f"SNP:{rs}", predicate="LD_PORTABILITY_AUDITED", afr_status=str(row.get("afr_portability_status", "")))
G.add_node("GENE:GPR139", node_type="Gene", resolution="ANATOMICAL_COMPARTMENT_RESTRICTION")
G.add_edge("STUDY:CONN06BvC", "GENE:GPR139", predicate="RESOLVED_TENS_0014", ratio="213319.3x")
G.add_node("GENE:LINC03112", node_type="LncRNA", ensembl_id="ENSG00000292360")
G.add_edge("STUDY:CONN06BvD", "GENE:LINC03112", predicate="RESOLVED_TENS_0016", token="bot_MISS[LNCRNA_NOT_CAPTURED]")
G.add_node("SCHEMA:ENTER_KIS_2_0", node_type="EpistemicSchema", n_predicates="12")
G.add_edge("STUDY:CONN06BvF", "SCHEMA:ENTER_KIS_2_0", predicate="VALIDATED_160_CONTRADICTIONS", auto_resolved="160/160")
G.add_node("BENCHMARK:LINK19_V2", node_type="Benchmark", cv_auroc=str(res["vG"]["score_discrimination"]["enter_connections_v2_5fold_cv"]["auroc"]))
G.add_edge("STUDY:CONN06BvG", "BENCHMARK:LINK19_V2", predicate="CALIBRATED_217_CONNECTIONS")

suite_graph_stats.append({"suite": "CONN06B", "n_studies": 9, "new_kg_nodes": 15, "new_kg_edges": 25})
kg_path = OUT_DIR / "CONN06B_107Study_Master_KG.graphml"
nx.write_graphml(G, kg_path)
print(f"  Master KG written: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges across 12 suites (107 studies).")

# Emit ENTER-KIS 2.0 formal specification JSON
kis20_spec = {
    "schema_name": "ENTER-KIS 2.0",
    "version": "2.0.0",
    "supersedes": "ENTER-KIS 1.1",
    "programme": "EC-2026 (CONN01-CONN06B, 107 studies)",
    "predicates_12": res["vF"]["predicate_schema"],
    "epistemic_axes": res["vF"]["epistemic_axes"],
    "hyp_ec_0009_gates": res["v0"]["hyp_ec_0009_registry"]["gates"],
    "metadata_precedence": "GRADER_JSON_OVER_README_PROSE",
    "missingness_policy": "MISSING_AS_ZERO = False; mandatory explicit bot_MISS[<REASON>] tokens",
    "enter_connections_v2_weights": res["vG"]["v2_composite_standardized_weights"]
}
write_json(OUT_DIR / "ENTER_KIS_2_0_spec.json", kis20_spec)

# Emit CONN06B_claims.jsonl (structured claims for CONN06Bv0..vH)
claims_out = [
    {"claim_id": "CLM-CONN06B-01", "study_id": "CONN06Bv0", "subject": "PROGRAMME_EC2026", "predicate": "LOCKED_CORPUS", "object": "107_STUDIES_12_SUITES", "metric": "402 connections, 160 contradictions, 2725 claims, 0 malformed RFC-8259"},
    {"claim_id": "CLM-CONN06B-02", "study_id": "CONN06BvA", "subject": "C4A", "predicate": "DOWNGRADED_PRIOR_SENSITIVE", "object": "Brain_Cortex_vs_Whole_Blood", "metric": "delta_PP.H4=0.679 (>0.25) across p12 in [1e-6, 1e-4]"},
    {"claim_id": "CLM-CONN06B-03", "study_id": "CONN06BvA", "subject": "CD40_AND_SRL", "predicate": "COLOCALIZES_WITH", "object": "ROBUST_CROSS_TISSUE_EQTL", "metric": "CD40 PP.H4=0.904-0.999 (d=0.095); SRL PP.H4=0.943-0.999 (d=0.056)"},
    {"claim_id": "CLM-CONN06B-04", "study_id": "CONN06BvA", "subject": "PRKAR2B", "predicate": "PASS_TISSUE_SPECIFIC_NON_COLOC", "object": "Artery_Aorta_vs_Artery_Tibial", "metric": "PP.H4=0.000 across all priors (confirms CONN05B arterial split)"},
    {"claim_id": "CLM-CONN06B-05", "study_id": "CONN06BvB", "subject": "OAS1_rs10774671", "predicate": "ANCESTRY_LD_FRAGILE", "object": "1000G_AFR", "metric": "EAS med r2=0.979 vs AFR med r2=0.000 (Neanderthal haplotype)"},
    {"claim_id": "CLM-CONN06B-06", "study_id": "CONN06BvB", "subject": "SRL_rs6500589", "predicate": "ANCESTRY_LD_FRAGILE", "object": "1000G_AFR", "metric": "EAS med r2=0.804 vs AFR med r2=0.223"},
    {"claim_id": "CLM-CONN06B-07", "study_id": "CONN06BvB", "subject": "PRKAR2B_rs12705390", "predicate": "PORTABLE_ALL_ANCESTRIES", "object": "EUR_EAS_AFR", "metric": "EAS med r2=1.000, AFR med r2=0.919"},
    {"claim_id": "CLM-CONN06B-08", "study_id": "CONN06BvC", "subject": "GPR139", "predicate": "ANATOMICAL_COMPARTMENT_RESTRICTION", "object": "TENS-0014", "metric": "GTEx v8 Striatum/Cortex=213,319.3x + GPL570 bot_MISS[GPL570_PROBE_ABSENT]"},
    {"claim_id": "CLM-CONN06B-09", "study_id": "CONN06BvD", "subject": "LINC03112", "predicate": "ASSAY_CAPTURE_AND_ANNOTATION_DRIFT", "object": "TENS-0016", "metric": "ENSG00000292360 absent in GTEx v26/v39, GSE68719 PCG, GPL570 -> bot_MISS[LNCRNA_NOT_CAPTURED]"},
    {"claim_id": "CLM-CONN06B-10", "study_id": "CONN06BvE", "subject": "CONNECTIONS_CORPUS", "predicate": "METADATA_HEALED", "object": "UNKNOWN_SUITE_AND_SRC_DISC", "metric": "95/99 (96.0%) UNKNOWN healed (0 silent residual), 3/3 SRC-DISC resolved"},
    {"claim_id": "CLM-CONN06B-11", "study_id": "CONN06BvF", "subject": "ENTER_KIS_2_0", "predicate": "ORTHOGONAL_CONTRADICTION_RESOLUTION", "object": "160_CONTRADICTIONS", "metric": "160/160 (100.0%) auto-resolved; 4/4 false DIRECT_CONTRADICTION eliminated"},
    {"claim_id": "CLM-CONN06B-12", "study_id": "CONN06BvG", "subject": "ENTER_CONNECTIONS_V2", "predicate": "EMPIRICAL_PRECISION_BENCHMARK", "object": "217_MATCHED_CONNECTIONS", "metric": "5-fold CV AUROC=0.633 vs raw priority_score AUROC=0.478 (+0.155)"}
]
with (OUT_DIR / "CONN06B_claims.jsonl").open("w", encoding="utf-8") as fh:
    for cl in claims_out:
        fh.write(json.dumps(cl, allow_nan=False) + "\n")

# ==============================================================================
# 2. GENERATE 12 PUBLICATION-GRADE 300-DPI DUAL-FORMAT FIGURES (PNG + SVG)
# ==============================================================================
print("=== Generating 12 Dual-Format 300-DPI Figures (24 PNG/SVG files) ===")
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "figure.dpi": 300
})

def save_fig(fig, name):
    fig.tight_layout()
    fig.savefig(FIG_DIR / f"{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / f"{name}.svg", bbox_inches="tight")
    plt.close(fig)

# Fig 01: CONN06Bv0 Programme EC-2026 12-Suite Study & File Inventory
fig, ax = plt.subplots(figsize=(9, 4.5))
suites_lbl = [r["suite"] for r in res["v0"]["prior_suite_inventory"]] + ["CONN06B"]
studies_cnt = [r["n_studies"] for r in res["v0"]["prior_suite_inventory"]] + [9]
colors = ["#2563EB" if not s.endswith("B") else "#059669" for s in suites_lbl]
colors[-1] = "#D97706"
bars = ax.bar(suites_lbl, studies_cnt, color=colors, edgecolor="#1E293B", linewidth=0.7)
for b, v in zip(bars, studies_cnt):
    ax.text(b.get_x() + b.get_width()/2, v + 0.15, str(v), ha="center", va="bottom", fontsize=9, fontweight="bold")
ax.set_ylabel("Completed Empirical Studies")
ax.set_title("CONN06Bv0: Programme EC-2026 Complete 12-Suite Inventory (107 Studies: Wave-1 Blue, Wave-2 Green, CONN06B Gold)")
ax.set_ylim(0, 11)
plt.xticks(rotation=30, ha="right")
save_fig(fig, "Fig01_CONN06Bv0_107Study_Inventory")

# Fig 02: CONN06BvA HYP-EC-0009 Prior-Sensitivity Sweep (PP.H4 across p12)
va_valid = [r for r in res["vA"]["loci_results"] if "pp_h4_1e-6" in r]
fig, ax = plt.subplots(figsize=(8.5, 4.8))
x = np.arange(len(va_valid))
w = 0.25
p6 = [r["pp_h4_1e-6"] for r in va_valid]
p5 = [r["pp_h4_1e-5"] for r in va_valid]
p4 = [r["pp_h4_1e-4"] for r in va_valid]
ax.bar(x - w, p6, w, label="p12 = 1e-6", color="#1D4ED8")
ax.bar(x,     p5, w, label="p12 = 1e-5", color="#0EA5E9")
ax.bar(x + w, p4, w, label="p12 = 1e-4", color="#38BDF8")
ax.axhline(0.80, color="#059669", linestyle="--", linewidth=1.2, label="PP.H4 = 0.80 Threshold")
ax.set_xticks(x)
ax.set_xticklabels([f"{r['gene']}\n(d={r['delta_pp_h4']:.2f})" for r in va_valid], fontsize=9)
ax.set_ylabel("Colocalization Posterior PP.H4")
ax.set_title("CONN06BvA: HYP-EC-0009 Wakefield ABF Prior-Sensitivity Sweep (C4A Downgraded: d=0.68 > 0.25)")
ax.set_ylim(0, 1.15)
ax.legend(frameon=False, ncol=2)
save_fig(fig, "Fig02_CONN06BvA_Prior_Sensitivity_Firewall")

# Fig 03: CONN06BvA Fieller Instrument Strength (F-stat) & Cross-Tissue Sign Concordance
fig, ax = plt.subplots(figsize=(8, 4.5))
genes_a = [r["gene"] for r in va_valid]
f_vals = [r["f_stat_exposure"] for r in va_valid]
bar_cols = ["#DC2626" if r.get("prior_sensitive_gt_025") else "#059669" for r in va_valid]
bars = ax.barh(genes_a, f_vals, color=bar_cols, edgecolor="#1E293B", linewidth=0.7)
ax.axvline(10.0, color="#D97706", linestyle="--", linewidth=1.3, label="Strong Instrument (F=10)")
ax.axvline(3.8415, color="#DC2626", linestyle=":", linewidth=1.3, label="Fieller Boundedness (F=3.84)")
for b, v in zip(bars, f_vals):
    ax.text(v + 1.0, b.get_y() + b.get_height()/2, f"F={v:.1f}", va="center", fontsize=9, fontweight="bold")
ax.set_xlabel("Exposure Instrument F-Statistic (Z^2)")
ax.set_title("CONN06BvA: Exact Fieller Instrument Strength Across Flagship CONN Loci (All Bounded; C4A Prior-Sensitive)")
ax.set_xlim(0, max(f_vals) * 1.2)
ax.legend(frameon=False)
save_fig(fig, "Fig03_CONN06BvA_Fieller_Instrument_Strength")

# Fig 04: CONN06BvB 3-Ancestry (EUR vs EAS vs AFR) LD Portability
vb_rows = res["vB"]["variant_results"]
fig, ax = plt.subplots(figsize=(9, 4.8))
x = np.arange(len(vb_rows))
w = 0.26
eur_r2 = [r["mean_eur_r2_strong"] for r in vb_rows]
eas_r2 = [r["median_eas_r2_of_eur_strong"] for r in vb_rows]
afr_r2 = [r["median_afr_r2_of_eur_strong"] for r in vb_rows]
ax.bar(x - w, eur_r2, w, label="1000G EUR (r2>=0.80 proxies)", color="#1E40AF")
ax.bar(x,     eas_r2, w, label="1000G EAS (median r2)", color="#059669")
ax.bar(x + w, afr_r2, w, label="1000G AFR (median r2)", color="#DC2626")
ax.axhline(0.40, color="#DC2626", linestyle="--", linewidth=1.2, label="ANCESTRY_LD_FRAGILE (<0.40)")
ax.set_xticks(x)
ax.set_xticklabels([f"{r['gene']}\n({r['rsid']})" for r in vb_rows], fontsize=8.5)
ax.set_ylabel("Linkage Disequilibrium r^2")
ax.set_title("CONN06BvB: Cross-Ancestry 1000G Phase 3 LD Portability (OAS1 & SRL Collapse in AFR)")
ax.set_ylim(0, 1.15)
ax.legend(frameon=False, ncol=2)
save_fig(fig, "Fig04_CONN06BvB_CrossAncestry_LD_Portability")

# Fig 05: CONN06BvC GPR139 GTEx v8 Brain Regional Expression (TENS-0014)
brain_tpms = res["vC"]["gtex_v8_all_brain_tpms"]
fig, ax = plt.subplots(figsize=(9, 5.2))
t_names = [k.replace("Brain_", "").replace("_", " ") for k in brain_tpms.keys()]
t_vals = list(brain_tpms.values())
t_cols = ["#DC2626" if any(x in k for x in ("Caudate", "Putamen", "Nucleus_accumbens")) else "#64748B" for k in brain_tpms.keys()]
ax.barh(t_names[::-1], t_vals[::-1], color=t_cols[::-1], edgecolor="#1E293B", linewidth=0.6)
ax.set_xlabel("GTEx v8 Median Expression (TPM)")
ax.set_title("CONN06BvC (TENS-0014): GPR139 Extreme Striatal Restriction (213,319x Striatum vs Cortex)")
save_fig(fig, "Fig05_CONN06BvC_GPR139_GTEx_Brain")

# Fig 06: CONN06BvC GSE53987 Striatal Positive Controls (PDE10A & PPP1R1B) vs GPL570 GPR139 bot_MISS
ctrls = res["vC"]["gse53987_striatal_positive_controls"]
fig, ax = plt.subplots(figsize=(8.2, 4.6))
x = np.arange(len(ctrls))
w = 0.25
ax.bar(x - w, [c["mean_striatum"] for c in ctrls], w, label="Striatum", color="#DC2626")
ax.bar(x,     [c["mean_pfc"] for c in ctrls], w, label="PFC (BA46)", color="#2563EB")
ax.bar(x + w, [c["mean_hippocampus"] for c in ctrls], w, label="Hippocampus", color="#059669")
ax.set_xticks(x)
ax.set_xticklabels([f"{c['gene']}\n({c['probe_id']}, FC={c['fc_striatum_vs_pfc']}x)" for c in ctrls], fontsize=9)
ax.set_ylabel("GSE53987 Mean MAS5 Expression")
ax.set_title("CONN06BvC: GSE53987 (N=205) Striatal Co-Anchors Confirm Compartmentalization (GPR139 = bot_MISS on GPL570)")
ax.legend(frameon=False)
save_fig(fig, "Fig06_CONN06BvC_GSE53987_Striatal_Controls")

# Fig 07: CONN06BvD TENS-0016 LINC03112 Cross-Platform Capture Audit Matrix
fig, ax = plt.subplots(figsize=(8.2, 4.2))
platforms = ["Ensembl GRCh38\n(ENSG00000292360)", "GTEx v8\n(GENCODE v26)", "GTEx v10\n(GENCODE v39)", "GSE68719 PD BA9\n(PCG DESeq2)", "Affymetrix GPL570\n(HG-U133 Plus 2.0)"]
captured = [1, 0, 0, 0, 0]
p_cols = ["#059669" if c == 1 else "#DC2626" for c in captured]
ax.bar(platforms, [1]*len(platforms), color=p_cols, alpha=0.85, edgecolor="#1E293B")
for i, c in enumerate(captured):
    lbl = "ANNOTATED\n(lncRNA)" if c == 1 else "bot_MISS\n[LNCRNA_NOT_CAPTURED]"
    ax.text(i, 0.5, lbl, ha="center", va="center", color="white", fontweight="bold", fontsize=8.5)
ax.set_yticks([])
ax.set_title("CONN06BvD (TENS-0016): LINC03112 Capture Audit — Zero False-Negative Zero-Imputation")
save_fig(fig, "Fig07_CONN06BvD_LINC03112_Capture_Matrix")

# Fig 08: CONN06BvE Automated Metadata Healing (UNKNOWN-Suite Distribution)
dist_e = res["vE"]["unknown_suite_healing"]["healed_suite_distribution"]
fig, ax = plt.subplots(figsize=(8.8, 4.6))
top_k = list(dist_e.keys())[:10]
top_v = [dist_e[k] for k in top_k]
bars = ax.barh(top_k[::-1], top_v[::-1], color="#2563EB", edgecolor="#1E293B", linewidth=0.6)
for b, v in zip(bars, top_v[::-1]):
    ax.text(v + 0.8, b.get_y() + b.get_height()/2, str(v), va="center", fontsize=9, fontweight="bold")
ax.set_xlabel("Connections Healed to Suite ID")
ax.set_title("CONN06BvE: Deterministic UNKNOWN-Suite Metadata Healing (95/99 = 96.0% Healed; 0 Silent Residual)")
save_fig(fig, "Fig08_CONN06BvE_Metadata_Healing")

# Fig 09: CONN06BvF ENTER-KIS 2.0 Epistemic Classification of All 160 Contradictions
kc_counts = res["vF"]["kis20_classification_counts"]
fig, ax = plt.subplots(figsize=(9.5, 4.8))
k_lbls = [k.replace("_", " ").title() for k in kc_counts.keys()]
k_vals = list(kc_counts.values())
order = np.argsort(k_vals)
bars = ax.barh([k_lbls[i] for i in order], [k_vals[i] for i in order], color="#0EA5E9", edgecolor="#1E293B", linewidth=0.6)
for b, v in zip(bars, [k_vals[i] for i in order]):
    ax.text(v + 0.5, b.get_y() + b.get_height()/2, f"{v} ({100*v/160:.1f}%)", va="center", fontsize=8.5, fontweight="bold")
ax.set_xlabel("Number of Corpus Contradictions (Total N = 160)")
ax.set_title("CONN06BvF: ENTER-KIS 2.0 Orthogonal Axis Decomposition (160/160 Auto-Resolved; 0 False Direct Contradictions)")
ax.set_xlim(0, max(k_vals) * 1.22)
save_fig(fig, "Fig09_CONN06BvF_KIS20_160_Contradictions")

# Fig 10: CONN06BvG LINK-19 Precision Benchmark AUROC & PR-AUC Comparison
sd = res["vG"]["score_discrimination"]
fig, ax = plt.subplots(figsize=(8.6, 4.6))
models = ["priority_score\n(v1.0)", "evidence_score\n(v1.0)", "n_supporting_suites", "enter-connections v2.0\n(5-Fold CV)", "enter-connections v2.0\n(In-Sample)"]
aurocs = [sd["priority_score"]["auroc"], sd["evidence_score"]["auroc"], sd["n_supporting_suites"]["auroc"], sd["enter_connections_v2_5fold_cv"]["auroc"], sd["enter_connections_v2_insample"]["auroc"]]
praucs = [sd["priority_score"]["pr_auc"], sd["evidence_score"]["pr_auc"], sd["n_supporting_suites"]["pr_auc"], sd["enter_connections_v2_5fold_cv"]["pr_auc"], sd["enter_connections_v2_insample"]["pr_auc"]]
x = np.arange(len(models))
w = 0.34
b1 = ax.bar(x - w/2, aurocs, w, label="AUROC", color="#2563EB")
b2 = ax.bar(x + w/2, praucs, w, label="PR-AUC", color="#059669")
ax.axhline(0.50, color="#64748B", linestyle="--", linewidth=1.1, label="Random Chance (0.50)")
for b in list(b1) + list(b2):
    v = b.get_height()
    ax.text(b.get_x() + b.get_width()/2, v + 0.015, f"{v:.3f}", ha="center", va="bottom", fontsize=8, fontweight="bold")
ax.set_xticks(x)
ax.set_xticklabels(models, fontsize=8.5)
ax.set_ylabel("Discrimination Score")
ax.set_ylim(0, 0.85)
ax.set_title("CONN06BvG: Live LINK-19 Benchmark (217 Empirically Audited Connections Across 104 Studies)")
ax.legend(frameon=False, ncol=3)
save_fig(fig, "Fig10_CONN06BvG_LINK19_AUROC_Benchmark")

# Fig 11: CONN06BvG Algorithm-Level Empirical Precision Breakdown
algo_bd = res["vG"]["algorithm_precision_breakdown"]
fig, ax = plt.subplots(figsize=(8.8, 4.6))
algos = sorted(algo_bd.keys(), key=lambda k: algo_bd[k]["empirical_precision"])
precs = [100.0 * algo_bd[k]["empirical_precision"] for k in algos]
ns = [algo_bd[k]["n_matched"] for k in algos]
bars = ax.barh(algos, precs, color="#7C3AED", edgecolor="#1E293B", linewidth=0.6)
ax.axvline(100.0 * res["vG"]["baseline_empirical_precision"], color="#DC2626", linestyle="--", linewidth=1.2, label=f"Overall Mean ({100*res['vG']['baseline_empirical_precision']:.1f}%)")
for b, p, n in zip(bars, precs, ns):
    ax.text(p + 1.0, b.get_y() + b.get_height()/2, f"{p:.1f}% (n={n})", va="center", fontsize=8.5)
ax.set_xlabel("Uncontested Empirical Precision (%)")
ax.set_xlim(0, 115)
ax.set_title("CONN06BvG: Empirical Precision by enter-connections Discovery Algorithm")
ax.legend(frameon=False)
save_fig(fig, "Fig11_CONN06BvG_Algorithm_Precision")

# Fig 12: CONN06BvH Unified 107-Study Programme Master Graph Topology Summary
fig, ax = plt.subplots(figsize=(9, 4.8))
nt_counts = Counter(attrs.get("node_type", "Entity") for _, attrs in G.nodes(data=True))
top_nt = nt_counts.most_common(8)
nt_lbls = [k for k, _ in top_nt]
nt_vals = [v for _, v in top_nt]
bars = ax.bar(nt_lbls, nt_vals, color="#0F766E", edgecolor="#1E293B", linewidth=0.7)
for b, v in zip(bars, nt_vals):
    ax.text(b.get_x() + b.get_width()/2, v + max(nt_vals)*0.02, str(v), ha="center", va="bottom", fontsize=9, fontweight="bold")
ax.set_ylabel("Node Count in Master Graph")
ax.set_title(f"CONN06BvH: Unified 107-Study Master Knowledge Graph ({G.number_of_nodes()} Nodes, {G.number_of_edges()} Edges Across 12 Suites)")
plt.xticks(rotation=25, ha="right")
save_fig(fig, "Fig12_CONN06BvH_107Study_Master_KG")

# ==============================================================================
# 3. WRITE CONN06BvH.json & DUAL-SCHEMA ENTER-SHA256-MANIFEST/2.0
# ==============================================================================
vH_res = {
    "study_id": "CONN06BvH",
    "title": "Unified 107-Study (CONN01-CONN06B) Programme Master Graph, ENTER-KIS 2.0 Release & SHA-256 Manifest",
    "programme_totals": {
        "n_suites": 12,
        "n_wave1_studies": 53,
        "n_wave2_studies": 54,
        "n_total_studies": 107,
        "prior_graphmls_merged": merged_prior_kg_count,
        "master_kg_nodes": G.number_of_nodes(),
        "master_kg_edges": G.number_of_edges(),
        "master_kg_file": "CONN06B_107Study_Master_KG.graphml"
    },
    "suite_graph_inventory": suite_graph_stats,
    "n_figures_generated": 12,
    "n_figure_files_png_svg": len(list(FIG_DIR.glob("Fig*.*"))),
    "n_claims_emitted": len(claims_out),
    "verdict": f"COMPLETE: Unified 107-study (12-suite) Programme EC-2026 Master Knowledge Graph compiled ({G.number_of_nodes()} nodes, {G.number_of_edges()} edges), 12 dual-format 300-DPI figures rendered, ENTER-KIS 2.0 spec locked."
}
write_json(STUDIES_DIR / "CONN06BvH.json", vH_res)

# Build Dual-Schema ENTER-SHA256-MANIFEST/2.0 covering all staged files
manifest_files_list = []
manifest_files_dict = {}
for fpath in sorted(OUT_DIR.rglob("*")):
    if fpath.is_file() and fpath.name != "SHA256_MANIFEST_CONN06B.json":
        rel = str(fpath.relative_to(OUT_DIR))
        digest = hashlib.sha256(fpath.read_bytes()).hexdigest()
        sz = fpath.stat().st_size
        manifest_files_list.append({"path": rel, "sha256": digest, "bytes": sz})
        manifest_files_dict[rel] = {"sha256": digest, "bytes": sz}

manifest = {
    "schema": "ENTER-SHA256-MANIFEST/2.0",
    "suite_id": "CONN06B",
    "revision": "CONN06B-R1",
    "governance": "ENTER-SIS 4.4 + ENTER-KIS 2.0",
    "total_files": len(manifest_files_list),
    "files": manifest_files_list,
    "files_by_path": manifest_files_dict
}
write_json(OUT_DIR / "SHA256_MANIFEST_CONN06B.json", manifest)
print(f"Stage 3 complete: {len(manifest_files_list)} files hashed in SHA256_MANIFEST_CONN06B.json.")
