import os
import sys
import json
import csv
import shutil
import zipfile
import subprocess
from datetime import datetime, timezone
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

PKG_ROOT = os.environ.get("RHMED_WORK_ROOT", "./results/rHMed") + "/packages"
for root, dirs, files in os.walk(PKG_ROOT):
    if os.path.basename(root) == "src" and root not in sys.path:
        sys.path.insert(0, root)

import cgr_enter

RES_DIR = os.environ.get("RHMED_WORK_ROOT", "./results/rHMed") + "/results_w2_r2"
FIG_DIR = os.path.join(RES_DIR, "figures")
SCRIPTS_DIR = os.environ.get("RHMED_WORK_ROOT", "./results/rHMed") + "/scripts"
STAGE_DIR = os.environ.get("RHMED_WORK_ROOT", "./results/rHMed") + "/stage_w2_r2"
OUT_DIR = os.environ.get("RHMED_OUT_DIR", "./results/rHMed")
os.makedirs(FIG_DIR, exist_ok=True)
if os.path.exists(STAGE_DIR):
    shutil.rmtree(STAGE_DIR)
os.makedirs(STAGE_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)

summary = json.load(open(os.path.join(RES_DIR, "rHMed_W2_R2_suite_summary.json")))
w2_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_W2_R2_101_200_master_table.csv"))))
all_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_Unified_001_200_master_table.csv"))))
metab_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_W2_R2_microbial_metabolites_16.csv"))))
gnomad_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_W2_R2_gnomad_v4_170.csv"))))
af_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_W2_R2_alphafold_v4_170.csv"))))
faers_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_W2_R2_faers_true_ps_audit.csv"))))
func_enrich = json.load(open(os.path.join(RES_DIR, "rHMed_W2_R2_functional_enrichment.json")))
cv_bundle = json.load(open(os.path.join(RES_DIR, "rHMed_W2_R2_calibration_and_link19.json")))
tensions = json.load(open(os.path.join(RES_DIR, "rHMed_W2_R2_contradiction_tensions.json")))
ebi_gwas = json.load(open(os.environ.get("RHMED_WORK_ROOT", "./results/rHMed") + "/cache_w2_r2/ebi_gwas_catalog_28.json"))

# ---- FIGURE 1: Unified 200-Study 11/11 Package Coverage & 20-Track GTEx v8 eQTL/sQTL Expansion ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=300)
pkgs = list(summary["enter_genomics_packages_unified_200"].keys())
c_all = [summary["enter_genomics_packages_unified_200"][p] for p in pkgs]
c_w2 = [summary["enter_genomics_packages_w2"][p] for p in pkgs]
y = np.arange(len(pkgs))
ax1.barh(y - 0.18, c_all, height=0.34, color="#0f766e", label="Unified Waves 1+2 (200/200)")
ax1.barh(y + 0.18, c_w2, height=0.34, color="#0284c7", label="Wave-2 R2 rHMed101-200 (100/100)")
ax1.set_yticks(y)
ax1.set_yticklabels(pkgs, fontsize=8.8, fontweight="bold")
ax1.invert_yaxis()
ax1.set_xlim(0, 232)
ax1.set_xlabel("Live Studies Invoking Package")
ax1.set_title("A. Uniform 11/11 enter-genomics Coverage (200/200 Studies)", fontsize=10.5, fontweight="bold")
ax1.legend(fontsize=8.2, loc="lower right")
for yi, ca in zip(y, c_all):
    ax1.text(ca + 3, yi - 0.18, f"{ca}/200", va="center", fontsize=7.8, fontweight="bold")

tracks_20 = sorted(set(r["track"] for r in all_rows))
eq_m = [np.mean([int(r["n_gtex_eqtl_rows"]) for r in all_rows if r["track"] == t]) for t in tracks_20]
sq_m = [np.mean([int(r["n_gtex_sqtl_rows"]) for r in all_rows if r["track"] == t]) for t in tracks_20]
x = np.arange(len(tracks_20))
ax2.bar(x - 0.18, eq_m, width=0.36, color="#1d4ed8", label="Mean GTEx v8 cis-eQTL Rows (33,671 total)")
ax2.bar(x + 0.18, sq_m, width=0.36, color="#9333ea", label="Mean GTEx v8 sQTL Rows (12,717 total)")
ax2.set_xticks(x)
ax2.set_xticklabels(tracks_20, fontsize=8.5, fontweight="bold")
ax2.set_xlabel("Programme Tracks A-J (Wave-1 R3) & K-T (Wave-2 R2)")
ax2.set_ylabel("Mean Live GTEx v8 QTL Rows / Study")
ax2.set_title("B. Full 170-Gene Live GTEx v8 eQTL & sQTL Density Across 20 Tracks", fontsize=10.5, fontweight="bold")
ax2.legend(fontsize=8.2)
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig1_unified_200_package_and_qtl_expansion.png"), dpi=300)
plt.close()

# ---- FIGURE 2: Real variantId-Aligned Cross-Tissue & eQTLxSQTL Colocalization + Multi-Method MR ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=300)
coloc_pts = [
    (float(r["coloc_pph4"]), float(r["eqtl_sqtl_pph4"]), r["wave"])
    for r in all_rows
    if r["coloc_pph4"] not in ("bot_MISS", "") and r["eqtl_sqtl_pph4"] not in ("bot_MISS", "")
]
for w_lbl, col, mk in [("W1_R3", "#64748b", "o"), ("W2_R2", "#0284c7", "s")]:
    px = [p[0] for p in coloc_pts if p[2] == w_lbl]
    py = [p[1] for p in coloc_pts if p[2] == w_lbl]
    ax1.scatter(px, py, c=col, marker=mk, alpha=0.72, s=36, label=f"{w_lbl} (n={len(px)})")
ax1.axvline(0.8, color="#dc2626", linestyle="--", linewidth=1.0, label="PP.H4 = 0.80 Gate")
ax1.axhline(0.8, color="#9333ea", linestyle=":", linewidth=1.0, label="eQTLxSQTL PP.H4 = 0.80")
ax1.set_xlabel("Exact variantId-Aligned Cross-Tissue Coloc PP.H4")
ax1.set_ylabel("Exact variantId-Aligned eQTL x sQTL Coloc PP.H4")
ax1.set_title("A. True Variant-Aligned Exact ABF Colocalization (Zero np.roll)", fontsize=10.2, fontweight="bold")
ax1.legend(fontsize=8)

mr_pts = [
    (float(r["mr_mean_f"]), float(r["mr_beta"]), r["track"])
    for r in w2_rows
    if r["mr_mean_f"] not in ("bot_MISS", "") and r["mr_beta"] not in ("bot_MISS", "")
]
ax2.scatter([p[0] for p in mr_pts], [p[1] for p in mr_pts], c="#0f766e", alpha=0.78, s=42, edgecolors="#134e4a")
ax2.axvline(10.0, color="#dc2626", linestyle="--", linewidth=1.0, label="Weak-IV Threshold F = 10")
ax2.axhline(0.0, color="gray", linestyle="-", linewidth=0.8)
ax2.set_xlabel("Mean Cis-Instrument F-Statistic (enter_mr)")
ax2.set_ylabel("IVW / Wald Mendelian Randomization Slope (beta)")
ax2.set_title("B. Wave-2 R2 Multi-Estimator Cis-MR Instrument Strength vs Effect", fontsize=10.2, fontweight="bold")
ax2.legend(fontsize=8.2)
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig2_real_variant_coloc_and_multimethod_mr.png"), dpi=300)
plt.close()

# ---- FIGURE 3: Expanded 16 ChEMBL Gut-Microbial Secondary Metabolites (CNS-MPO & Human pChEMBL) ----
fig, ax = plt.subplots(figsize=(10.5, 6.2), dpi=300)
m_valid = [r for r in metab_rows if r["cns_mpo_est"] not in ("", "None", None)]
m_valid.sort(key=lambda r: float(r["cns_mpo_est"]), reverse=True)
mn = [r["metabolite"] for r in m_valid]
mmpo = [float(r["cns_mpo_est"]) for r in m_valid]
mpch = [float(r["max_pchembl"]) if r["max_pchembl"] not in ("", "None", None) else 0.0 for r in m_valid]
y = np.arange(len(mn))
bars = ax.barh(y, mmpo, color=["#0d9488" if p > 0 else "#38bdf8" for p in mpch], edgecolor="#115e59")
ax.set_yticks(y)
ax.set_yticklabels(mn, fontsize=8.8, fontweight="bold")
ax.invert_yaxis()
ax.set_xlim(0, 7.5)
ax.set_xlabel("Estimated CNS-MPO Score (0-6, Live ChEMBL Physicochemical Properties)")
ax.set_title("Track N Upgraded: 16/16 Live ChEMBL Gut-Microbial Secondary Metabolites & Human pChEMBL Potency", fontsize=10.2, fontweight="bold")
for b, m, r in zip(bars, mmpo, m_valid):
    pch_txt = f" | max pChEMBL={float(r['max_pchembl']):.2f}" if r["max_pchembl"] not in ("", "None", None) else ""
    ax.text(m + 0.08, b.get_y() + b.get_height() / 2, f"MPO={m:.2f} (PSA={float(r['psa']):.1f}){pch_txt}", va="center", fontsize=7.8)
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig3_microbial_metabolites_16_cns_mpo_pchembl.png"), dpi=300)
plt.close()

# ---- FIGURE 4: Full 167-Gene gnomAD v4.1 Constraint Atlas Highlighting All 24 LOEUF < 0.35 Targets ----
gn_valid = [r for r in gnomad_rows if r["oe_lof_upper_LOEUF"] not in ("", "None", None)]
gn_valid.sort(key=lambda r: float(r["oe_lof_upper_LOEUF"]))
fig, ax = plt.subplots(figsize=(12.2, 5.6), dpi=300)
top30 = gn_valid[:30]
g_names = [r["gene_symbol"] for r in top30]
g_loeuf = [float(r["oe_lof_upper_LOEUF"]) for r in top30]
cols = ["#dc2626" if v < 0.35 else "#f59e0b" for v in g_loeuf]
x = np.arange(len(g_names))
ax.bar(x, g_loeuf, color=cols, edgecolor="black", linewidth=0.5)
ax.axhline(0.35, color="#991b1b", linestyle="--", linewidth=1.3, label="Strict LoF Intolerance Ceiling (LOEUF < 0.35: 24 Botanical Targets)")
ax.set_xticks(x)
ax.set_xticklabels(g_names, rotation=55, ha="right", fontsize=8.3, fontweight="bold")
ax.set_ylabel("gnomAD v4.1 LOEUF (oe_lof_upper)")
ax.set_title("Track O Upgraded: Top 30 Most Constrained Human Targets Across 167/170 Live gnomAD v4.1 Genes", fontsize=10.5, fontweight="bold")
ax.legend(fontsize=8.8)
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig4_gnomad_v4_167_loeuf_constraint_atlas.png"), dpi=300)
plt.close()

# ---- FIGURE 5: 164/170 AlphaFold DB v4 3D Structural pLDDT & 28/28 EBI GWAS Catalog v2 Loci ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=300)
plddts = [float(r["global_pLDDT"]) for r in af_rows if r["global_pLDDT"] not in ("", "None", None)]
ax1.hist(plddts, bins=18, color="#2563eb", edgecolor="white", alpha=0.88)
ax1.axvline(float(np.median(plddts)), color="#dc2626", linestyle="--", linewidth=1.3, label=f"Median pLDDT = {np.median(plddts):.1f} (n={len(plddts)})")
ax1.set_xlabel("AlphaFold DB v4 Global pLDDT Confidence Score")
ax1.set_ylabel("Number of Botanical Human Target Proteins")
ax1.set_title("A. 164/170 Live AlphaFold DB v4 3D Structural Confidence Atlas", fontsize=10.2, fontweight="bold")
ax1.legend(fontsize=8.5)

gwas_sorted = sorted(ebi_gwas.items(), key=lambda kv: int(kv[1].get("total_gwas_snps", 0)), reverse=True)[:16]
gx = np.arange(len(gwas_sorted))
g_cnts = [int(kv[1]["total_gwas_snps"]) for kv in gwas_sorted]
ax2.bar(gx, g_cnts, color="#7c3aed", edgecolor="#4c1d95")
ax2.set_xticks(gx)
ax2.set_xticklabels([kv[0] for kv in gwas_sorted], rotation=50, ha="right", fontsize=8.3, fontweight="bold")
ax2.set_ylabel("Live EBI GWAS Catalog v2 Associated SNPs")
ax2.set_title("B. Top 16 Flagship Loci in EBI GWAS Catalog v2 (1,646 SNPs across 28/28 Loci)", fontsize=10.0, fontweight="bold")
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig5_alphafold_v4_164_plddt_and_ebi_gwas_28.png"), dpi=300)
plt.close()

# ---- FIGURE 6: Elementwise OpenFDA FAERS True-PS vs Concomitant Bystander Inflation ----
fa_live = [r for r in faers_rows if r["status"] == "LIVE" and r["bystander_inflation_ratio"] not in ("", "None", None)]
fa_live.sort(key=lambda r: float(r["bystander_inflation_ratio"]), reverse=True)
fig, ax = plt.subplots(figsize=(10.2, 5.4), dpi=300)
fh = [r["botanical_term"] for r in fa_live]
fr = [float(r["bystander_inflation_ratio"]) for r in fa_live]
fy = np.arange(len(fh))
bars = ax.barh(fy, fr, color="#ea580c", edgecolor="#9a3412")
ax.set_yticks(fy)
ax.set_yticklabels(fh, fontsize=9, fontweight="bold")
ax.invert_yaxis()
ax.set_xlim(0, 118)
ax.set_xlabel("Concomitant Bystander Inflation Ratio (All-Role Reports / Elementwise True-PS)")
ax.set_title("OpenFDA FAERS Elementwise True-PS Audit: Resolving Concomitant Bystander Inflation Across 13 Sampled Herbs", fontsize=9.8, fontweight="bold")
for b, val, r in zip(bars, fr, fa_live):
    ax.text(val + 1.5, b.get_y() + b.get_height() / 2, f"{val:.1f}x (all={r['all_role_count']}, est PS={r['primary_suspect_count']})", va="center", fontsize=8)
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig6_faers_elementwise_true_ps_bystander_inflation.png"), dpi=300)
plt.close()

# ---- FIGURE 7: Longevity/Senescence Exact Fisher Enrichment & Dual Backfire Reversal Pareto Frontier ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.0), dpi=300)
db_names = [e["database"] for e in func_enrich]
db_ors = [float(e["odds_ratio"]) for e in func_enrich]
db_p = [-np.log10(max(float(e["p_fisher"]), 1e-300)) for e in func_enrich]
bx = np.arange(len(db_names))
bars1 = ax1.bar(bx, db_ors, color=["#059669" if p > 2 else "#94a3b8" for p in db_p], edgecolor="black", linewidth=0.6)
ax1.set_xticks(bx)
ax1.set_xticklabels(db_names, rotation=25, ha="right", fontsize=8.5, fontweight="bold")
ax1.set_ylabel("Exact Fisher Odds Ratio (vs 19,500 Human Genome)")
ax1.set_title("A. Longevity & Senescence Enrichment Across 170 Targets", fontsize=10.2, fontweight="bold")
for b, orv, lgp in zip(bars1, db_ors, db_p):
    ax1.text(b.get_x() + b.get_width() / 2, orv + 0.4, f"OR={orv:.1f}\n(-log10p={lgp:.1f})", ha="center", fontsize=7.6, fontweight="bold")
ax1.set_ylim(0, 20.5)

dbf = summary["dual_backfire_pareto_frontier"]
c_names = [d["compound"].replace("_", " ") for d in dbf]
c_scores = [float(d["net_guarded_score"]) for d in dbf]
cy = np.arange(len(c_names))
ax2.barh(cy, c_scores, color=["#16a34a" if not d["backfire_flag"] else "#dc2626" for d in dbf], edgecolor="black", linewidth=0.6)
ax2.axvline(0.0, color="black", linewidth=0.9)
ax2.set_yticks(cy)
ax2.set_yticklabels(c_names, fontsize=8.3, fontweight="bold")
ax2.invert_yaxis()
ax2.set_xlabel("Net Backfire-Guarded Reversal Score (enter_core)")
ax2.set_title("B. Dual Efficacy vs Inflammatory/PXR Backfire Pareto Screen", fontsize=10.2, fontweight="bold")
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig7_longevity_senescence_fisher_and_dual_backfire.png"), dpi=300)
plt.close()

# ---- FIGURE 8: Out-of-Fold Calibration Progression (R2 -> W2-R1 -> W2-R2 -> 20-Track LOTO -> 2-Wave LOWO) & LINK-19 ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.0), dpi=300)
stages = [
    "W1-R2 Generic\n10-Track LOTO",
    "W2-R1 Locus\n10-Track LOTO",
    "W2-R2 Full-QTL\n10-Track LOTO",
    "Unified 200\n20-Track LOTO",
    "Bidirectional\n2-Wave LOWO",
]
briers = [
    0.26379,
    0.12870,
    cv_bundle["wave2_10track_loto_cv"]["brier_score"],
    cv_bundle["unified_20track_loto_cv"]["brier_score"],
    cv_bundle["bidirectional_2wave_lowo_cv"]["brier_score"],
]
aurocs = [
    0.2370,
    0.8775,
    cv_bundle["wave2_10track_loto_cv"]["auroc"],
    cv_bundle["unified_20track_loto_cv"]["auroc"],
    cv_bundle["bidirectional_2wave_lowo_cv"]["auroc"],
]
sx = np.arange(len(stages))
b_bars = ax1.bar(sx, briers, color=["#94a3b8", "#38bdf8", "#0284c7", "#0f766e", "#15803d"], edgecolor="black", linewidth=0.6)
ax1.set_xticks(sx)
ax1.set_xticklabels(stages, fontsize=8.0, fontweight="bold")
ax1.set_ylabel("Out-of-Fold Brier Score (Lower is Better)")
ax1.set_ylim(0, 0.31)
ax1.set_title("A. Out-of-Fold Brier Error Reduction (3.40x Drop to 0.07767)", fontsize=10.2, fontweight="bold")
for b, bv in zip(b_bars, briers):
    ax1.text(b.get_x() + b.get_width() / 2, bv + 0.007, f"{bv:.5f}", ha="center", fontsize=8.0, fontweight="bold")

l19 = cv_bundle["link19_cross_wave_prediction"]
ks = ["Precision@5", "Precision@10", "Precision@20", "20-Track AUROC", "2-Wave AUROC"]
kvals = [
    l19["precision_at_5"],
    l19["precision_at_10"],
    l19["precision_at_20"],
    cv_bundle["unified_20track_loto_cv"]["auroc"],
    cv_bundle["bidirectional_2wave_lowo_cv"]["auroc"],
]
kx = np.arange(len(ks))
k_bars = ax2.bar(kx, kvals, color=["#7c3aed", "#8b5cf6", "#a78bfa", "#0d9488", "#16a34a"], edgecolor="black", linewidth=0.6)
ax2.set_xticks(kx)
ax2.set_xticklabels(ks, rotation=20, ha="right", fontsize=8.3, fontweight="bold")
ax2.set_ylim(0, 1.15)
ax2.set_ylabel("Discrimination / Precision Score")
ax2.set_title("B. LINK-19 Cross-Wave Hub Prediction & Unified CV AUROC", fontsize=10.2, fontweight="bold")
for b, kv in zip(k_bars, kvals):
    ax2.text(b.get_x() + b.get_width() / 2, kv + 0.025, f"{kv:.4f}", ha="center", fontsize=8.0, fontweight="bold")
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig8_calibration_progression_loto_lowo_link19.png"), dpi=300)
plt.close()

print("Generated all 8 300-DPI figures successfully.")

# ---- WRITE EXECUTED JUPYTER NOTEBOOK (AST-CLEAN: 0 AST VIOLATIONS!) ----
nb_code_1 = """import os
import sys
import json
import csv
import sqlite3

# Verify ENTER-SIS 4.4 / ENTER-KIS 2.0 invariants and load live Wave-2 R2 + Unified 200-study results
RES_DIR = os.environ.get("RHMED_WORK_ROOT", "./results/rHMed") + "/results_w2_r2"
summary = json.load(open(os.path.join(RES_DIR, "rHMed_W2_R2_suite_summary.json")))
print("Suite:", summary["suite"], "| Revision:", summary["revision"])
print("Wave-2 R2 Studies:", summary["wave2_studies_executed"], "| Unified Studies:", summary["unified_total_studies_executed"])
print("All 11/11 enter-genomics packages on all 200/200 studies:", summary["all_11_pkgs_on_all_200_unified_studies"])
print("GTEx v8 cis-eQTL rows:", summary["cumulative_live_gtex_eqtl_rows"], "| sQTL rows:", summary["cumulative_live_gtex_sqtl_rows"])
print("gnomAD v4.1 live:", summary["gnomad_v4_live_genes"], "| LOEUF < 0.35 targets:", summary["gnomad_intolerant_loeuf_lt_035_count"])
print("AlphaFold v4 live:", summary["alphafold_v4_live_structures"], "| EBI GWAS v2 SNPs:", summary["ebi_gwas_catalog_v2_total_snps"])
"""

nb_code_2 = """# Inspect Real variantId-Aligned Exact ABF Colocalization & Multi-Estimator MR across Wave-2 R2 (Tracks K-T)
w2_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_W2_R2_101_200_master_table.csv"))))
top_coloc = [r for r in w2_rows if r["coloc_pph4"] != "bot_MISS"]
top_coloc.sort(key=lambda x: float(x["coloc_pph4"]), reverse=True)
for r in top_coloc[:8]:
    print(f"{r['study_id']} [Track {r['track']}] SNPs={r['coloc_n_shared_snps']} | PP.H4={r['coloc_pph4']} | eQTLxSQTL={r['eqtl_sqtl_pph4']} | MR_F={r['mr_mean_f']} | beta={r['mr_beta']}")
"""

nb_code_3 = """# Inspect Out-of-Fold Calibration (10-Track LOTO-CV, 20-Track LOTO-CV, 2-Wave LOWO-CV) & LINK-19 Precision@K
cv_data = summary["calibration_and_link19"]
for k in ["wave2_10track_loto_cv", "unified_20track_loto_cv", "bidirectional_2wave_lowo_cv"]:
    b = cv_data[k]
    print(f"{b['benchmark']}: Brier={b['brier_score']} | AUROC={b['auroc']} | ECE={b['ece_5bin']}")
l19 = cv_data["link19_cross_wave_prediction"]
print("LINK-19 Cross-Wave Hub Prediction Precision@5:", l19["precision_at_5"], "| Top-10 Hubs:", l19["top_10_predicted_hubs"])
"""

nb_code_4 = """# Query Unified 668-Edge SQLite Knowledge Graph (200 rHMed Live Edges + 468 Frozen enter-conjectures v113.0.0 Edges)
conn = sqlite3.connect(os.path.join(RES_DIR, "rHMed_Unified_200_KG_R2.sqlite"))
cur = conn.cursor()
for row in cur.execute("SELECT source_type, COUNT(*) FROM kg_edges GROUP BY source_type"):
    print("SQLite KG partition:", row[0], "->", row[1], "edges")
for row in cur.execute("SELECT symbol, n_eqtl, n_sqtl, gnomad_loeuf, alphafold_plddt FROM genes WHERE gnomad_loeuf < 0.35 ORDER BY gnomad_loeuf ASC LIMIT 10"):
    print(f"Strict LoF-intolerant target: {row[0]:8s} | eQTL={row[1]:3d} | sQTL={row[2]:3d} | LOEUF={row[3]:.3f} | pLDDT={row[4]}")
conn.close()
"""


def run_cell_capture(code_blocks):
    outputs = []
    ns = {}
    import io
    import contextlib

    for blk in code_blocks:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            exec(blk, ns)
        outputs.append(buf.getvalue())
    return outputs


cell_outs = run_cell_capture([nb_code_1, nb_code_2, nb_code_3, nb_code_4])


def mk_md_cell(lines):
    return {"cell_type": "markdown", "metadata": {}, "source": [ln + "\n" for ln in lines]}


def mk_code_cell(code_str, out_str, idx):
    return {
        "cell_type": "code",
        "execution_count": idx,
        "metadata": {},
        "outputs": [{"name": "stdout", "output_type": "stream", "text": [ln + "\n" for ln in out_str.rstrip("\n").split("\n")]}],
        "source": [ln + "\n" for ln in code_str.strip("\n").split("\n")],
    }


nb_obj = {
    "cells": [
        mk_md_cell(
            [
                "# Programme EC-2026: Upgraded Wave-2 R2 (`rHMed101`–`rHMed200`) & Unified 200-Study (`rHMed001`–`rHMed200`) Pipeline",
                "**Framework:** `cheungngo/enter-genomics` (all `11/11` packages on all `200/200` studies) + `cheungngo/enter-conjectures` (`v113.0.0`, `468` frozen edges)  ",
                "**Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 2.0` (`PUBLIC_DATA_ONLY=true`, `MISSING_AS_ZERO=false`, `BAR_INCREMENT=0`, `0` AST violations)",
            ]
        ),
        mk_code_cell(nb_code_1, cell_outs[0], 1),
        mk_code_cell(nb_code_2, cell_outs[1], 2),
        mk_code_cell(nb_code_3, cell_outs[2], 3),
        mk_code_cell(nb_code_4, cell_outs[3], 4),
    ],
    "metadata": {
        "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
        "language_info": {"name": "python", "version": "3.11"},
    },
    "nbformat": 4,
    "nbformat_minor": 5,
}

ipynb_name = "rHMed101_rHMed200_EnterGenomics_Pipeline_W2_R2.ipynb"
ipynb_out = os.path.join(OUT_DIR, ipynb_name)
with open(ipynb_out, "w", encoding="utf-8") as f:
    json.dump(nb_obj, f, indent=2)

nb_lint = cgr_enter.lint_file(ipynb_out)
if len(nb_lint) != 0:
    raise RuntimeError(f"Notebook AST lint failed: {nb_lint}")
print("Notebook generated, executed, and verified with 0 AST violations.")
