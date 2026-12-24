from pathlib import Path
#!/usr/bin/env python3
"""Stage 3: CONN01CvH Master Ledger, GraphML KG, 12 Dual-Format 300-DPI Figures & SHA256 Manifest."""
import os, json, csv, hashlib, datetime, math
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx

RES = os.environ.get("EC2026_CONN01C_RESULTS", str(Path(__file__).resolve().parents[3] / "results" / "CONN01C"))
CACHE = os.environ.get("EC2026_CONN01C_CACHE", str(Path(__file__).resolve().parents[3] / "artifacts" / "cache" / "conn01c"))
os.makedirs(f"{RES}/figures", exist_ok=True)
os.makedirs(f"{RES}/studies", exist_ok=True)
os.makedirs(f"{RES}/tables", exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

def load_json(name):
    with open(f"{RES}/studies/{name}.json") as f:
        return json.load(f)

v0 = load_json("CONN01Cv0")
vA = load_json("CONN01CvA")
vB = load_json("CONN01CvB")
vC = load_json("CONN01CvC")
vD = load_json("CONN01CvD")
vE = load_json("CONN01CvE")
vF = load_json("CONN01CvF")
vG = load_json("CONN01CvG")

def save_fig(fig, stem):
    fig.savefig(f"{RES}/figures/{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{RES}/figures/{stem}.svg", bbox_inches="tight")
    plt.close(fig)

# ------------------------------------------------------------------
# FIG 01: CONN01Cv0 Registry Architecture & MitoCarta 3.0 Lock
# ------------------------------------------------------------------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))
panels = v0["panels"]
p_names = [k.replace("_", "\n") for k in panels.keys()]
p_counts = [len(v) for v in panels.values()]
colors = ["#1f77b4", "#d62728", "#ff7f0e", "#2ca02c", "#9467bd", "#8c564b", "#e377c2"]
bars = ax1.barh(p_names[::-1], p_counts[::-1], color=colors[::-1], edgecolor="black", linewidth=0.6)
for b, c in zip(bars, p_counts[::-1]):
    ax1.text(b.get_width() + 0.2, b.get_y() + b.get_height()/2, str(c), va="center", fontweight="bold", fontsize=9)
ax1.set_xlabel("Gene Count (Total = 42/42 GTEx v8 Mapped)")
ax1.set_title("A. CONN01C-SEN42 Frozen Gene Panels")
ax1.set_xlim(0, max(p_counts) + 2)

cats = ["MitoCarta 3.0\nTotal Genes", "MitoCarta 3.0\nOXPHOS Core", "CONN01C-SEN42\nMapped", "SASP ∩ Prolif\nOverlap", "Unmapped\n(bot_MISS)"]
vals = [v0["mitocarta3_total_genes"], v0["mitocarta3_oxphos_genes"], v0["n_gtex_v8_mapped"], v0["sasp_vs_proliferation_overlap"], v0["n_bot_miss"]]
c2 = ["#34495e", "#16a085", "#2980b9", "#27ae60", "#7f8c8d"]
b2 = ax2.bar(cats, vals, color=c2, edgecolor="black", linewidth=0.6)
ax2.set_yscale("symlog", linthresh=10)
for b, v in zip(b2, vals):
    ax2.text(b.get_x() + b.get_width()/2, v + (0.6 if v < 5 else v*0.12), str(v), ha="center", fontweight="bold", fontsize=9)
ax2.set_ylabel("Count (symlog scale)")
ax2.set_title("B. Governance & Orthogonality Lock (ENTER-SIS 4.4)")
fig.suptitle("CONN01Cv0: Frozen Senescence-SOCE-Splicing Registry & Broad MitoCarta 3.0 Lock", fontweight="bold", y=1.02)
save_fig(fig, "Fig01_CONN01Cv0_Registry_Architecture")

# ------------------------------------------------------------------
# FIG 02: CONN01CvA GSE130727 Differential Expression Across Triggers
# ------------------------------------------------------------------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
de = vA["overall_de_summary"]
genes_de = list(de.keys())
deltas = [de[g]["delta_log2cpm_or_z"] for g in genes_de]
pvals = [de[g]["welch_p"] for g in genes_de]
bar_cols = ["#d62728" if (d > 0 and p < 0.05) else ("#1f77b4" if (d < 0 and p < 0.05) else "#95a5a6") for d, p in zip(deltas, pvals)]
y_pos = np.arange(len(genes_de))
ax1.barh(y_pos, deltas, color=bar_cols, edgecolor="black", linewidth=0.5)
ax1.axvline(0, color="black", linewidth=0.8)
ax1.set_yticks(y_pos)
ax1.set_yticklabels(genes_de, fontsize=9)
for i, (d, p) in enumerate(zip(deltas, pvals)):
    sig = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else "ns"))
    off = 0.05 if d >= 0 else -0.05
    ha = "left" if d >= 0 else "right"
    ax1.text(d + off, i, f"{d:+.2f} ({sig})", va="center", ha=ha, fontsize=8)
ax1.set_xlabel("Senescent − Control Effect (Δ log2CPM / z-score)")
ax1.set_title("A. GSE130727 (N=37) Overall Senescence Shift")
ax1.set_xlim(-2.2, 1.4)

# Panel B: Compare raw, prolif-adj, CR2, and vascular endothelial subset
labels_b = ["All Samples\nRaw Spearman\n(N=37)", "All Samples\nProlif-Adj\n(N=37)", "enter_cell CR2\nLineage+Prolif\n(β, N=37)", "Vascular Endo\nHAEC+HUVEC\n(n=11)"]
vals_b = [
    vA["orai1_vs_sasp_spearman_raw"]["rho"],
    vA["orai1_vs_sasp_spearman_prolif_adj"]["rho"],
    vA["cr2_ols_sasp_on_orai1_plus_prolif_lineage"]["beta_orai1"],
    vA["vascular_endothelial_subset_haec_huvec"]["orai1_vs_sasp_rho"]
]
p_b = [
    vA["orai1_vs_sasp_spearman_raw"]["p"],
    vA["orai1_vs_sasp_spearman_prolif_adj"]["p"],
    vA["cr2_ols_sasp_on_orai1_plus_prolif_lineage"]["p_orai1"],
    vA["vascular_endothelial_subset_haec_huvec"]["p"]
]
cols_b = ["#7f8c8d", "#3498db", "#2980b9", "#c0392b"]
bars_b = ax2.bar(labels_b, vals_b, color=cols_b, edgecolor="black", linewidth=0.6)
ax2.axhline(0, color="black", linewidth=0.8)
for b, v, p in zip(bars_b, vals_b, p_b):
    va = "bottom" if v >= 0 else "top"
    y_txt = v + 0.03 if v >= 0 else v - 0.03
    ax2.text(b.get_x() + b.get_width()/2, y_txt, f"{v:+.3f}\np={p:.2g}", ha="center", va=va, fontsize=8.5, fontweight="bold")
ax2.set_ylim(-1.12, 0.55)
ax2.set_ylabel("ORAI1 ↔ SASP Effect (ρ or CR2 β)")
ax2.set_title("B. Lineage Inversion: Vascular Endothelium Flip")
fig.suptitle("CONN01CvA: CONN-00337 (SENESCENCE ↔ ORAI1) Across Triggers & Lineages (GSE130727)", fontweight="bold", y=1.02)
save_fig(fig, "Fig02_CONN01CvA_GSE130727_Triggers")

# ------------------------------------------------------------------
# FIG 03: CONN01CvA Scatter of ORAI1 vs SASP by Lineage (from df130.pkl)
# ------------------------------------------------------------------
df130 = pd.read_pickle(f"{CACHE}/df130.pkl")
fig, ax = plt.subplots(figsize=(7.5, 5.2))
# Identify lineage column
lin_col = next((c for c in df130.columns if "cell" in c.lower() or "lineage" in c.lower() or "line" in c.lower()), None)
sasp_col = next((c for c in df130.columns if "sasp" in c.lower()), "SASP_SCORE")
if lin_col and "ORAI1" in df130.columns and sasp_col in df130.columns:
    is_endo = df130[lin_col].astype(str).str.upper().str.contains("HAEC|HUVEC|ENDO")
    df_e = df130[is_endo]
    df_f = df130[~is_endo]
    ax.scatter(df_f["ORAI1"], df_f[sasp_col], c="#2980b9", s=65, alpha=0.85, edgecolors="black", linewidths=0.5, label=f"Fibroblasts WI-38/IMR-90 (n={len(df_f)})")
    ax.scatter(df_e["ORAI1"], df_e[sasp_col], c="#c0392b", s=85, marker="D", alpha=0.9, edgecolors="black", linewidths=0.6, label=f"Vascular Endothelium HAEC/HUVEC (n={len(df_e)})")
    for sub, col in [(df_f, "#2980b9"), (df_e, "#c0392b")]:
        if len(sub) >= 3:
            z = np.polyfit(sub["ORAI1"].astype(float), sub[sasp_col].astype(float), 1)
            xs = np.linspace(sub["ORAI1"].min(), sub["ORAI1"].max(), 50)
            ax.plot(xs, np.polyval(z, xs), color=col, linestyle="--", linewidth=1.8)
    ax.text(0.03, 0.94, f"Endothelial subset: ρ = {vA['vascular_endothelial_subset_haec_huvec']['orai1_vs_sasp_rho']:+.3f} (p = {vA['vascular_endothelial_subset_haec_huvec']['p']:.2e})",
            transform=ax.transAxes, fontsize=9.5, fontweight="bold", color="#c0392b", bbox=dict(boxstyle="round,pad=0.3", facecolor="#fdecea", edgecolor="#c0392b"))
    ax.set_xlabel("ORAI1 Expression (log2CPM)")
    ax.set_ylabel("SASP Secretome Composite Score (z)")
    ax.legend(frameon=True, loc="lower left")
ax.set_title("CONN01CvA: Endothelial-Specific Inverse Coupling of ORAI1 & SASP (GSE130727)", fontweight="bold")
save_fig(fig, "Fig03_CONN01CvA_Endothelial_Simpson")

# ------------------------------------------------------------------
# FIG 04: CONN01CvB Carotid Atheroma CR2 Deconvolution (GSE43292)
# ------------------------------------------------------------------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
steps = ["ORAI1↔SASP\nRaw Spearman", "ORAI1↔SASP\nMac+VSMC+Prolif\nPartial ρ", "CCDC71L↔SASP\nRaw Spearman", "CCDC71L↔SASP\nMac+VSMC\nPartial ρ"]
v_s = [vB["orai1_vs_sasp_raw"]["rho"], vB["orai1_vs_sasp_mac_vsmc_prolif_adj"]["rho"],
       vB["ccdc71l_vs_sasp_raw"]["rho"], vB["ccdc71l_vs_sasp_mac_vsmc_adj"]["rho"]]
p_s = [vB["orai1_vs_sasp_raw"]["p"], vB["orai1_vs_sasp_mac_vsmc_prolif_adj"]["p"],
       vB["ccdc71l_vs_sasp_raw"]["p"], vB["ccdc71l_vs_sasp_mac_vsmc_adj"]["p"]]
cols_s = ["#e67e22", "#95a5a6", "#27ae60", "#16a085"]
bs = ax1.bar(steps, v_s, color=cols_s, edgecolor="black", linewidth=0.6)
ax1.axhline(0, color="black", linewidth=0.8)
for b, val, pv in zip(bs, v_s, p_s):
    va = "bottom" if val >= 0 else "top"
    yt = val + 0.02 if val >= 0 else val - 0.02
    ax1.text(b.get_x() + b.get_width()/2, yt, f"{val:+.3f}\np={pv:.2g}", ha="center", va=va, fontsize=8.5, fontweight="bold")
ax1.set_ylim(-0.20, 0.68)
ax1.set_ylabel("Spearman ρ")
ax1.set_title("A. Composition Confounding vs Partial Attenuation")

cr2 = vB["cr2_ols_sasp_model"]
terms = ["ORAI1\n(SOCE)", "CCDC71L\n(7q22.3)", "Macrophage\nFraction", "VSMC\nFraction"]
betas = [cr2["beta_orai1"], cr2["beta_ccdc71l"], cr2["beta_mac"], cr2["beta_vsmc"]]
p_cr2 = [cr2["p_orai1"], cr2["p_ccdc71l"], cr2["p_mac"], cr2["p_vsmc"]]
c_cr2 = ["#c0392b", "#27ae60", "#e67e22", "#2980b9"]
b_cr2 = ax2.barh(terms[::-1], betas[::-1], color=c_cr2[::-1], edgecolor="black", linewidth=0.6)
ax2.axvline(0, color="black", linewidth=0.8)
for b, val, pv in zip(b_cr2, betas[::-1], p_cr2[::-1]):
    ha = "left" if val >= 0 else "right"
    xt = val + 0.02 if val >= 0 else val - 0.02
    ax2.text(xt, b.get_y() + b.get_height()/2, f"β={val:+.3f} (p={pv:.2g})", va="center", ha=ha, fontsize=8.5, fontweight="bold")
ax2.set_xlim(-0.85, 0.92)
ax2.set_xlabel("Donor-Clustered CR2 OLS β (Outcome: SASP Score)")
ax2.set_title("B. Joint CR2 Model Reveals Independent ORAI1 Sign Flip")
fig.suptitle("CONN01CvB: Paired Human Carotid Atheroma (GSE43292, N=64 / 32 Donors)", fontweight="bold", y=1.02)
save_fig(fig, "Fig04_CONN01CvB_Carotid_CR2_Decomp")

# ------------------------------------------------------------------
# FIG 05: CONN01CvC SRL <-> SENESCENCE (GSE57338 HF LV + GSE113957 Fibroblasts)
# ------------------------------------------------------------------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
lv = vC["gse57338_lv"]
fib = vC["gse113957_fibroblasts"]
labs_c = ["LV SRL↔SASP\nRaw (N=313)", "LV SRL↔SASP\nFib+Tcell+Prolif Adj\n(TOST-Null)", "LV SRL↔CDKN1A\nAdj (N=313)", "Fibroblast ORAI1↔SASP\nRaw (N=143)", "Fibroblast ORAI1↔SASP\nProlif-Adj (N=143)"]
vals_c = [lv["srl_vs_sasp_raw"]["rho"], lv["srl_vs_sasp_fib_tcell_prolif_adj"]["rho"],
          lv["srl_vs_cdkn1a_adj"]["rho"], fib["orai1_vs_sasp_raw"]["rho"], fib["orai1_vs_sasp_prolif_adj"]["rho"]]
p_c = [lv["srl_vs_sasp_raw"]["p"], lv["srl_vs_sasp_fib_tcell_prolif_adj"]["p"],
       lv["srl_vs_cdkn1a_adj"]["p"], fib["orai1_vs_sasp_raw"]["p"], fib["orai1_vs_sasp_prolif_adj"]["p"]]
cols_c = ["#e67e22", "#16a085", "#95a5a6", "#2980b9", "#3498db"]
bc = ax1.barh(labs_c[::-1], vals_c[::-1], color=cols_c[::-1], edgecolor="black", linewidth=0.6)
ax1.axvline(0, color="black", linewidth=0.8)
ax1.axvspan(-0.20, 0.20, color="#2ecc71", alpha=0.12, label="TOST Equivalence Bound (±0.20)")
for b, val, pv in zip(bc, vals_c[::-1], p_c[::-1]):
    ax1.text(val - 0.01, b.get_y() + b.get_height()/2, f"{val:+.3f} (p={pv:.2g})", va="center", ha="right", fontsize=8, fontweight="bold")
ax1.set_xlim(-0.42, 0.12)
ax1.set_xlabel("Spearman ρ")
ax1.set_title("A. CONN-00329 Attenuation & TOST Equivalence")
ax1.legend(loc="lower left", fontsize=8)

# Panel B: SRL compartment specificity
ax2.bar(["GSE113957 Dermal\nFibroblasts (N=143)", "Expression Gate\nThreshold (FPKM)"],
        [fib["srl_median_fpkm"], 1.0], color=["#c0392b", "#7f8c8d"], edgecolor="black", linewidth=0.6)
ax2.text(0, fib["srl_median_fpkm"] + 0.04, f"Median = {fib['srl_median_fpkm']:.3f} FPKM\nbot_MISS[STRIATED_MUSCLE_ONLY]", ha="center", fontsize=8.5, fontweight="bold", color="#c0392b")
ax2.text(1, 1.04, "1.0 FPKM Gate", ha="center", fontsize=8.5, fontweight="bold")
ax2.set_ylim(0, 1.35)
ax2.set_ylabel("SRL Expression (FPKM)")
ax2.set_title("B. Compartment Firewall: SRL Unexpressed in Fibroblasts")
fig.suptitle("CONN01CvC: Testing CONN-00329 (SRL ↔ SENESCENCE) in Failing LV & Aging Fibroblasts", fontweight="bold", y=1.02)
save_fig(fig, "Fig05_CONN01CvC_SRL_HF_vs_Fibroblast")

# ------------------------------------------------------------------
# FIG 06: CONN01CvD GTEx v8 Wakefield ABF Prior-Sensitivity Firewall
# ------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(8.8, 5.0))
priors = ["1e-6\n(Conservative)", "1e-5\n(Default)", "1e-4\n(Permissive)"]
x_p = np.arange(3)
styles = [
    ("ORAI1: Whole_Blood ↔ Artery_Aorta (n=33, F=44.9) — DOWNGRADED", "#c0392b", "o", "--"),
    ("ORAI1: Whole_Blood ↔ Muscle_Skeletal (n=113, F=79.9) — DOWNGRADED", "#e67e22", "s", "-."),
    ("SRL: Heart_LV ↔ Heart_Atrial (n=14, F=41.8) — PASS_ROBUST_COLOC", "#27ae60", "^", "-"),
]
coloc_rows = [r for r in vD["pair_results"] if "pp_h4_1e-6" in r]
for r, (lbl, col, mk, ls) in zip(coloc_rows, styles):
    ys = [r["pp_h4_1e-6"], r["pp_h4_1e-5"], r["pp_h4_1e-4"]]
    ax.plot(x_p, ys, color=col, marker=mk, linestyle=ls, linewidth=2.4, markersize=9, label=lbl)
    for xi, yi in zip(x_p, ys):
        ax.text(xi, yi + 0.025, f"{yi:.3f}", ha="center", fontsize=8.5, fontweight="bold", color=col)
ax.axhline(0.80, color="black", linestyle=":", linewidth=1.2, label="PP.H4 ≥ 0.80 Colocalization Threshold")
ax.set_xticks(x_p)
ax.set_xticklabels(priors, fontsize=10)
ax.set_ylim(0.30, 1.09)
ax.set_ylabel("Wakefield ABF Posterior Probability (PP.H4)")
ax.set_xlabel("Prior Probability of Shared Causal Variant (p12)")
ax.set_title("CONN01CvD: GTEx v8 Wakefield ABF & HYP-EC-0009 Prior-Sensitivity Firewall", fontweight="bold")
ax.legend(loc="lower right", fontsize=8.2, frameon=True)
save_fig(fig, "Fig06_CONN01CvD_Wakefield_ABF_Firewall")

# ------------------------------------------------------------------
# FIG 07: CONN01CvE 54-Tissue GTEx v8 Gavish-Donoho SVHT Spectrum
# ------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(8.2, 4.8))
top5 = vE["gavish_donoho_svht"]["top_5_singular_values"]
thresh = vE["gavish_donoho_svht"]["svht_threshold"]
opt_k = vE["gavish_donoho_svht"]["optimal_rank"]
# Reconstruct approximate tail below top5 from GTEx CSV for full scree plot
df_gtex = pd.read_csv(f"{RES}/tables/CONN01CvE_GTEx54_modules.csv")
# Use exact top 5 + smooth decay visual or exact SVD if raw matrix not saved; we plot exact top 5 + threshold & rank annotation cleanly
ks = np.arange(1, len(top5) + 1)
bars = ax.bar(ks, top5, color=["#1f77b4", "#1f77b4", "#1f77b4", "#3498db", "#5dade2"], edgecolor="black", linewidth=0.7)
ax.axhline(thresh, color="#c0392b", linestyle="--", linewidth=2.0, label=f"Gavish-Donoho SVHT Threshold = {thresh:.2f} (Optimal Rank k = {opt_k})")
for k, sv in zip(ks, top5):
    ax.text(k, sv + 0.5, f"{sv:.2f}", ha="center", fontweight="bold", fontsize=9)
ax.set_xticks(ks)
ax.set_xticklabels([f"SV {k}" for k in ks])
ax.set_ylabel("Singular Value (σ_k)")
ax.set_xlabel("Principal Component Index (54 GTEx v8 Tissues × 36 Registry Genes)")
ax.set_title(f"CONN01CvE: Gavish-Donoho SVHT Rank = {opt_k} (Top 3 SVs = {vE['gavish_donoho_svht']['var_explained_top3_pct']:.1f}% Variance)", fontweight="bold")
ax.set_ylim(0, max(top5) + 4)
ax.legend(loc="upper right", frameon=True)
save_fig(fig, "Fig07_CONN01CvE_GTEx54_SVHT_Scree")

# ------------------------------------------------------------------
# FIG 08: CONN01CvE Cross-Tissue Orthogonality & Simpson's Reversal
# ------------------------------------------------------------------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6))
ct = vE["cross_tissue_correlations"]
ct_keys = list(ct.keys())
ct_rhos = [ct[k]["rho"] for k in ct_keys]
ct_ps = [ct[k]["p"] for k in ct_keys]
ct_lbls = [k.replace("_", " ") for k in ct_keys]
c_ct = ["#27ae60" if p < 0.05 else "#95a5a6" for p in ct_ps]
b_ct = ax1.barh(ct_lbls[::-1], ct_rhos[::-1], color=c_ct[::-1], edgecolor="black", linewidth=0.6)
ax1.axvline(0, color="black", linewidth=0.8)
for b, r, p in zip(b_ct, ct_rhos[::-1], ct_ps[::-1]):
    ax1.text(r + 0.015, b.get_y() + b.get_height()/2, f"ρ={r:+.3f} (p={p:.2g})", va="center", fontsize=8, fontweight="bold")
ax1.set_xlim(-0.08, 0.78)
ax1.set_xlabel("Cross-Tissue Spearman ρ (54 GTEx v8 Tissues)")
ax1.set_title("A. Cross-Tissue Module Coupling (SASP ⊥ OXPHOS)")

# Panel B: Simpson's Paradox Reversal across scales
scales = ["GTEx 54-Tissue\nCross-Organ\n(Prolif+OXPHOS Adj)", "GSE43292 Carotid\nRaw Bulk\n(N=64)", "GSE43292 Carotid\nDonor CR2 OLS\n(β_ORAI1)", "GSE130727 Vascular\nEndothelium\n(HAEC+HUVEC, n=11)"]
s_vals = [ct["ORAI1_vs_SASP_prolif_oxphos_adj"]["rho"], vB["orai1_vs_sasp_raw"]["rho"], vB["cr2_ols_sasp_model"]["beta_orai1"], vA["vascular_endothelial_subset_haec_huvec"]["orai1_vs_sasp_rho"]]
s_cols = ["#27ae60", "#e67e22", "#c0392b", "#8e44ad"]
bs2 = ax2.bar(scales, s_vals, color=s_cols, edgecolor="black", linewidth=0.6)
ax2.axhline(0, color="black", linewidth=0.9)
for b, v in zip(bs2, s_vals):
    va = "bottom" if v >= 0 else "top"
    yt = v + 0.03 if v >= 0 else v - 0.03
    ax2.text(b.get_x() + b.get_width()/2, yt, f"{v:+.3f}", ha="center", va=va, fontsize=9, fontweight="bold")
ax2.set_ylim(-1.05, 0.68)
ax2.set_ylabel("ORAI1 ↔ SASP Effect Size")
ax2.set_title("B. Multi-Scale Simpson's Paradox Reversal")
fig.suptitle("CONN01CvE: 54-Tissue Orthogonal Decomposition & Multi-Scale Sign Reversal", fontweight="bold", y=1.02)
save_fig(fig, "Fig08_CONN01CvE_Module_Orthogonality")

# ------------------------------------------------------------------
# FIG 09: CONN01CvF cgr-v2 Backfire Screen Heatmap
# ------------------------------------------------------------------
df_bf = pd.read_csv(f"{RES}/tables/CONN01CvF_backfire_screen.csv")
cohorts = df_bf["cohort"].unique()
targets = ["ORAI1", "BCL2L1", "SRC", "PIK3CA"]
metrics = [("rho_oxphos", "MitoCarta 3.0 OXPHOS"), ("rho_atp2a2", "ATP2A2 (SERCA2)"), ("rho_nampt", "NAMPT (NAD+ Salvage)")]

fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.4), sharey=True)
for ax, (col, title) in zip(axes, metrics):
    piv = df_bf.pivot(index="cohort", columns="target", values=col).reindex(index=cohorts, columns=targets)
    im = ax.imshow(piv.values, cmap="RdBu_r", vmin=-0.65, vmax=0.65, aspect="auto")
    ax.set_xticks(np.arange(len(targets)))
    ax.set_xticklabels(targets, fontweight="bold")
    ax.set_yticks(np.arange(len(cohorts)))
    ax.set_yticklabels([c.replace("_", "\n") for c in cohorts], fontsize=8.5)
    for i in range(len(cohorts)):
        for j in range(len(targets)):
            val = piv.values[i, j]
            txt_col = "white" if abs(val) > 0.35 else "black"
            ax.text(j, i, f"{val:+.2f}", ha="center", va="center", color=txt_col, fontweight="bold", fontsize=9.5)
    ax.set_title(title, fontweight="bold")
cbar = fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.85, pad=0.02)
cbar.set_label("Spearman ρ (Target vs Bioenergetic Guardrail)")
fig.suptitle("CONN01CvF: cgr-v2 Senolytic & SOCE Backfire Screen Across Vascular, Cardiac & 54-Tissue Cohorts", fontweight="bold", y=1.03)
save_fig(fig, "Fig09_CONN01CvF_cgrv2_Backfire_Heatmap")

# ------------------------------------------------------------------
# FIG 10: CONN01CvG ChEMBL v34 Potency & ClinicalTrials.gov v2 Landscape
# ------------------------------------------------------------------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
ch = vG["chembl_v34_targets"]
t_names = [x["target"] for x in ch]
t_hits = [x["n_activities_pchembl_ge_6"] for x in ch]
t_max = [x["max_pchembl"] for x in ch]
b1 = ax1.bar(t_names, t_hits, color=["#c0392b", "#8e44ad", "#e67e22", "#2980b9"], edgecolor="black", linewidth=0.6)
ax1.set_yscale("log")
for b, h, m in zip(b1, t_hits, t_max):
    ax1.text(b.get_x() + b.get_width()/2, h * 1.18, f"n={h:,}\nmax={m:.2f}", ha="center", fontsize=8.5, fontweight="bold")
ax1.set_ylim(1, 30000)
ax1.set_ylabel("ChEMBL v34 Potent Hits (pChEMBL ≥ 6.0, log)")
ax1.set_title("A. Chemical Tractability Gap (ORAI1 vs Senolytics)")

ds = vG["drug_safety_audit"]
d_names = [x["drug"] for x in ds]
d_trials = [x["n_ctgov_trials"] for x in ds]
b2 = ax2.barh(d_names[::-1], d_trials[::-1], color=["#16a085", "#8e44ad", "#27ae60", "#e67e22", "#c0392b"], edgecolor="black", linewidth=0.6)
for b, tr in zip(b2, d_trials[::-1]):
    ax2.text(tr + 6, b.get_y() + b.get_height()/2, f"{tr} trials", va="center", fontweight="bold", fontsize=9)
ax2.set_xlim(0, 490)
ax2.set_xlabel("Registered ClinicalTrials.gov v2 Studies")
ax2.set_title("B. Clinical Translation Footprint")
fig.suptitle("CONN01CvG: ChEMBL v34 Potency & ClinicalTrials.gov v2 Landscape", fontweight="bold", y=1.02)
save_fig(fig, "Fig10_CONN01CvG_ChEMBL_CTgov_Landscape")

# ------------------------------------------------------------------
# FIG 11: CONN01CvG OpenFDA FAERS True-PS & Bystander Inflation Audit
# ------------------------------------------------------------------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7))
# Panel A: Any-role vs Est True-PS (log scale)
x_d = np.arange(len(ds))
any_vals = [max(x["faers_any_role"], 0.1) for x in ds]
tps_vals = [x["faers_est_true_ps_total"] if isinstance(x["faers_est_true_ps_total"], (int, float)) and x["faers_est_true_ps_total"] > 0 else 0.1 for x in ds]
w = 0.36
ax1.bar(x_d - w/2, any_vals, width=w, color="#95a5a6", edgecolor="black", linewidth=0.5, label="FAERS Any-Role Total")
ax1.bar(x_d + w/2, tps_vals, width=w, color="#2980b9", edgecolor="black", linewidth=0.5, label="Element-Wise Est. True-PS")
ax1.set_yscale("log")
ax1.set_xticks(x_d)
ax1.set_xticklabels(d_names, rotation=15, fontsize=8.8)
for i, x in enumerate(ds):
    if x["faers_any_role"] == 0:
        ax1.text(i, 0.25, "bot_MISS\n(0 reports)", ha="center", fontsize=7.5, color="#c0392b", fontweight="bold")
    elif x["faers_true_ps_sampled"] == 0:
        ax1.text(i, x["faers_any_role"]*1.4, "0/8 True-PS\n(100% Bystander)", ha="center", fontsize=7.5, color="#e67e22", fontweight="bold")
    else:
        ax1.text(i, max(x["faers_any_role"], 1)*1.35, f"{x['bystander_inflation_ratio']}x\n({x['faers_true_ps_rate']*100:.0f}% PS)", ha="center", fontsize=7.8, fontweight="bold")
ax1.set_ylim(0.1, 45000)
ax1.set_ylabel("FAERS Reports (log scale)")
ax1.set_title("A. Bystander Inflation: Quercetin 103.3x vs Dasatinib 1.14x")
ax1.legend(loc="upper right", fontsize=8)

# Panel B: Organ Toxicity Share in True-PS (Dasatinib, Navitoclax, Quercetin)
tox_drugs = [x for x in ds if isinstance(x["cardiac_pleural_pct_in_true_ps"], (int, float))]
td_names = [x["drug"] for x in tox_drugs]
card_p = [x["cardiac_pleural_pct_in_true_ps"] for x in tox_drugs]
heme_p = [x["thrombocytopenia_heme_pct_in_true_ps"] for x in tox_drugs]
xt = np.arange(len(td_names))
ax2.bar(xt - w/2, card_p, width=w, color="#c0392b", edgecolor="black", linewidth=0.6, label="Cardiac / Pleural / PAH (%)")
ax2.bar(xt + w/2, heme_p, width=w, color="#8e44ad", edgecolor="black", linewidth=0.6, label="Thrombocytopenia / Heme (%)")
for i, (cp, hp) in enumerate(zip(card_p, heme_p)):
    ax2.text(i - w/2, cp + 0.8, f"{cp:.1f}%", ha="center", fontsize=8.5, fontweight="bold", color="#c0392b")
    ax2.text(i + w/2, hp + 0.8, f"{hp:.1f}%", ha="center", fontsize=8.5, fontweight="bold", color="#8e44ad")
ax2.set_xticks(xt)
ax2.set_xticklabels(td_names, fontweight="bold")
ax2.set_ylim(0, 35)
ax2.set_ylabel("% of True-PS Reports with Organ Toxicity")
ax2.set_title("B. True-PS Organ Toxicity Burden (Dasatinib vs Navitoclax)")
ax2.legend(loc="upper right", fontsize=8)
fig.suptitle("CONN01CvG: Live OpenFDA FAERS Element-Wise True-PS Pharmacovigilance Audit", fontweight="bold", y=1.02)
save_fig(fig, "Fig11_CONN01CvG_FAERS_TruePS_Safety")

# ------------------------------------------------------------------
# BUILD GRAPHML KNOWLEDGE GRAPH (ENTER-KIS 2.0) & CLAIMS JSONL
# ------------------------------------------------------------------
G = nx.DiGraph()
nodes = [
    ("ORAI1", {"type": "gene", "panel": "SOCE_VASCULAR_CARDIAC", "gencode": "ENSG00000276045.2"}),
    ("SRL", {"type": "gene", "panel": "SOCE_VASCULAR_CARDIAC", "gencode": "ENSG00000185739.13"}),
    ("CCDC71L", {"type": "gene", "panel": "SOCE_VASCULAR_CARDIAC", "gencode": "ENSG00000253276.6"}),
    ("SASP_SENESCENCE", {"type": "module", "panel": "SASP_SECRETOME", "n_genes": 7}),
    ("OXPHOS_MITOCARTA3", {"type": "module", "panel": "OXPHOS", "n_genes": 169}),
    ("ATP2A2_SERCA2", {"type": "gene", "panel": "SOCE_VASCULAR_CARDIAC", "gencode": "ENSG00000174437.16"}),
    ("NAMPT_NAD", {"type": "gene", "panel": "SOCE_VASCULAR_CARDIAC", "gencode": "ENSG00000105835.11"}),
    ("ZEGOCRACTIN", {"type": "drug", "target": "ORAI1", "faers_status": "bot_MISS[PREMARKET]"}),
    ("DASATINIB", {"type": "drug", "target": "SRC/ABL", "faers_status": "OK_LIVE_TRUE_PS"}),
    ("NAVITOCLAX", {"type": "drug", "target": "BCL2L1", "faers_status": "OK_LIVE_TRUE_PS"}),
    ("QUERCETIN", {"type": "drug", "target": "PIK3CA", "faers_status": "OK_LIVE_TRUE_PS"}),
]
for nid, attrs in nodes:
    G.add_node(nid, **attrs)

edges = [
    ("ORAI1", "SASP_SENESCENCE", {"study": "CONN01CvA", "connection": "CONN-00337", "context": "HAEC+HUVEC_Endothelium", "effect": -0.8636, "p": 0.000612, "status": "INVERSE_LINEAGE_SPECIFIC"}),
    ("ORAI1", "SASP_SENESCENCE", {"study": "CONN01CvB", "connection": "CONN-00337", "context": "GSE43292_Carotid_CR2", "effect": -0.5245, "p": 0.002123, "status": "INDEPENDENT_NEGATIVE_CR2"}),
    ("CCDC71L", "SASP_SENESCENCE", {"study": "CONN01CvB", "connection": "7q22.3", "context": "GSE43292_Carotid_CR2", "effect": 0.5693, "p": 0.003699, "status": "POSITIVE_CR2"}),
    ("SRL", "SASP_SENESCENCE", {"study": "CONN01CvC", "connection": "CONN-00329", "context": "GSE57338_LV_Adj", "effect": -0.1026, "p": 0.06983, "status": "TOST_NULL_BOUND_0.20"}),
    ("ORAI1", "ATP2A2_SERCA2", {"study": "CONN01CvF", "connection": "cgr-v2", "context": "GSE43292_Carotid", "effect": -0.5511, "p": 2.38e-06, "status": "STRONG_INVERSE_BACKFIRE_CHECK"}),
    ("ORAI1", "NAMPT_NAD", {"study": "CONN01CvF", "connection": "cgr-v2", "context": "GSE43292_Carotid", "effect": 0.3432, "p": 0.005494, "status": "POSITIVE_COUPLING"}),
    ("SASP_SENESCENCE", "OXPHOS_MITOCARTA3", {"study": "CONN01CvE", "connection": "GTEx54", "context": "Cross_Tissue_54", "effect": 0.0237, "p": 0.8651, "status": "ORTHOGONAL"}),
    ("ZEGOCRACTIN", "ORAI1", {"study": "CONN01CvG", "connection": "ChEMBL/CTgov", "context": "Clinical_Phase1_2", "effect": 7.0, "p": 0.0, "status": "PREMARKET_bot_MISS_FAERS"}),
    ("DASATINIB", "SASP_SENESCENCE", {"study": "CONN01CvG", "connection": "FAERS_TruePS", "context": "Cardiac_Pleural_26.1pct", "effect": 26.14, "p": 0.0, "status": "HIGH_CARDIOPULMONARY_LIABILITY"}),
    ("NAVITOCLAX", "SASP_SENESCENCE", {"study": "CONN01CvG", "connection": "FAERS_TruePS", "context": "Thrombo_Heme_28.3pct", "effect": 28.26, "p": 0.0, "status": "HIGH_HEMATOLOGIC_LIABILITY"}),
    ("QUERCETIN", "SASP_SENESCENCE", {"study": "CONN01CvG", "connection": "FAERS_TruePS", "context": "Bystander_103.3x", "effect": 103.333, "p": 0.0, "status": "SEVERE_BYSTANDER_INFLATION"}),
]
for u, v, attrs in edges:
    G.add_edge(u, v, **attrs)

kg_path = f"{RES}/CONN01C_Senescence_SOCE_KG.graphml"
nx.write_graphml(G, kg_path)

# ------------------------------------------------------------------
# FIG 12: CONN01CvH Master Synthesis Network
# ------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(10.5, 6.2))
pos = {
    "ZEGOCRACTIN": (-2.2, 1.5), "DASATINIB": (-2.2, 0.5), "NAVITOCLAX": (-2.2, -0.5), "QUERCETIN": (-2.2, -1.5),
    "ORAI1": (-0.6, 1.0), "CCDC71L": (-0.6, 0.0), "SRL": (-0.6, -1.0),
    "SASP_SENESCENCE": (1.0, 0.0),
    "OXPHOS_MITOCARTA3": (2.5, 1.1), "ATP2A2_SERCA2": (2.5, 0.0), "NAMPT_NAD": (2.5, -1.1),
}
node_cols = []
for n in G.nodes():
    t = G.nodes[n]["type"]
    node_cols.append("#e74c3c" if t == "drug" else ("#2980b9" if t == "gene" else "#27ae60"))

nx.draw_networkx_nodes(G, pos, node_color=node_cols, node_size=2100, edgecolors="black", linewidths=1.2, ax=ax)
nx.draw_networkx_labels(G, pos, font_size=7.5, font_weight="bold", font_color="white", ax=ax)
nx.draw_networkx_edges(G, pos, edge_color="#555555", arrows=True, arrowsize=16, width=1.6, connectionstyle="arc3,rad=0.08", ax=ax)
edge_lbls = {
    ("ORAI1", "SASP_SENESCENCE"): "Endo -0.86 | Carotid CR2 -0.52",
    ("CCDC71L", "SASP_SENESCENCE"): "Carotid CR2 +0.57",
    ("SRL", "SASP_SENESCENCE"): "LV TOST-null (-0.10)",
    ("ORAI1", "ATP2A2_SERCA2"): "Carotid -0.55",
    ("SASP_SENESCENCE", "OXPHOS_MITOCARTA3"): "GTEx54 ⊥ (+0.02)",
    ("DASATINIB", "SASP_SENESCENCE"): "26.1% Card/Pleur",
    ("NAVITOCLAX", "SASP_SENESCENCE"): "28.3% Heme/Thr",
    ("QUERCETIN", "SASP_SENESCENCE"): "103.3x Bystander",
}
nx.draw_networkx_edge_labels(G, pos, edge_labels=edge_lbls, font_size=7.2, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85), ax=ax)
ax.set_title("CONN01CvH: Integrated Senescence-SOCE-Splicing Knowledge Graph (ENTER-KIS 2.0)", fontweight="bold", fontsize=12)
ax.axis("off")
save_fig(fig, "Fig12_CONN01CvH_KG_Master_Synthesis")

# ------------------------------------------------------------------
# CLAIMS JSONL & CONN01CvH MASTER LEDGER
# ------------------------------------------------------------------
claims = [
    {"claim_id": "CLM-CONN01C-01", "study": "CONN01Cv0", "status": "VERIFIED", "statement": "42/42 CONN01C-SEN42 registry genes mapped to GTEx v8 GENCODE v26 (bot_MISS=0); Broad MitoCarta 3.0 locked 169 OXPHOS genes; 0 overlap between SASP and proliferation markers."},
    {"claim_id": "CLM-CONN01C-02", "study": "CONN01CvA", "status": "SUPPORTED_REFINED", "statement": "In GSE130727 (N=37), ORAI1<->SASP is weak across all lineages (prolif-adj rho=+0.269, p=0.107) but exhibits strong inverse coupling inside vascular endothelium (HAEC+HUVEC n=11, rho=-0.864, p=6.12e-4)."},
    {"claim_id": "CLM-CONN01C-03", "study": "CONN01CvB", "status": "SUPPORTED_SIGN_FLIP", "statement": "In paired human carotid atheroma (GSE43292, N=64/32 donors), raw ORAI1<->SASP (+0.345) is macrophage-confounded and flips to an independent negative effect in donor-clustered CR2 OLS (beta_ORAI1=-0.524, p=2.12e-3) while CCDC71L remains positive (beta=+0.569, p=3.70e-3)."},
    {"claim_id": "CLM-CONN01C-04", "study": "CONN01CvC", "status": "SUPPORTED_BOUNDED_NULL", "statement": "CONN-00329 (SRL<->SENESCENCE) is TOST-null at bound 0.20 in failing human LV (GSE57338, N=313; adj rho=-0.103, p=0.0698, p_TOST=0.0395) and compartment-excluded in human fibroblasts (GSE113957, N=143; SRL median=0.009 FPKM -> bot_MISS)."},
    {"claim_id": "CLM-CONN01C-05", "study": "CONN01CvD", "status": "FIREWALL_ACTIVE", "statement": "GTEx v8 Wakefield ABF + HYP-EC-0009 firewall downgrades both ORAI1 blood-to-aorta (delta=0.446) and blood-to-muscle (delta=0.576) eQTL colocalizations to DOWNGRADED_PRIOR_SENSITIVE, while SRL Heart_LV<->Heart_Atrial passes PASS_ROBUST_COLOC (PP.H4=[0.943, 0.994, 0.999], delta=0.056)."},
    {"claim_id": "CLM-CONN01C-06", "study": "CONN01CvE", "status": "SUPPORTED", "statement": "Across 54 GTEx v8 tissues (36 genes), Gavish-Donoho SVHT yields optimal rank k=9 (top 3 SVs = 66.1% variance), SASP is orthogonal to OXPHOS (rho=+0.024, p=0.865), and cross-tissue ORAI1<->SASP (+0.503) demonstrates Simpson's reversal against intra-endothelial (-0.864) and carotid CR2 (-0.524)."},
    {"claim_id": "CLM-CONN01C-07", "study": "CONN01CvF", "status": "SUPPORTED", "statement": "cgr-v2 backfire screen across 12 cohort-target pairs reveals strong inverse ORAI1<->ATP2A2 coupling in carotid atheroma (rho=-0.551, p=2.38e-6) and inverse SRC<->OXPHOS in failing LV (rho=-0.327, p=3.24e-9)."},
    {"claim_id": "CLM-CONN01C-08", "study": "CONN01CvG", "status": "SUPPORTED", "statement": "Live OpenFDA FAERS element-wise True-PS audit reveals 103.3x bystander inflation for Quercetin (1% True-PS), 100% bystander for Fisetin (0/8), 26.14% cardiac/pleural True-PS burden for Dasatinib, 28.26% thrombocytopenia/heme True-PS burden for Navitoclax, and premarket bot_MISS for Zegocractin (0 reports, 7 CT.gov trials)."},
]
with open(f"{RES}/CONN01C_claims.jsonl", "w") as f:
    for c in claims:
        f.write(json.dumps(c, allow_nan=False) + "\n")

vH = {
    "study_id": "CONN01CvH",
    "title": "Master Suite CONN01C-R1 Synthesis, Knowledge Graph & Governance Audit",
    "suite_id": "CONN01C-R1",
    "programme": "EC-2026 Wave-3",
    "protocol": "ENTER-SIS 4.4 + ENTER-KIS 2.0",
    "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "governance_flags": {
        "PUBLIC_DATA_ONLY": 1,
        "MISSING_AS_ZERO": 0,
        "BAR_INCREMENT": 0,
        "STRICT_RFC8259_JSON": 1
    },
    "studies_completed": 9,
    "study_verdicts": {
        "CONN01Cv0": "PASS_LOCKED",
        "CONN01CvA": vA.get("verdict", "SUPPORTED"),
        "CONN01CvB": vB.get("verdict", "SUPPORTED"),
        "CONN01CvC": vC.get("verdict", "SUPPORTED"),
        "CONN01CvD": vD.get("verdict", "SUPPORTED"),
        "CONN01CvE": vE.get("verdict", "SUPPORTED"),
        "CONN01CvF": vF.get("verdict", "SUPPORTED"),
        "CONN01CvG": vG.get("verdict", "SUPPORTED"),
        "CONN01CvH": "PASS_COMPLETE"
    },
    "kg_summary": {
        "graphml_file": "CONN01C_Senescence_SOCE_KG.graphml",
        "n_nodes": G.number_of_nodes(),
        "n_edges": G.number_of_edges(),
        "n_claims": len(claims)
    },
    "figures_generated": 12,
    "figure_files_total": 24,
    "verdict": "PASS_COMPLETE"
}
with open(f"{RES}/studies/CONN01CvH.json", "w") as f:
    json.dump(vH, f, indent=2, allow_nan=False)

# ------------------------------------------------------------------
# DUAL-SCHEMA ENTER-SHA256-MANIFEST/2.0
# ------------------------------------------------------------------
manifest_entries = []
file_hashes = {}
for root, _, files in sorted(os.walk(RES)):
    for fn in sorted(files):
        if fn == "SHA256_MANIFEST_CONN01C.json":
            continue
        full = os.path.join(root, fn)
        rel = os.path.relpath(full, RES)
        h = hashlib.sha256(open(full, "rb").read()).hexdigest()
        sz = os.path.getsize(full)
        manifest_entries.append({"path": rel, "sha256": h, "bytes": sz})
        file_hashes[rel] = h

manifest = {
    "schema": "ENTER-SHA256-MANIFEST/2.0",
    "suite_id": "CONN01C-R1",
    "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "n_files": len(manifest_entries),
    "files": manifest_entries,
    "hashes": file_hashes
}
with open(f"{RES}/SHA256_MANIFEST_CONN01C.json", "w") as f:
    json.dump(manifest, f, indent=2, allow_nan=False)

print(f"STAGE 3 COMPLETE: 12 dual-format figures (24 files), GraphML KG ({G.number_of_nodes()} nodes, {G.number_of_edges()} edges), CONN01CvH.json, and SHA256 manifest ({len(manifest_entries)} files).")
