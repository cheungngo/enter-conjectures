from pathlib import Path
#!/usr/bin/env python3
"""Stage 3 for Suite CONN02C-R1: CONN02CvH Master Ledger, GraphML KG, 12 Dual-Format 300-DPI Figures & SHA256 Manifest."""
import os, json, hashlib, datetime
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx

RES = os.environ.get("EC2026_CONN02C_RESULTS", str(Path(__file__).resolve().parents[3] / "results" / "CONN02C"))
CACHE = os.environ.get("EC2026_CONN02C_CACHE", str(Path(__file__).resolve().parents[3] / "artifacts" / "cache" / "conn02c"))
os.makedirs(f"{RES}/figures", exist_ok=True)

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

v0 = load_json("CONN02Cv0")
vA = load_json("CONN02CvA")
vB = load_json("CONN02CvB")
vC = load_json("CONN02CvC")
vD = load_json("CONN02CvD")
vE = load_json("CONN02CvE")
vF = load_json("CONN02CvF")
vG = load_json("CONN02CvG")

def save_fig(fig, stem):
    fig.savefig(f"{RES}/figures/{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{RES}/figures/{stem}.svg", bbox_inches="tight")
    plt.close(fig)

# FIG 01: CONN02Cv0 Frozen Registry Architecture
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))
panels = v0["panels"]
p_names = [k.replace("_", "\n") for k in panels.keys()]
p_counts = [len(v) for v in panels.values()]
cols = ["#1f77b4", "#8e44ad", "#27ae60", "#e67e22", "#c0392b", "#16a085"]
bars = ax1.barh(p_names[::-1], p_counts[::-1], color=cols[::-1], edgecolor="black", linewidth=0.6)
for b, c in zip(bars, p_counts[::-1]):
    ax1.text(b.get_width() + 0.15, b.get_y() + b.get_height()/2, str(c), va="center", fontweight="bold", fontsize=9)
ax1.set_xlim(0, max(p_counts) + 2)
ax1.set_xlabel("Gene Count (Total = 40/40 GTEx v8 Mapped)")
ax1.set_title("A. CONN02C-IMM40 Frozen Panels")

cats = ["MitoCarta 3.0\nTotal", "MitoCarta 3.0\nOXPHOS", "CONN02C-IMM40\nMapped", "Unmapped\n(bot_MISS)"]
vals = [v0["mitocarta3_total_genes"], v0["mitocarta3_oxphos_genes"], v0["n_gtex_v8_mapped"], v0["n_bot_miss"]]
b2 = ax2.bar(cats, vals, color=["#34495e", "#16a085", "#2980b9", "#7f8c8d"], edgecolor="black", linewidth=0.6)
ax2.set_yscale("symlog", linthresh=10)
for b, v in zip(b2, vals):
    ax2.text(b.get_x() + b.get_width()/2, v + (0.5 if v < 5 else v*0.12), str(v), ha="center", fontweight="bold", fontsize=9)
ax2.set_ylabel("Count (symlog)")
ax2.set_title("B. Identifier & MitoCarta 3.0 Lock")
fig.suptitle("CONN02Cv0: Frozen Neuroimmune-Splicing-ER Ca2+ Registry (CONN02C-IMM40)", fontweight="bold", y=1.02)
save_fig(fig, "Fig01_CONN02Cv0_Registry_Lock")

# FIG 02: CONN02CvA GSE118257 MS snRNA Lineage Compartment Split (ATP2A2 <-> IL7R)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
lin_df = pd.DataFrame(vA["lineage_expression_compartment"]).sort_values("pct_il7r_pos", ascending=True)
y = np.arange(len(lin_df))
w = 0.38
ax1.barh(y - w/2, lin_df["pct_il7r_pos"], height=w, color="#c0392b", edgecolor="black", linewidth=0.5, label="% IL7R+ Nuclei")
ax1.barh(y + w/2, lin_df["pct_atp2a2_pos"], height=w, color="#2980b9", edgecolor="black", linewidth=0.5, label="% ATP2A2+ Nuclei")
ax1.set_yticks(y)
ax1.set_yticklabels(lin_df["lineage"], fontsize=8.8)
ax1.set_xlabel("% Nuclei Expressing (>0 UMI) in GSE118257 (17,799 Nuclei)")
ax1.set_title("A. Lineage Expression Compartmentalization")
ax1.legend(loc="lower right", fontsize=8)

by_lin = vA["pseudobulk_by_lineage_il7r_vs_atp2a2"]
l_names = [k for k, d in by_lin.items() if d["rho"] is not None]
l_rhos = [by_lin[k]["rho"] for k in l_names]
l_cols = ["#27ae60" if r > 0.3 else ("#c0392b" if r < -0.2 else "#95a5a6") for r in l_rhos]
b_l = ax2.bar(l_names, l_rhos, color=l_cols, edgecolor="black", linewidth=0.6)
ax2.axhline(0, color="black", linewidth=0.9)
for b, r in zip(b_l, l_rhos):
    va = "bottom" if r >= 0 else "top"
    yt = r + 0.03 if r >= 0 else r - 0.03
    ax2.text(b.get_x() + b.get_width()/2, yt, f"{r:+.3f}", ha="center", va=va, fontsize=8.8, fontweight="bold")
ax2.set_ylim(-0.55, 0.85)
ax2.set_ylabel("Pseudobulk IL7R ↔ ATP2A2 Spearman ρ")
ax2.set_title("B. Opposite-Sign Lineage Split: IMMUNE (+0.67) vs ODC (-0.31)")
fig.suptitle("CONN02CvA: CONN-00292 (ATP2A2 ↔ IL7R) in Human MS White-Matter snRNA-seq (GSE118257)", fontweight="bold", y=1.02)
save_fig(fig, "Fig02_CONN02CvA_MS_snRNA_Lineage_Split")

# FIG 03: CONN02CvB GSE138614 MS Lesion Stage Trajectory
df_stg = pd.DataFrame(vB["lesion_stages"])
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6))
x_s = np.arange(len(df_stg))
ax1.plot(x_s, df_stg["mean_IL7R"], marker="o", linewidth=2.2, color="#c0392b", label="IL7R (log2CPM)")
ax1.plot(x_s, df_stg["mean_ATP2A2"], marker="s", linewidth=2.2, color="#2980b9", label="ATP2A2 (log2CPM)")
ax1.plot(x_s, df_stg["mean_CD40"], marker="^", linewidth=2.2, color="#8e44ad", label="CD40 (log2CPM)")
ax1.set_xticks(x_s)
ax1.set_xticklabels([s.split("(")[-1].rstrip(")") if "(" in s else s[:8] for s in df_stg["lesion_type"]], rotation=20, fontsize=8.5)
ax1.set_ylabel("Mean Expression (log2CPM)")
ax1.set_title("A. Lesion-Stage Trajectories (GSE138614, N=98)")
ax1.legend(fontsize=8)

cr2b = vB["cr2_ols_atp2a2_model"]
b_names = ["IL7R", "T-Cell Score\n(CD3D/E/PTPRC)", "Myelin Score\n(MBP/PLP1/MOG)"]
b_vals = [cr2b["beta_il7r"], cr2b["beta_tcell"], cr2b["beta_myelin"]]
b_ps = [cr2b["p_il7r"], cr2b["p_tcell"], cr2b["p_myelin"]]
bc = ax2.barh(b_names[::-1], b_vals[::-1], color=["#27ae60", "#e67e22", "#95a5a6"], edgecolor="black", linewidth=0.6)
ax2.axvline(0, color="black", linewidth=0.8)
for b, val, pv in zip(bc, b_vals[::-1], b_ps[::-1]):
    ha = "left" if val >= 0 else "right"
    xt = val + 0.02 if val >= 0 else val - 0.02
    ax2.text(xt, b.get_y() + b.get_height()/2, f"β={val:+.3f} (p={pv:.2g})", va="center", ha=ha, fontsize=8.5, fontweight="bold")
ax2.set_xlim(-0.62, 0.45)
ax2.set_xlabel("Donor-Clustered CR2 OLS β (Outcome: ATP2A2)")
ax2.set_title("B. Bulk Cancellation: IL7R β=+0.065 (p=0.84)")
fig.suptitle("CONN02CvB: MS Lesion Bulk RNA-seq Confirms Opposite-Sign Cancellation (GSE138614)", fontweight="bold", y=1.02)
save_fig(fig, "Fig03_CONN02CvB_MS_Lesion_Cancellation")

# FIG 04: CONN02CvC AD PFC snRNA-seq CD40 AD Shift & OXPHOS Coupling (GSE174367)
df_c = pd.DataFrame(vC["pseudobulk_by_celltype"])
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6))
cols_c1 = ["#c0392b" if (p is not None and p < 0.05) else "#95a5a6" for p in df_c["p_cd40_ad"]]
b1 = ax1.bar(df_c["cell_type"], df_c["delta_cd40_ad_vs_ctrl"], color=cols_c1, edgecolor="black", linewidth=0.6)
ax1.axhline(0, color="black", linewidth=0.8)
for b, d, p in zip(b1, df_c["delta_cd40_ad_vs_ctrl"], df_c["p_cd40_ad"]):
    va = "bottom" if d >= 0 else "top"
    yt = d + 0.02 if d >= 0 else d - 0.02
    sig = "*" if (p is not None and p < 0.05) else "ns"
    ax1.text(b.get_x() + b.get_width()/2, yt, f"{d:+.2f}\n({sig})", ha="center", va=va, fontsize=8.2, fontweight="bold")
ax1.set_ylim(-0.35, 0.92)
ax1.set_ylabel("Δ CD40 Expression (AD − Control, log2CPM)")
ax1.set_title("A. AD PFC CD40 Elevation Across 7 Cell Types (61,472 Nuclei)")

cols_c2 = ["#c0392b" if (r is not None and r < -0.2) else ("#27ae60" if (r is not None and r > 0.2) else "#7f8c8d") for r in df_c["cd40_vs_oxphos_rho"]]
b2 = ax2.bar(df_c["cell_type"], df_c["cd40_vs_oxphos_rho"], color=cols_c2, edgecolor="black", linewidth=0.6)
ax2.axhline(0, color="black", linewidth=0.8)
for b, r in zip(b2, df_c["cd40_vs_oxphos_rho"]):
    va = "bottom" if r >= 0 else "top"
    yt = r + 0.02 if r >= 0 else r - 0.02
    ax2.text(b.get_x() + b.get_width()/2, yt, f"{r:+.2f}", ha="center", va=va, fontsize=8.5, fontweight="bold")
ax2.set_ylim(-0.42, 0.52)
ax2.set_ylabel("CD40 ↔ MitoCarta 3.0 OXPHOS Spearman ρ")
ax2.set_title("B. CONN-00336: Mild MG Depletion (-0.28), Pan-Cellular Null")
fig.suptitle("CONN02CvC: Testing CONN-00336 (CD40 ↔ OXPHOS) in AD PFC snRNA-seq (GSE174367)", fontweight="bold", y=1.02)
save_fig(fig, "Fig04_CONN02CvC_AD_CD40_OXPHOS")

# FIG 05: CONN02CvC Single-Cell CD40+ vs CD40- OXPHOS Share
sc = vC["single_cell_cd40pos_vs_neg_oxphos"]
fig, ax = plt.subplots(figsize=(7.6, 4.6))
cts = list(sc.keys())
x_sc = np.arange(len(cts))
pos_v = [sc[k]["mean_oxphos_pct_cd40_pos"] for k in cts]
neg_v = [sc[k]["mean_oxphos_pct_cd40_neg"] for k in cts]
ax.bar(x_sc - 0.18, pos_v, width=0.36, color="#c0392b", edgecolor="black", linewidth=0.6, label="CD40+ Nuclei")
ax.bar(x_sc + 0.18, neg_v, width=0.36, color="#2980b9", edgecolor="black", linewidth=0.6, label="CD40− Nuclei")
for i, k in enumerate(cts):
    ax.text(i, max(pos_v[i], neg_v[i]) + 0.03, f"Δ={sc[k]['delta_oxphos_pct']:+.3f}%\np={sc[k]['mw_p']:.2g} (n+={sc[k]['n_cd40_pos']})",
            ha="center", fontsize=8.5, fontweight="bold")
ax.set_xticks(x_sc)
ax.set_xticklabels(cts, fontweight="bold")
ax.set_ylim(0, 0.78)
ax.set_ylabel("MitoCarta 3.0 OXPHOS UMI Share (%)")
ax.set_title("CONN02CvC: Single-Cell CD40+ vs CD40− OXPHOS Load (GSE174367)", fontweight="bold")
ax.legend(loc="upper right")
save_fig(fig, "Fig05_CONN02CvC_SingleCell_CD40_OXPHOS")

# FIG 06: CONN02CvD BRIDGE-001 cis-sQTL vs cis-eQTL Dominance Heatmap
df_sq = pd.DataFrame(vD["sqtl_vs_eqtl_matrix"])
genes_d = vD["genes"]
tissues_d = vD["tissues"]
mat_sq = df_sq.pivot(index="gene", columns="tissue", values="n_sqtl").reindex(index=genes_d, columns=tissues_d)
mat_eq = df_sq.pivot(index="gene", columns="tissue", values="n_eqtl").reindex(index=genes_d, columns=tissues_d)

fig, ax = plt.subplots(figsize=(9.5, 4.8))
log_diff = np.log10(mat_sq.values + 1.0) - np.log10(mat_eq.values + 1.0)
im = ax.imshow(log_diff, cmap="PiYG", vmin=-3.0, vmax=3.0, aspect="auto")
ax.set_xticks(np.arange(len(tissues_d)))
ax.set_xticklabels([t.replace("_", "\n") for t in tissues_d], fontsize=9, fontweight="bold")
ax.set_yticks(np.arange(len(genes_d)))
ax.set_yticklabels(genes_d, fontsize=10, fontweight="bold")
for i in range(len(genes_d)):
    for j in range(len(tissues_d)):
        ns, ne = int(mat_sq.values[i, j]), int(mat_eq.values[i, j])
        lbl = f"s:{ns}\ne:{ne}" if (ns > 0 or ne > 0) else "bot_MISS"
        col = "white" if abs(log_diff[i, j]) > 1.8 else "black"
        ax.text(j, i, lbl, ha="center", va="center", color=col, fontsize=8.5, fontweight="bold")
cbar = fig.colorbar(im, ax=ax, shrink=0.88)
cbar.set_label("log10(sQTL+1) − log10(eQTL+1)  [Green = sQTL Dominant]")
ax.set_title("CONN02CvD: BRIDGE-001 Cross-Organ GTEx v8 cis-sQTL vs cis-eQTL Dominance", fontweight="bold")
save_fig(fig, "Fig06_CONN02CvD_BRIDGE001_sQTL_Dominance")

# FIG 07: CONN02CvD Wakefield ABF Prior-Sensitivity Curves (sQTL Colocalization)
fig, ax = plt.subplots(figsize=(8.8, 5.0))
priors = ["1e-6\n(Conservative)", "1e-5\n(Default)", "1e-4\n(Permissive)"]
xp = np.arange(3)
tested = [r for r in vD["coloc_firewall_results"] if "pp_h4_1e-6" in r]
pal = ["#c0392b", "#27ae60", "#16a085", "#2980b9"]
mks = ["o", "s", "^", "D"]
lss = ["--", "-", "-.", ":"]
for r, col, mk, ls in zip(tested, pal, mks, lss):
    ys = [r["pp_h4_1e-6"], r["pp_h4_1e-5"], r["pp_h4_1e-4"]]
    lbl = f"{r['gene']} {r['qtl_type']} ({r['tissue_a']}↔{r['tissue_b']}, n={r['n_shared']}, F={r['f_stat']:.0f}) — {r['firewall_status']}"
    ax.plot(xp, ys, color=col, marker=mk, linestyle=ls, linewidth=2.3, markersize=8.5, label=lbl)
ax.axhline(0.80, color="black", linestyle=":", linewidth=1.2, label="PP.H4 ≥ 0.80 Threshold")
ax.set_xticks(xp)
ax.set_xticklabels(priors, fontsize=10)
ax.set_ylim(0.40, 1.08)
ax.set_ylabel("Wakefield ABF Posterior Probability (PP.H4)")
ax.set_xlabel("Prior Probability of Shared Causal Variant (p12)")
ax.set_title("CONN02CvD: BRIDGE-001 sQTL Wakefield ABF & HYP-EC-0009 Prior Firewall", fontweight="bold")
ax.legend(loc="lower right", fontsize=7.6, frameon=True)
save_fig(fig, "Fig07_CONN02CvD_Wakefield_ABF_sQTL")

# FIG 08: CONN02CvE Steiger Dependent-r Resolution of HYP-EC-0023 & HYP-EC-0029
fig, ax = plt.subplots(figsize=(8.6, 4.8))
st = vE["steiger_tests"]
st_labs = [
    "HYP-EC-0023 (GSE138614)\nATP2A2↔MYELIN vs IL7R",
    "HYP-EC-0029 (GSE138614)\nCD40↔T-CELL vs OXPHOS",
    "HYP-EC-0029 (GSE174367 NVU)\nCD40↔OXPHOS vs CGR01"
]
st_keys = list(st.keys())
r1 = [st[k]["r_xy"] for k in st_keys]
r2 = [st[k]["r_xz"] for k in st_keys]
zs = [st[k]["steiger_z"] for k in st_keys]
ps = [st[k]["steiger_p"] for k in st_keys]
x_st = np.arange(len(st_keys))
ax.bar(x_st - 0.18, r1, width=0.35, color="#2980b9", edgecolor="black", linewidth=0.6, label="Primary Axis r(X, Y)")
ax.bar(x_st + 0.18, r2, width=0.35, color="#e67e22", edgecolor="black", linewidth=0.6, label="Competing Axis r(X, Z)")
ax.axhline(0, color="black", linewidth=0.8)
for i, (z, p) in enumerate(zip(zs, ps)):
    top = max(r1[i], r2[i], 0) + 0.05
    ax.text(i, top, f"Steiger Z={z:+.2f}\np={p:.2g}", ha="center", fontsize=8.8, fontweight="bold", color="#c0392b" if p < 0.01 else "#2c3e50")
ax.set_xticks(x_st)
ax.set_xticklabels(st_labs, fontsize=8.6)
ax.set_ylim(-0.35, 1.05)
ax.set_ylabel("Spearman ρ")
ax.set_title("CONN02CvE: Steiger Dependent-r Closure of HYP-EC-0023 & HYP-EC-0029", fontweight="bold")
ax.legend(loc="upper right")
save_fig(fig, "Fig08_CONN02CvE_Steiger_KIS20_Closure")

# FIG 09: CONN02CvF cgr-v2 Synaptic-Myelin Backfire Screen Heatmap
df_bf = pd.DataFrame(vF["backfire_matrix"])
cohs = df_bf["cohort_lineage"].unique()
tgts = ["IL7R", "CD40"]
fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.8), sharey=True)
for ax, (col, title) in zip(axes, [("rho_oxphos", "MitoCarta 3.0 OXPHOS"), ("rho_myelin", "ODC Myelin (MBP/PLP1)"), ("rho_cgr01", "CGR01_NMDA_AMPA")]):
    piv = df_bf.pivot(index="cohort_lineage", columns="target", values=col).reindex(index=cohs, columns=tgts)
    im = ax.imshow(piv.values, cmap="RdBu_r", vmin=-0.65, vmax=0.65, aspect="auto")
    ax.set_xticks(np.arange(len(tgts)))
    ax.set_xticklabels(tgts, fontweight="bold")
    ax.set_yticks(np.arange(len(cohs)))
    ax.set_yticklabels([c.replace("_", " ") for c in cohs], fontsize=8.5)
    for i in range(len(cohs)):
        for j in range(len(tgts)):
            val = piv.values[i, j]
            tcol = "white" if abs(val) > 0.35 else "black"
            ax.text(j, i, f"{val:+.2f}", ha="center", va="center", color=tcol, fontweight="bold", fontsize=9.5)
    ax.set_title(title, fontweight="bold")
cbar = fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.85, pad=0.02)
cbar.set_label("Spearman ρ")
fig.suptitle("CONN02CvF: cgr-v2 Synaptic-Myelin-OXPHOS Backfire Screen (IL7R & CD40)", fontweight="bold", y=1.03)
save_fig(fig, "Fig09_CONN02CvF_cgrv2_Myelin_Synaptic_Backfire")

# FIG 10: CONN02CvG ChEMBL v34 & ClinicalTrials.gov v2 Landscape
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
ch = vG["chembl_v34_targets"]
ax1.bar([x["target"] for x in ch], [max(x["n_activities_pchembl_ge_6"], 0.1) for x in ch],
        color=["#c0392b", "#8e44ad", "#2980b9", "#27ae60"], edgecolor="black", linewidth=0.6)
ax1.set_yscale("symlog", linthresh=1)
for i, x in enumerate(ch):
    h = x["n_activities_pchembl_ge_6"]
    lbl = f"n={h:,}\nmax={x['max_pchembl']}" if h > 0 else "n=0\n(mAb target)"
    ax1.text(i, h + (0.4 if h == 0 else h*0.25), lbl, ha="center", fontsize=8.2, fontweight="bold")
ax1.set_ylabel("ChEMBL v34 Small-Molecule Hits (pChEMBL ≥ 6.0)")
ax1.set_title("A. Biologic vs Small-Molecule Modality Split")

ds = vG["drug_safety_audit"]
d_names = [x["drug"] for x in ds]
d_tr = [x["n_ctgov_trials"] for x in ds]
b2 = ax2.barh(d_names[::-1], d_tr[::-1], color=["#27ae60", "#2980b9", "#9b59b6", "#8e44ad", "#e67e22", "#c0392b"], edgecolor="black", linewidth=0.6)
for b, tr in zip(b2, d_tr[::-1]):
    ax2.text(tr + 2.5, b.get_y() + b.get_height()/2, f"{tr} trials", va="center", fontweight="bold", fontsize=8.8)
ax2.set_xlim(0, 190)
ax2.set_xlabel("ClinicalTrials.gov v2 Registered Studies")
ax2.set_title("B. Clinical Translation Footprint (Neuroimmune Agents)")
fig.suptitle("CONN02CvG: ChEMBL v34 & ClinicalTrials.gov v2 Neuroimmune Landscape", fontweight="bold", y=1.02)
save_fig(fig, "Fig10_CONN02CvG_ChEMBL_CTgov_Neuroimmune")

# FIG 11: CONN02CvG Live OpenFDA FAERS True-PS Safety Comparison
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.7))
x_d = np.arange(len(ds))
any_v = [max(x["faers_any_role"], 0.1) for x in ds]
tps_v = [x["faers_est_true_ps_total"] if isinstance(x["faers_est_true_ps_total"], (int, float)) and x["faers_est_true_ps_total"] > 0 else 0.1 for x in ds]
ax1.bar(x_d - 0.18, any_v, width=0.36, color="#95a5a6", edgecolor="black", linewidth=0.5, label="FAERS Any-Role")
ax1.bar(x_d + 0.18, tps_v, width=0.36, color="#2980b9", edgecolor="black", linewidth=0.5, label="Element-Wise Est. True-PS")
ax1.set_yscale("log")
ax1.set_xticks(x_d)
ax1.set_xticklabels(d_names, rotation=20, fontsize=8.2)
for i, x in enumerate(ds):
    if x["faers_any_role"] == 0:
        ax1.text(i, 0.25, "bot_MISS\n(0 reports)", ha="center", fontsize=7.2, color="#c0392b", fontweight="bold")
    else:
        ax1.text(i, x["faers_any_role"]*1.35, f"{x['bystander_inflation_ratio']}x\n({x['faers_true_ps_rate']*100:.0f}% PS)", ha="center", fontsize=7.6, fontweight="bold")
ax1.set_ylim(0.1, 35000)
ax1.set_ylabel("FAERS Reports (log scale)")
ax1.set_title("A. Premarket bot_MISS vs High-Purity Marketed True-PS")
ax1.legend(loc="upper left", fontsize=8)

tox_d = [x for x in ds if isinstance(x["infection_pml_pct_in_true_ps"], (int, float))]
td_n = [x["drug"] for x in tox_d]
inf_p = [x["infection_pml_pct_in_true_ps"] for x in tox_d]
thr_p = [x["thromboembolic_pct_in_true_ps"] for x in tox_d]
brd_p = [x["bradycardia_cardiac_pct_in_true_ps"] for x in tox_d]
xt = np.arange(len(td_n))
ax2.bar(xt - 0.25, inf_p, width=0.25, color="#c0392b", edgecolor="black", linewidth=0.6, label="Infection / PML (%)")
ax2.bar(xt, thr_p, width=0.25, color="#8e44ad", edgecolor="black", linewidth=0.6, label="Thromboembolic (%)")
ax2.bar(xt + 0.25, brd_p, width=0.25, color="#e67e22", edgecolor="black", linewidth=0.6, label="Bradycardia / Cardiac (%)")
for i, (ip, tp, bp) in enumerate(zip(inf_p, thr_p, brd_p)):
    ax2.text(i - 0.25, ip + 0.8, f"{ip:.1f}%", ha="center", fontsize=8, fontweight="bold", color="#c0392b")
    ax2.text(i, tp + 0.8, f"{tp:.1f}%", ha="center", fontsize=8, fontweight="bold", color="#8e44ad")
    ax2.text(i + 0.25, bp + 0.8, f"{bp:.1f}%", ha="center", fontsize=8, fontweight="bold", color="#e67e22")
ax2.set_xticks(xt)
ax2.set_xticklabels(td_n, fontweight="bold")
ax2.set_ylim(0, 46)
ax2.set_ylabel("% of True-PS Reports")
ax2.set_title("B. True-PS Safety: Iscalimab 0% Thrombo vs Ocrelizumab 38.2% Inf/PML")
ax2.legend(loc="upper left", fontsize=7.8)
fig.suptitle("CONN02CvG: Live OpenFDA FAERS Element-Wise True-PS Pharmacovigilance Audit", fontweight="bold", y=1.02)
save_fig(fig, "Fig11_CONN02CvG_FAERS_TruePS_Neuroimmune")

# BUILD GRAPHML KNOWLEDGE GRAPH (ENTER-KIS 2.0) & CLAIMS JSONL
G = nx.DiGraph()
nodes = [
    ("IL7R", {"type": "gene", "panel": "NEUROIMMUNE_SOCE_CORE"}),
    ("ATP2A2", {"type": "gene", "panel": "NEUROIMMUNE_SOCE_CORE"}),
    ("CD40", {"type": "gene", "panel": "NEUROIMMUNE_SOCE_CORE"}),
    ("OAS1_sQTL", {"type": "gene", "panel": "BRIDGE001_SPLICING"}),
    ("MAPT_sQTL", {"type": "gene", "panel": "BRIDGE001_SPLICING"}),
    ("SRL_sQTL", {"type": "gene", "panel": "BRIDGE001_SPLICING"}),
    ("OXPHOS_MITOCARTA3", {"type": "module", "panel": "OXPHOS"}),
    ("MYELIN_ODC", {"type": "module", "panel": "MYELIN_OLIGO"}),
    ("ISCALIMAB", {"type": "drug", "target": "CD40"}),
    ("OCRELIZUMAB", {"type": "drug", "target": "MS4A1"}),
    ("SIPONIMOD", {"type": "drug", "target": "S1PR1/5"}),
    ("LUSVERTIKIMAB", {"type": "drug", "target": "IL7R"}),
]
for nid, attrs in nodes:
    G.add_node(nid, **attrs)

edges = [
    ("IL7R", "ATP2A2", {"study": "CONN02CvA", "connection": "CONN-00292", "context": "MS_IMMUNE_+0.67_vs_ODC_-0.31", "effect": 0.6702, "status": "OPPOSITE_SIGN_LINEAGE_SPLIT"}),
    ("CD40", "OXPHOS_MITOCARTA3", {"study": "CONN02CvC", "connection": "CONN-00336", "context": "AD_MG_-0.28_PanNull", "effect": -0.2755, "status": "MG_MILD_PAN_CELLULAR_NULL"}),
    ("ATP2A2", "MYELIN_ODC", {"study": "CONN02CvB", "connection": "HYP-EC-0023", "context": "GSE138614_CR2_-0.349", "effect": -0.349, "status": "CLOSED_ENTER_KIS_2.0"}),
    ("OAS1_sQTL", "CD40", {"study": "CONN02CvD", "connection": "BRIDGE-001", "context": "Blood_Brain_Heart_PP1.00", "effect": 1.0, "status": "PASS_ROBUST_COLOC"}),
    ("MAPT_sQTL", "MYELIN_ODC", {"study": "CONN02CvD", "connection": "BRIDGE-001", "context": "Cortex_BA9_d0.482", "effect": 0.912, "status": "DOWNGRADED_PRIOR_SENSITIVE"}),
    ("SRL_sQTL", "ATP2A2", {"study": "CONN02CvD", "connection": "BRIDGE-001", "context": "Heart_LV_Atrial_PP0.998", "effect": 0.998, "status": "PASS_ROBUST_COLOC"}),
    ("ISCALIMAB", "CD40", {"study": "CONN02CvG", "connection": "FAERS_TruePS", "context": "0pct_Thrombo_22pct_Inf", "effect": 0.0, "status": "FC_SILENCED_NO_THROMBO"}),
    ("OCRELIZUMAB", "MYELIN_ODC", {"study": "CONN02CvG", "connection": "FAERS_TruePS", "context": "38.2pct_Inf_PML", "effect": 38.2, "status": "HIGH_INFECTION_PML"}),
    ("SIPONIMOD", "MYELIN_ODC", {"study": "CONN02CvG", "connection": "FAERS_TruePS", "context": "21.4pct_Inf_4.8pct_Thrombo", "effect": 21.43, "status": "MODERATE_LIABILITY"}),
    ("LUSVERTIKIMAB", "IL7R", {"study": "CONN02CvG", "connection": "CTgov_FAERS", "context": "OSE127_2Trials_botMISS", "effect": 2.0, "status": "PREMARKET_bot_MISS_FAERS"}),
]
for u, v, attrs in edges:
    G.add_edge(u, v, **attrs)

nx.write_graphml(G, f"{RES}/CONN02C_Neuroimmune_Splicing_KG.graphml")

# FIG 12: CONN02CvH Integrated Neuroimmune-Splicing KG
fig, ax = plt.subplots(figsize=(10.8, 6.2))
pos = {
    "LUSVERTIKIMAB": (-2.3, 1.5), "ISCALIMAB": (-2.3, 0.5), "SIPONIMOD": (-2.3, -0.5), "OCRELIZUMAB": (-2.3, -1.5),
    "IL7R": (-0.6, 1.3), "CD40": (-0.6, 0.3), "OAS1_sQTL": (-0.6, -0.6), "MAPT_sQTL": (-0.6, -1.5),
    "ATP2A2": (1.0, 0.9), "SRL_sQTL": (1.0, -0.9),
    "OXPHOS_MITOCARTA3": (2.5, 0.8), "MYELIN_ODC": (2.5, -0.8),
}
ncols = ["#e74c3c" if G.nodes[n]["type"] == "drug" else ("#2980b9" if G.nodes[n]["type"] == "gene" else "#27ae60") for n in G.nodes()]
nx.draw_networkx_nodes(G, pos, node_color=ncols, node_size=2100, edgecolors="black", linewidths=1.2, ax=ax)
nx.draw_networkx_labels(G, pos, font_size=7.4, font_weight="bold", font_color="white", ax=ax)
nx.draw_networkx_edges(G, pos, edge_color="#555555", arrows=True, arrowsize=15, width=1.6, connectionstyle="arc3,rad=0.07", ax=ax)
elbls = {
    ("IL7R", "ATP2A2"): "IMM +0.67 | ODC -0.31",
    ("CD40", "OXPHOS_MITOCARTA3"): "MG -0.28 | Pan-Null",
    ("OAS1_sQTL", "CD40"): "PP.H4=1.00 ROBUST",
    ("SRL_sQTL", "ATP2A2"): "PP.H4=0.998 ROBUST",
    ("ISCALIMAB", "CD40"): "0% Thrombo | 22% Inf",
    ("OCRELIZUMAB", "MYELIN_ODC"): "38.2% Inf/PML",
}
nx.draw_networkx_edge_labels(G, pos, edge_labels=elbls, font_size=7.2, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85), ax=ax)
ax.set_title("CONN02CvH: Integrated Neuroimmune–ER Ca2+–Splicing Knowledge Graph (ENTER-KIS 2.0)", fontweight="bold", fontsize=12)
ax.axis("off")
save_fig(fig, "Fig12_CONN02CvH_KG_Master_Synthesis")

# CLAIMS JSONL & CONN02CvH LEDGER
claims = [
    {"claim_id": "CLM-CONN02C-01", "study": "CONN02Cv0", "status": "VERIFIED", "statement": "40/40 CONN02C-IMM40 genes mapped to GTEx v8 GENCODE v26 (bot_MISS=0; ATP5F1A resolved via GENCODE v26 alias ATP5A1) + Broad MitoCarta 3.0 locked 169 OXPHOS genes."},
    {"claim_id": "CLM-CONN02C-02", "study": "CONN02CvA", "status": "SUPPORTED_LINEAGE_SPLIT", "statement": "In GSE118257 MS white-matter snRNA-seq (17,799 nuclei), CONN-00292 (ATP2A2<->IL7R) splits in opposite directions: strongly positive in IMMUNE_MG (rho=+0.670) and negative in ODC (rho=-0.306)."},
    {"claim_id": "CLM-CONN02C-03", "study": "CONN02CvB", "status": "SUPPORTED_BULK_CANCELLATION", "statement": "In GSE138614 MS lesion bulk RNA-seq (N=98), opposite immune and ODC signs cancel out (raw rho=+0.027, p=0.794; T-cell+myelin-adj rho=+0.119, p=0.242; CR2 beta_IL7R=+0.065, p=0.838)."},
    {"claim_id": "CLM-CONN02C-04", "study": "CONN02CvC", "status": "SUPPORTED_REFINED", "statement": "In GSE174367 AD PFC snRNA-seq (61,472 nuclei), CD40 is elevated in AD EX (+0.715, p=0.0043), OPC (+0.695, p=0.0138), and ODC (+0.274, p=0.0187); CD40<->OXPHOS is mildly negative in MG (rho=-0.276; CD40+ delta=-0.050%) and orthogonal in PER.END/ODC/ASC."},
    {"claim_id": "CLM-CONN02C-05", "study": "CONN02CvD", "status": "SUPPORTED_SQTL_DOMINANCE", "statement": "BRIDGE-001 exhibits sQTL dominance in 8/20 gene-tissue cells: OAS1 sQTL colocalizes robustly across Blood<->Brain and Blood<->Heart (PP.H4=1.000, F=1034.2, PASS_ROBUST_COLOC), SRL sQTL passes in Heart LV<->Atrial (PP.H4=0.998, PASS_ROBUST_COLOC), while MAPT Cortex<->BA9 sQTL is DOWNGRADED_PRIOR_SENSITIVE (delta=0.482)."},
    {"claim_id": "CLM-CONN02C-06", "study": "CONN02CvE", "status": "PASS_CLOSED", "statement": "HYP-EC-0023 (ATP2A2) and HYP-EC-0029 (CD40, Steiger Z=+5.801, p=6.57e-9 for T-cell vs OXPHOS in GSE138614) are formally closed under 6-axis ENTER-KIS 2.0 predicate separation."},
    {"claim_id": "CLM-CONN02C-07", "study": "CONN02CvF", "status": "SUPPORTED", "statement": "cgr-v2 12-pair synaptic-myelin backfire screen confirms IL7R and CD40 blockade pose minimal pan-cellular OXPHOS/myelin/CGR01 backfire liability."},
    {"claim_id": "CLM-CONN02C-08", "study": "CONN02CvG", "status": "SUPPORTED", "statement": "OpenFDA FAERS True-PS audit confirms Fc-silenced ISCALIMAB has 0.0% thromboembolic reports (100/100 True-PS, 22.0% infection) vs OCRELIZUMAB 38.2% infection/PML and SIPONIMOD 21.4% infection / 4.8% thromboembolic; premarket LUSVERTIKIMAB/GSK2618960/FREXALIMAB remain bot_MISS."},
]
with open(f"{RES}/CONN02C_claims.jsonl", "w") as f:
    for c in claims:
        f.write(json.dumps(c, allow_nan=False) + "\n")

vH = {
    "study_id": "CONN02CvH",
    "title": "Master Suite CONN02C-R1 Synthesis, Knowledge Graph & Governance Audit",
    "suite_id": "CONN02C-R1",
    "programme": "EC-2026 Wave-3",
    "protocol": "ENTER-SIS 4.4 + ENTER-KIS 2.0",
    "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "governance_flags": {"PUBLIC_DATA_ONLY": 1, "MISSING_AS_ZERO": 0, "BAR_INCREMENT": 0, "STRICT_RFC8259_JSON": 1},
    "studies_completed": 9,
    "study_verdicts": {
        "CONN02Cv0": v0["verdict"], "CONN02CvA": vA["verdict"], "CONN02CvB": vB["verdict"],
        "CONN02CvC": vC["verdict"], "CONN02CvD": vD["verdict"], "CONN02CvE": vE["verdict"],
        "CONN02CvF": vF["verdict"], "CONN02CvG": vG["verdict"], "CONN02CvH": "PASS_COMPLETE"
    },
    "kg_summary": {"graphml_file": "CONN02C_Neuroimmune_Splicing_KG.graphml", "n_nodes": G.number_of_nodes(), "n_edges": G.number_of_edges(), "n_claims": len(claims)},
    "figures_generated": 12,
    "figure_files_total": 24,
    "verdict": "PASS_COMPLETE"
}
with open(f"{RES}/studies/CONN02CvH.json", "w") as f:
    json.dump(vH, f, indent=2, allow_nan=False)

# DUAL-SCHEMA ENTER-SHA256-MANIFEST/2.0
manifest_entries, file_hashes = [], {}
for root, _, files in sorted(os.walk(RES)):
    for fn in sorted(files):
        if fn == "SHA256_MANIFEST_CONN02C.json":
            continue
        full = os.path.join(root, fn)
        rel = os.path.relpath(full, RES)
        h = hashlib.sha256(open(full, "rb").read()).hexdigest()
        manifest_entries.append({"path": rel, "sha256": h, "bytes": os.path.getsize(full)})
        file_hashes[rel] = h

manifest = {
    "schema": "ENTER-SHA256-MANIFEST/2.0",
    "suite_id": "CONN02C-R1",
    "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "n_files": len(manifest_entries),
    "files": manifest_entries,
    "hashes": file_hashes,
}
with open(f"{RES}/SHA256_MANIFEST_CONN02C.json", "w") as f:
    json.dump(manifest, f, indent=2, allow_nan=False)

print(f"STAGE 3 COMPLETE: 12 dual-format figures (24 files), GraphML KG ({G.number_of_nodes()} nodes, {G.number_of_edges()} edges), CONN02CvH.json, SHA256 manifest ({len(manifest_entries)} files).")
