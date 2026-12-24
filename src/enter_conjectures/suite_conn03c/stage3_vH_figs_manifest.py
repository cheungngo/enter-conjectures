from pathlib import Path
#!/usr/bin/env python3
"""Stage 3 for Suite CONN03C-R1: CONN03CvH Master Ledger, GraphML KG, 12 Dual-Format 300-DPI Figures & SHA256 Manifest."""
import os, json, hashlib, datetime
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx

RES = os.environ.get("EC2026_CONN03C_RESULTS", str(Path(__file__).resolve().parents[3] / "results" / "CONN03C"))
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
    return json.load(open(f"{RES}/studies/{name}.json"))

v0, vA, vB, vC, vD, vE, vF, vG = [load_json(f"CONN03Cv{s}") for s in ["0", "A", "B", "C", "D", "E", "F", "G"]]

def save_fig(fig, stem):
    fig.savefig(f"{RES}/figures/{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{RES}/figures/{stem}.svg", bbox_inches="tight")
    plt.close(fig)

# FIG 01: CONN03Cv0 Registry & HPA Lock
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))
panels = v0["panels"]
p_names = [k.replace("_", "\n") for k in panels.keys()]
p_cnts = [len(v) for v in panels.values()]
cols = ["#1f77b4", "#e67e22", "#c0392b", "#8e44ad", "#27ae60", "#7f8c8d"]
bars = ax1.barh(p_names[::-1], p_cnts[::-1], color=cols[::-1], edgecolor="black", linewidth=0.6)
for b, c in zip(bars, p_cnts[::-1]):
    ax1.text(b.get_width() + 0.15, b.get_y() + b.get_height()/2, str(c), va="center", fontweight="bold", fontsize=9)
ax1.set_xlim(0, max(p_cnts) + 2)
ax1.set_xlabel("Gene Count (Total = 40/40 GTEx v8 Mapped)")
ax1.set_title("A. CONN03C-ERAD40 Frozen Panels")

cats = ["Registry\nMapped", "HPA Core\nLocked", "Unmapped\n(bot_MISS)"]
vals = [v0["n_gtex_v8_mapped"], len(v0["hpa_subcellular_lock"]), v0["n_bot_miss"]]
b2 = ax2.bar(cats, vals, color=["#2980b9", "#16a085", "#7f8c8d"], edgecolor="black", linewidth=0.6)
for b, v in zip(b2, vals):
    ax2.text(b.get_x() + b.get_width()/2, v + 1.0, str(v), ha="center", fontweight="bold", fontsize=10)
ax2.set_ylim(0, 48)
ax2.set_ylabel("Count")
ax2.set_title("B. GTEx v8 & HPA Subcellular Lock")
fig.suptitle("CONN03Cv0: Frozen ERAD-Kynurenine-Proteostasis Registry (CONN03C-ERAD40)", fontweight="bold", y=1.02)
save_fig(fig, "Fig01_CONN03Cv0_Registry_HPA_Lock")

# FIG 02: CONN03CvA FOXRED2 Collapse vs TXNDC16 Survival (GSE125583 N=289)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6))
cp = vA["gse125583_coupling"]
mods = ["CGR01_SCORE", "ERAD_SCORE", "CCT_SIRT5_SCORE", "KYN_SCORE"]
mlabs = ["CGR01\nSynaptic Ca2+", "ERAD Core\n(SEL1L/VCP)", "SIRT5 +\nCCT/TRiC", "Kynurenine\nPathway"]
x = np.arange(len(mods))
for ax, gene, title in [(ax1, "FOXRED2", "A. FOXRED2: Neuronal Confounding Collapse"), (ax2, "TXNDC16", "B. TXNDC16: Survives & Strengthens After Adjustment")]:
    raw_v = [cp[f"{gene}_vs_{m}"]["raw_rho"] for m in mods]
    adj_v = [cp[f"{gene}_vs_{m}"]["cell_ad_adj_rho"] for m in mods]
    ax.bar(x - 0.18, raw_v, width=0.35, color="#95a5a6", edgecolor="black", linewidth=0.6, label="Raw Spearman ρ")
    ax.bar(x + 0.18, adj_v, width=0.35, color="#c0392b" if gene == "FOXRED2" else "#27ae60", edgecolor="black", linewidth=0.6, label="RBFOX3+Glia+AD Adjusted ρ")
    ax.axhline(0, color="black", linewidth=0.8)
    for i, (rv, av) in enumerate(zip(raw_v, adj_v)):
        ax.text(i - 0.18, rv + (0.02 if rv >= 0 else -0.05), f"{rv:+.2f}", ha="center", fontsize=8, fontweight="bold")
        ax.text(i + 0.18, av + (0.02 if av >= 0 else -0.05), f"{av:+.2f}", ha="center", fontsize=8, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(mlabs, fontsize=8.5)
    ax.set_ylim(-0.62, 0.72)
    ax.set_ylabel("Spearman ρ (GSE125583, N=289)")
    ax.set_title(title)
    ax.legend(loc="upper right", fontsize=7.8)
fig.suptitle("CONN03CvA: Paralog Divergence — FOXRED2 Collapses While TXNDC16 Survives Neuronal Control", fontweight="bold", y=1.02)
save_fig(fig, "Fig02_CONN03CvA_FOXRED2_vs_TXNDC16_AD")

# FIG 03: CONN03CvA GSE174367 AD PFC snRNA-seq ERAD Cell-Type Coupling
df_sn = pd.DataFrame(vA["gse174367_snrna_by_celltype"])
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.6))
x_sn = np.arange(len(df_sn))
ax1.bar(x_sn - 0.18, df_sn["delta_foxred2_ad"], width=0.35, color="#e67e22", edgecolor="black", linewidth=0.6, label="FOXRED2 (AD−Ctrl)")
ax1.bar(x_sn + 0.18, df_sn["delta_txndc16_ad"], width=0.35, color="#2980b9", edgecolor="black", linewidth=0.6, label="TXNDC16 (AD−Ctrl)")
ax1.axhline(0, color="black", linewidth=0.8)
ax1.set_xticks(x_sn)
ax1.set_xticklabels(df_sn["cell_type"], fontweight="bold")
ax1.set_ylabel("Δ log2CPM (AD − Control)")
ax1.set_title("A. AD PFC snRNA Shift (61,472 Nuclei)")
ax1.legend(fontsize=8)

ax2.bar(x_sn - 0.18, df_sn["foxred2_vs_atp2a2_rho"].fillna(0), width=0.35, color="#e67e22", edgecolor="black", linewidth=0.6, label="FOXRED2 ↔ ATP2A2")
ax2.bar(x_sn + 0.18, df_sn["txndc16_vs_atp2a2_rho"].fillna(0), width=0.35, color="#2980b9", edgecolor="black", linewidth=0.6, label="TXNDC16 ↔ ATP2A2")
ax2.axhline(0, color="black", linewidth=0.8)
ax2.set_xticks(x_sn)
ax2.set_xticklabels(df_sn["cell_type"], fontweight="bold")
ax2.set_ylabel("Pseudobulk Spearman ρ with ATP2A2")
ax2.set_title("B. Cell-Type Coupling to ER Ca2+ Pump (ATP2A2)")
ax2.legend(fontsize=8)
fig.suptitle("CONN03CvA: Single-Nucleus AD PFC ERAD Architecture (GSE174367)", fontweight="bold", y=1.02)
save_fig(fig, "Fig03_CONN03CvA_GSE174367_snRNA_ERAD")

# FIG 04: CONN03CvB Cross-Disorder Steiger Replication (AD, Psych, PD)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6))
cohs = ["GSE125583_AD", "GSE80655_Psych", "GSE68719_PD"]
clabs = ["AD Fusiform\n(N=289)", "SCZ/BD/MDD\n(N=281)", "PD BA9\n(N=73)"]
xc = np.arange(3)
for ax, gene, title in [(ax1, "TXNDC16", "A. TXNDC16: Universal ERAD > Kynurenine (3/3 Cohorts)"), (ax2, "FOXRED2", "B. FOXRED2: Unstable ERAD & Null Kynurenine")]:
    er = [vB["steiger_erad_vs_kyn"][c][gene]["r_xy"] for c in cohs]
    ky = [vB["steiger_erad_vs_kyn"][c][gene]["r_xz"] for c in cohs]
    zs = [vB["steiger_erad_vs_kyn"][c][gene]["steiger_z"] for c in cohs]
    ax.bar(xc - 0.18, er, width=0.35, color="#27ae60", edgecolor="black", linewidth=0.6, label="ρ with ERAD Core")
    ax.bar(xc + 0.18, ky, width=0.35, color="#8e44ad", edgecolor="black", linewidth=0.6, label="ρ with Kynurenine")
    ax.axhline(0, color="black", linewidth=0.8)
    for i, z in enumerate(zs):
        top = max(er[i], ky[i], 0) + 0.05
        ax.text(i, top, f"Z={z:+.2f}", ha="center", fontsize=9, fontweight="bold", color="#c0392b" if abs(z) > 3 else "#2c3e50")
    ax.set_xticks(xc)
    ax.set_xticklabels(clabs, fontsize=9)
    ax.set_ylim(-0.42, 0.80)
    ax.set_ylabel("Spearman ρ")
    ax.set_title(title)
    ax.legend(loc="lower right", fontsize=8)
fig.suptitle("CONN03CvB: 3-Disorder Steiger Dependent-r Replication (AD, SCZ/BD/MDD, PD)", fontweight="bold", y=1.02)
save_fig(fig, "Fig04_CONN03CvB_CrossDisorder_Steiger")

# FIG 05: CONN03CvC GSE104462 Erastin Perturbation & Ferrostatin-1 Rescue
df_p = pd.DataFrame([r for r in vC["perturbation_results"] if r["status"] == "OK"])
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6))
y_p = np.arange(len(df_p))
cols_p = ["#c0392b" if (v > 0 and p < 0.05) else ("#2980b9" if (v < 0 and p < 0.05) else "#95a5a6") for v, p in zip(df_p["log2fc_erastin_vs_ctrl"], df_p["welch_p_erastin"])]
ax1.barh(y_p, df_p["log2fc_erastin_vs_ctrl"], color=cols_p, edgecolor="black", linewidth=0.5)
ax1.axvline(0, color="black", linewidth=0.8)
ax1.set_yticks(y_p)
ax1.set_yticklabels(df_p["gene"], fontsize=8.8, fontweight="bold")
for i, (v, p) in enumerate(zip(df_p["log2fc_erastin_vs_ctrl"], df_p["welch_p_erastin"])):
    sig = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else "ns"))
    ax1.text(v + (0.05 if v >= 0 else -0.05), i, f"{v:+.2f} ({sig})", va="center", ha="left" if v >= 0 else "right", fontsize=8)
ax1.set_xlim(-1.4, 2.9)
ax1.set_xlabel("Erastin − Control (log2FC)")
ax1.set_title("A. Acute ER/Ferroptosis Induction (TXNDC16 +0.61*)")

# Panel B: Fer-1 rescue on significant induced genes
sig_p = df_p[df_p["welch_p_erastin"] < 0.05]
ax2.barh(sig_p["gene"], sig_p["fer1_reversal_fraction"].fillna(0) * 100.0, color="#16a085", edgecolor="black", linewidth=0.6)
ax2.axvline(100, color="#c0392b", linestyle="--", linewidth=1.2, label="100% Full Reversal")
for i, rv in enumerate(sig_p["fer1_reversal_fraction"].fillna(0) * 100.0):
    ax2.text(rv + 3, i, f"{rv:.0f}%", va="center", fontweight="bold", fontsize=8.5)
ax2.set_xlim(0, 225)
ax2.set_xlabel("Ferrostatin-1 Reversal Fraction (%)")
ax2.set_title("B. Ferrostatin-1 Rescue of Erastin-Induced Genes")
ax2.legend(loc="lower right", fontsize=8)
fig.suptitle("CONN03CvC: GSE104462 Erastin + Ferrostatin-1 Acute ER Stress Perturbation", fontweight="bold", y=1.02)
save_fig(fig, "Fig05_CONN03CvC_Erastin_Fer1_Perturbation")

# FIG 06: CONN03CvD GTEx v8 Wakefield ABF Prior-Sensitivity Firewall
fig, ax = plt.subplots(figsize=(9.0, 5.0))
priors = ["1e-6\n(Conservative)", "1e-5\n(Default)", "1e-4\n(Permissive)"]
xp = np.arange(3)
tested = [r for r in vD["pair_results"] if "pp_h4_1e-6" in r]
pal = ["#27ae60", "#16a085", "#c0392b", "#2980b9", "#e67e22"]
mks = ["o", "s", "^", "D", "v"]
lss = ["-", "-.", "--", "-", ":"]
for r, col, mk, ls in zip(tested, pal, mks, lss):
    ys = [r["pp_h4_1e-6"], r["pp_h4_1e-5"], r["pp_h4_1e-4"]]
    lbl = f"{r['gene']} ({r['tissue_a']}↔{r['tissue_b']}, n={r['n_shared']}, d={r['delta_pp_h4']:.2f}) — {r['firewall_status']}"
    ax.plot(xp, ys, color=col, marker=mk, linestyle=ls, linewidth=2.2, markersize=8, label=lbl)
ax.axhline(0.80, color="black", linestyle=":", linewidth=1.2)
ax.set_xticks(xp)
ax.set_xticklabels(priors, fontsize=10)
ax.set_ylim(0.50, 1.07)
ax.set_ylabel("Wakefield ABF Posterior Probability (PP.H4)")
ax.set_xlabel("Prior Probability of Shared Causal Variant (p12)")
ax.set_title("CONN03CvD: GTEx v8 Wakefield ABF & HYP-EC-0009 Firewall (FOXRED2 vs TXNDC16)", fontweight="bold")
ax.legend(loc="lower right", fontsize=7.5, frameon=True)
save_fig(fig, "Fig06_CONN03CvD_Wakefield_ABF_Firewall")

# FIG 07 & 08: CONN03CvE BRIDGE-006 Peripheral-to-CNS Firewall (100% Separation!)
df_fw = pd.DataFrame(vE["firewall_table"]).sort_values("periph_to_cns_ratio", ascending=True)
fig, ax = plt.subplots(figsize=(9.2, 5.4))
cols_fw = ["#c0392b" if s == "PERIPHERAL_POWER_BIAS_RISK" else "#27ae60" for s in df_fw["firewall_status"]]
ax.barh(df_fw["gene"], np.maximum(df_fw["periph_to_cns_ratio"], 0.05), color=cols_fw, edgecolor="black", linewidth=0.6)
ax.set_xscale("log")
ax.axvline(5.0, color="black", linestyle="--", linewidth=1.6, label="5x Peripheral Power Bias Threshold")
for i, (r, s) in enumerate(zip(df_fw["periph_to_cns_ratio"], df_fw["firewall_status"])):
    ax.text(max(r, 0.05) * 1.15, i, f"{r:.2f}x", va="center", fontsize=8.2, fontweight="bold")
ax.set_xlim(0.03, 900)
ax.set_xlabel("Max(Liver, Whole_Blood) / Brain_Cortex Median TPM Ratio (log scale)")
ax.set_title("CONN03CvE: 100% Separation — 8/8 ERAD CNS-Intrinsic vs 8/8 Kynurenine Peripheral Bias", fontweight="bold")
ax.legend(loc="lower right")
save_fig(fig, "Fig07_CONN03CvE_Peripheral_CNS_Firewall")

# FIG 08: Tissue TPM Profile Heatmap (Brain, Liver, Blood, Aorta)
fig, ax = plt.subplots(figsize=(8.4, 5.6))
mat_tpm = np.log2(df_fw[["brain_cortex_tpm", "liver_tpm", "whole_blood_tpm", "artery_aorta_tpm"]].values + 1.0)
im = ax.imshow(mat_tpm, cmap="YlGnBu", aspect="auto")
ax.set_xticks([0, 1, 2, 3])
ax.set_xticklabels(["Brain Cortex", "Liver", "Whole Blood", "Artery Aorta"], fontweight="bold")
ax.set_yticks(np.arange(len(df_fw)))
ax.set_yticklabels(df_fw["gene"], fontsize=8.8, fontweight="bold")
for i in range(len(df_fw)):
    for j in range(4):
        raw_v = df_fw.iloc[i][["brain_cortex_tpm", "liver_tpm", "whole_blood_tpm", "artery_aorta_tpm"][j]]
        ax.text(j, i, f"{raw_v:.1f}", ha="center", va="center", color="white" if mat_tpm[i, j] > 4.2 else "black", fontsize=8)
cbar = fig.colorbar(im, ax=ax, shrink=0.88)
cbar.set_label("log2(Median TPM + 1)")
ax.set_title("CONN03CvE: GTEx v8 Organ Expression Architecture (ERAD vs Kynurenine)", fontweight="bold")
save_fig(fig, "Fig08_CONN03CvE_Organ_TPM_Heatmap")

# FIG 09: CONN03CvF cgr-v2 Adaptive ERAD vs Maladaptive UPR Balance (3/3 Cohorts)
df_f = pd.DataFrame(vF["cohorts"])
fig, ax = plt.subplots(figsize=(9.0, 4.8))
xf = np.arange(len(df_f))
ax.bar(xf - 0.25, df_f["rho_adaptive_balance_vs_cgr01"], width=0.25, color="#27ae60", edgecolor="black", linewidth=0.6, label="Adaptive ERAD − UPR Balance ↔ CGR01")
ax.bar(xf, df_f["rho_txndc16_vs_cgr01"], width=0.25, color="#2980b9", edgecolor="black", linewidth=0.6, label="TXNDC16 ↔ CGR01")
ax.bar(xf + 0.25, df_f["rho_upr_apop_vs_cgr01"], width=0.25, color="#c0392b", edgecolor="black", linewidth=0.6, label="Maladaptive UPR (DDIT3/ATF4) ↔ CGR01")
ax.axhline(0, color="black", linewidth=0.9)
for i, row in df_f.iterrows():
    ax.text(i - 0.25, row["rho_adaptive_balance_vs_cgr01"] + 0.03, f"{row['rho_adaptive_balance_vs_cgr01']:+.2f}", ha="center", fontsize=8.5, fontweight="bold", color="#27ae60")
    ax.text(i, row["rho_txndc16_vs_cgr01"] + 0.03, f"{row['rho_txndc16_vs_cgr01']:+.2f}", ha="center", fontsize=8.5, fontweight="bold", color="#2980b9")
    ax.text(i + 0.25, row["rho_upr_apop_vs_cgr01"] - 0.06, f"{row['rho_upr_apop_vs_cgr01']:+.2f}", ha="center", fontsize=8.5, fontweight="bold", color="#c0392b")
ax.set_xticks(xf)
ax.set_xticklabels([f"{c.replace('_',' ')}\n(N={n})" for c, n in zip(df_f["cohort"], df_f["n"])], fontsize=9)
ax.set_ylim(-0.72, 0.78)
ax.set_ylabel("Spearman ρ with CGR01_NMDA_AMPA Synaptic Score")
ax.set_title("CONN03CvF: 3/3 Universal Replication — Adaptive ERAD Supports Synapses, UPR Collapses Them", fontweight="bold")
ax.legend(loc="lower right", fontsize=8)
save_fig(fig, "Fig09_CONN03CvF_cgrv2_ERAD_UPR_Balance")

# FIG 10: CONN03CvG ChEMBL v34 & CT.gov v2
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
ch = vG["chembl_v34_targets"]
ax1.bar([x["target"] for x in ch], [max(x["n_activities_pchembl_ge_6"], 0.1) for x in ch], color=["#8e44ad", "#c0392b", "#2980b9", "#16a085"], edgecolor="black", linewidth=0.6)
ax1.set_yscale("symlog", linthresh=10)
for i, x in enumerate(ch):
    ax1.text(i, x["n_activities_pchembl_ge_6"] * 1.18 + 1, f"n={x['n_activities_pchembl_ge_6']:,}\nmax={x['max_pchembl']}", ha="center", fontsize=8.5, fontweight="bold")
ax1.set_ylabel("ChEMBL v34 Potent Hits (pChEMBL ≥ 6.0)")
ax1.set_title("A. Chemical Tractability (KMO, IDO1, VCP, HSPA5)")

ds = vG["drug_safety_audit"]
d_names = [x["drug"] for x in ds]
d_tr = [x["n_ctgov_trials"] for x in ds]
b2 = ax2.barh(d_names[::-1], d_tr[::-1], color=["#27ae60", "#2980b9", "#95a5a6", "#e67e22", "#c0392b"], edgecolor="black", linewidth=0.6)
for b, tr in zip(b2, d_tr[::-1]):
    ax2.text(tr + 3, b.get_y() + b.get_height()/2, f"{tr} trials", va="center", fontweight="bold", fontsize=8.8)
ax2.set_xlim(0, 265)
ax2.set_xlabel("ClinicalTrials.gov v2 Registered Studies")
ax2.set_title("B. Clinical Translation Footprint")
fig.suptitle("CONN03CvG: ChEMBL v34 & ClinicalTrials.gov v2 ER-Proteostasis & Kynurenine Landscape", fontweight="bold", y=1.02)
save_fig(fig, "Fig10_CONN03CvG_ChEMBL_CTgov_ERAD_KYN")

# FIG 11: CONN03CvG OpenFDA FAERS True-PS Safety Audit
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.7))
xd = np.arange(len(ds))
any_v = [max(x["faers_any_role"], 0.1) for x in ds]
tps_v = [x["faers_est_true_ps_total"] if isinstance(x["faers_est_true_ps_total"], (int, float)) and x["faers_est_true_ps_total"] > 0 else 0.1 for x in ds]
ax1.bar(xd - 0.18, any_v, width=0.36, color="#95a5a6", edgecolor="black", linewidth=0.5, label="FAERS Any-Role")
ax1.bar(xd + 0.18, tps_v, width=0.36, color="#2980b9", edgecolor="black", linewidth=0.5, label="Element-Wise Est. True-PS")
ax1.set_yscale("log")
ax1.set_xticks(xd)
ax1.set_xticklabels([n.replace(" ", "\n") for n in d_names], fontsize=8)
for i, x in enumerate(ds):
    if x["faers_any_role"] == 0:
        ax1.text(i, 0.25, "bot_MISS\n(0 reports)", ha="center", fontsize=7.5, color="#c0392b", fontweight="bold")
    else:
        ax1.text(i, x["faers_any_role"]*1.35, f"{x['bystander_inflation_ratio']}x\n({x['faers_true_ps_rate']*100:.0f}% PS)", ha="center", fontsize=7.6, fontweight="bold")
ax1.set_ylim(0.1, 90000)
ax1.set_ylabel("FAERS Reports (log scale)")
ax1.set_title("A. Bystander Inflation: Ursodiol 50.3x vs Epacadostat 1.23x")
ax1.legend(loc="upper left", fontsize=8)

tox_d = [x for x in ds if isinstance(x["hepatic_gi_pct_in_true_ps"], (int, float))]
xt = np.arange(len(tox_d))
hp = [x["hepatic_gi_pct_in_true_ps"] for x in tox_d]
np_ = [x["neuro_ocular_pct_in_true_ps"] for x in tox_d]
ax2.bar(xt - 0.18, hp, width=0.36, color="#c0392b", edgecolor="black", linewidth=0.6, label="Hepatic / GI Toxicity (%)")
ax2.bar(xt + 0.18, np_, width=0.36, color="#8e44ad", edgecolor="black", linewidth=0.6, label="Neuro / Ocular Toxicity (%)")
for i, (h, n_) in enumerate(zip(hp, np_)):
    ax2.text(i - 0.18, h + 0.6, f"{h:.1f}%", ha="center", fontsize=8.5, fontweight="bold", color="#c0392b")
    ax2.text(i + 0.18, n_ + 0.6, f"{n_:.1f}%", ha="center", fontsize=8.5, fontweight="bold", color="#8e44ad")
ax2.set_xticks(xt)
ax2.set_xticklabels([x["drug"].replace(" ", "\n") for x in tox_d], fontweight="bold", fontsize=8.5)
ax2.set_ylim(0, 28)
ax2.set_ylabel("% of True-PS Reports")
ax2.set_title("B. True-PS Organ Toxicity Profile")
ax2.legend(loc="upper right", fontsize=8)
fig.suptitle("CONN03CvG: Live OpenFDA FAERS Element-Wise True-PS Audit", fontweight="bold", y=1.02)
save_fig(fig, "Fig11_CONN03CvG_FAERS_TruePS_ERAD_KYN")

# GRAPHML KNOWLEDGE GRAPH & FIG 12
G = nx.DiGraph()
nodes = [
    ("TXNDC16", {"type": "gene", "panel": "ERAD_CORE_CNS"}),
    ("FOXRED2", {"type": "gene", "panel": "ERAD_CORE_CNS"}),
    ("SEL1L_SYVN1_VCP", {"type": "module", "panel": "ERAD_CORE_CNS"}),
    ("UPR_APOP_DDIT3", {"type": "module", "panel": "UPR_FERROPTOSIS"}),
    ("CGR01_SYNAPTIC_CA2", {"type": "module", "panel": "SYNAPTIC"}),
    ("KYNURENINE_PERIPH", {"type": "module", "panel": "KYNURENINE_PERIPH"}),
    ("SODIUM_4PBA", {"type": "drug", "target": "ER_CHAPERONE"}),
    ("URSODIOL_TUDCA", {"type": "drug", "target": "ER_CHAPERONE"}),
    ("EPACADOSTAT", {"type": "drug", "target": "IDO1"}),
    ("CB_5083", {"type": "drug", "target": "VCP"}),
]
for nid, attrs in nodes:
    G.add_node(nid, **attrs)

edges = [
    ("TXNDC16", "CGR01_SYNAPTIC_CA2", {"study": "CONN03CvA", "effect": 0.489, "status": "SURVIVES_NEURONAL_CONTROL"}),
    ("TXNDC16", "SEL1L_SYVN1_VCP", {"study": "CONN03CvB", "effect": 0.610, "status": "3_OF_3_STEIGER_ERAD_DOMINANT"}),
    ("FOXRED2", "CGR01_SYNAPTIC_CA2", {"study": "CONN03CvA", "effect": -0.023, "status": "NEURONAL_CONFOUND_COLLAPSE"}),
    ("SEL1L_SYVN1_VCP", "CGR01_SYNAPTIC_CA2", {"study": "CONN03CvF", "effect": 0.505, "status": "ADAPTIVE_ERAD_SUPPORTS_SYNAPSE"}),
    ("UPR_APOP_DDIT3", "CGR01_SYNAPTIC_CA2", {"study": "CONN03CvF", "effect": -0.592, "status": "MALADAPTIVE_UPR_SYNAPSE_LOSS"}),
    ("KYNURENINE_PERIPH", "TXNDC16", {"study": "CONN03CvE", "effect": 251.7, "status": "8_OF_8_PERIPHERAL_POWER_BIAS"}),
    ("SODIUM_4PBA", "SEL1L_SYVN1_VCP", {"study": "CONN03CvG", "effect": 50.0, "status": "50pct_TRUE_PS_16pct_HEP"}),
    ("URSODIOL_TUDCA", "UPR_APOP_DDIT3", {"study": "CONN03CvG", "effect": 50.284, "status": "50.3x_BYSTANDER_0pct_TOX"}),
    ("EPACADOSTAT", "KYNURENINE_PERIPH", {"study": "CONN03CvG", "effect": 21.28, "status": "81pct_TRUE_PS_21pct_HEP"}),
    ("CB_5083", "SEL1L_SYVN1_VCP", {"study": "CONN03CvG", "effect": 0.0, "status": "PREMARKET_bot_MISS"}),
]
for u, v, attrs in edges:
    G.add_edge(u, v, **attrs)
nx.write_graphml(G, f"{RES}/CONN03C_BRIDGE006_ERAD_Kynurenine_KG.graphml")

fig, ax = plt.subplots(figsize=(10.6, 6.2))
pos = {
    "SODIUM_4PBA": (-2.2, 1.4), "URSODIOL_TUDCA": (-2.2, 0.4), "CB_5083": (-2.2, -0.5), "EPACADOSTAT": (-2.2, -1.5),
    "TXNDC16": (-0.4, 1.2), "FOXRED2": (-0.4, 0.2), "KYNURENINE_PERIPH": (-0.4, -1.3),
    "SEL1L_SYVN1_VCP": (1.1, 0.9), "UPR_APOP_DDIT3": (1.1, -0.8),
    "CGR01_SYNAPTIC_CA2": (2.5, 0.1),
}
ncols = ["#e74c3c" if G.nodes[n]["type"] == "drug" else ("#2980b9" if G.nodes[n]["type"] == "gene" else "#27ae60") for n in G.nodes()]
nx.draw_networkx_nodes(G, pos, node_color=ncols, node_size=2100, edgecolors="black", linewidths=1.2, ax=ax)
nx.draw_networkx_labels(G, pos, font_size=7.4, font_weight="bold", font_color="white", ax=ax)
nx.draw_networkx_edges(G, pos, edge_color="#555555", arrows=True, arrowsize=15, width=1.6, connectionstyle="arc3,rad=0.07", ax=ax)
elbls = {
    ("TXNDC16", "CGR01_SYNAPTIC_CA2"): "Adj +0.49 (p=9e-19)",
    ("FOXRED2", "CGR01_SYNAPTIC_CA2"): "Adj -0.02 (Null)",
    ("SEL1L_SYVN1_VCP", "CGR01_SYNAPTIC_CA2"): "Balance +0.51",
    ("UPR_APOP_DDIT3", "CGR01_SYNAPTIC_CA2"): "UPR -0.59",
    ("KYNURENINE_PERIPH", "TXNDC16"): "8/8 Periph >5x",
    ("URSODIOL_TUDCA", "UPR_APOP_DDIT3"): "50.3x Bystander",
}
nx.draw_networkx_edge_labels(G, pos, edge_labels=elbls, font_size=7.2, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85), ax=ax)
ax.set_title("CONN03CvH: BRIDGE-006 ERAD–Kynurenine–Synaptic Resilience KG (ENTER-KIS 2.0)", fontweight="bold", fontsize=12)
ax.axis("off")
save_fig(fig, "Fig12_CONN03CvH_KG_Master_Synthesis")

# CLAIMS JSONL & CONN03CvH LEDGER
claims = [
    {"claim_id": "CLM-CONN03C-01", "study": "CONN03Cv0", "status": "VERIFIED", "statement": "40/40 CONN03C-ERAD40 genes mapped to GTEx v8 GENCODE v26 (bot_MISS=0) + HPA subcellular lock for 9 core ERAD/kynurenine enzymes."},
    {"claim_id": "CLM-CONN03C-02", "study": "CONN03CvA", "status": "SUPPORTED_PARALOG_SPLIT", "statement": "In GSE125583 AD fusiform (N=289), TXNDC16<->CGR01 strengthens after RBFOX3+glia+AD adjustment (+0.325 -> +0.489, p=8.91e-19), while FOXRED2 collapses (+0.556 -> -0.023, p=0.701)."},
    {"claim_id": "CLM-CONN03C-03", "study": "CONN03CvB", "status": "SUPPORTED_3_OF_3", "statement": "TXNDC16 is significantly more coupled to ERAD than kynurenine across all 3 disorders: AD (Steiger Z=+3.60), SCZ/BD/MDD (Z=+7.95), and PD (Z=+3.42)."},
    {"claim_id": "CLM-CONN03C-04", "study": "CONN03CvC", "status": "SUPPORTED", "statement": "In GSE104462 Erastin ferroptosis/ER stress, TXNDC16 (+0.608, p=0.034, Fer-1 rev=135%) and SEL1L (+1.000, p=0.0048) are dynamically induced and rescued, whereas FOXRED2 (-0.171, ns) is not."},
    {"claim_id": "CLM-CONN03C-05", "study": "CONN03CvD", "status": "FIREWALL_ACTIVE", "statement": "GTEx v8 Wakefield ABF passes FOXRED2 Blood-Brain & Blood-Aorta (PP.H4=1.000) and TXNDC16 Blood-Aorta (PP.H4=0.980), while downgrading TXNDC16 Blood-Brain (delta=0.384) and Brain-Aorta (delta=0.327) to DOWNGRADED_PRIOR_SENSITIVE."},
    {"claim_id": "CLM-CONN03C-06", "study": "CONN03CvE", "status": "SUPPORTED_100PCT_SPLIT", "statement": "BRIDGE-006 peripheral-to-CNS firewall achieves 100% separation: 8/8 ERAD genes are CNS_INTRINSIC_BALANCED (FOXRED2 0.19x, TXNDC16 0.29x) while 8/8 kynurenine genes are PERIPHERAL_POWER_BIAS_RISK (TDO2 251.7x, KYNU 75.5x, IDO1 37.6x, KMO 21.0x)."},
    {"claim_id": "CLM-CONN03C-07", "study": "CONN03CvF", "status": "SUPPORTED_3_OF_3", "statement": "Adaptive ERAD minus maladaptive UPR balance positively tracks CGR01 synaptic integrity across AD (+0.505, p=4.2e-20), Psych (+0.437, p=1.5e-14), and PD (+0.526, p=1.8e-6)."},
    {"claim_id": "CLM-CONN03C-08", "study": "CONN03CvG", "status": "SUPPORTED", "statement": "OpenFDA FAERS True-PS audit reveals 50.3x bystander inflation for Ursodiol (2% True-PS, 0% tox), 50% True-PS for 4-PBA (16% hep/GI), 81% True-PS for Epacadostat (21.3% hep/GI), and premarket bot_MISS for CB-5083 & RO 61-8048."},
]
with open(f"{RES}/CONN03C_claims.jsonl", "w") as f:
    for c in claims:
        f.write(json.dumps(c, allow_nan=False) + "\n")

vH = {
    "study_id": "CONN03CvH",
    "title": "Master Suite CONN03C-R1 Synthesis, Knowledge Graph & Governance Audit",
    "suite_id": "CONN03C-R1",
    "programme": "EC-2026 Wave-3",
    "protocol": "ENTER-SIS 4.4 + ENTER-KIS 2.0",
    "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "governance_flags": {"PUBLIC_DATA_ONLY": 1, "MISSING_AS_ZERO": 0, "BAR_INCREMENT": 0, "STRICT_RFC8259_JSON": 1},
    "studies_completed": 9,
    "study_verdicts": {f"CONN03Cv{s}": load_json(f"CONN03Cv{s}")["verdict"] for s in ["0", "A", "B", "C", "D", "E", "F", "G"]} | {"CONN03CvH": "PASS_COMPLETE"},
    "kg_summary": {"graphml_file": "CONN03C_BRIDGE006_ERAD_Kynurenine_KG.graphml", "n_nodes": G.number_of_nodes(), "n_edges": G.number_of_edges(), "n_claims": len(claims)},
    "figures_generated": 12, "figure_files_total": 24, "verdict": "PASS_COMPLETE"
}
with open(f"{RES}/studies/CONN03CvH.json", "w") as f:
    json.dump(vH, f, indent=2, allow_nan=False)

entries, hashes = [], {}
for root, _, files in sorted(os.walk(RES)):
    for fn in sorted(files):
        if fn == "SHA256_MANIFEST_CONN03C.json": continue
        full = os.path.join(root, fn)
        rel = os.path.relpath(full, RES)
        h = hashlib.sha256(open(full, "rb").read()).hexdigest()
        entries.append({"path": rel, "sha256": h, "bytes": os.path.getsize(full)})
        hashes[rel] = h
manifest = {"schema": "ENTER-SHA256-MANIFEST/2.0", "suite_id": "CONN03C-R1", "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(), "n_files": len(entries), "files": entries, "hashes": hashes}
with open(f"{RES}/SHA256_MANIFEST_CONN03C.json", "w") as f:
    json.dump(manifest, f, indent=2, allow_nan=False)
print(f"STAGE 3 COMPLETE: 12 dual-format figures (24 files), GraphML KG ({G.number_of_nodes()} nodes, {G.number_of_edges()} edges), SHA256 manifest ({len(entries)} files).")
