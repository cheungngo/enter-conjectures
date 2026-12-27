import os
import sys
import json
import csv
import io
import contextlib
from collections import defaultdict
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

PKG_ROOT = os.environ.get("RHMED_WORK_ROOT", "./results/rHMed") + "/packages"
for root, dirs, files in os.walk(PKG_ROOT):
    if os.path.basename(root) == "src" and root not in sys.path:
        sys.path.insert(0, root)

import cgr_enter

RES_DIR = os.environ.get("RHMED_WORK_ROOT", "./results/rHMed") + "/results_w3"
FIG_DIR = os.path.join(RES_DIR, "figures")
SCRIPTS_DIR = os.environ.get("RHMED_WORK_ROOT", "./results/rHMed") + "/scripts_w3"
OUT_DIR = os.environ.get("RHMED_OUT_DIR", "./results/rHMed")
os.makedirs(FIG_DIR, exist_ok=True)
os.makedirs(SCRIPTS_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)

summary = json.load(open(os.path.join(RES_DIR, "rHMed_W3_suite_summary.json")))
w3_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_W3_201_300_master_table.csv"))))
all_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_Unified_001_300_master_table.csv"))))
hpa_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_W3_track_u_hpa_secretome_32.csv"))))
mim_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_W3_track_v_pubchem_mimicry_41.csv"))))
ccre_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_W3_track_w_encode_ccres_16.csv"))))
phylop_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_W3_track_y_phylop_24.csv"))))
circ_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_W3_track_z_circadian_coupling.csv"))))
rmsk_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_W3_track_aa_retroelements_16.csv"))))
poly_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_W3_track_ac_polyproline_stalling.csv"))))
ahba_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_W3_track_ab_brain_connectome_16.csv"))))
cv_bundle = json.load(open(os.path.join(RES_DIR, "rHMed_W3_calibration_and_link19.json")))
neg_ctrl = json.load(open(os.path.join(RES_DIR, "rHMed_W3_negative_control_falsification.json")))

# ---- FIGURE 1: Unified 300-Study 11/11 Package Coverage & 30-Track GTEx v8 QTL Density ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 5.5), dpi=300)
pkgs = list(summary["enter_genomics_packages_unified_300"].keys())
c_all = [summary["enter_genomics_packages_unified_300"][p] for p in pkgs]
c_w3 = [summary["enter_genomics_packages_w3"][p] for p in pkgs]
y = np.arange(len(pkgs))
ax1.barh(y - 0.18, c_all, height=0.34, color="#0f766e", label="Unified Waves 1-3 (300/300)")
ax1.barh(y + 0.18, c_w3, height=0.34, color="#2563eb", label="Wave-3 rHMed201-300 (100/100)")
ax1.set_yticks(y)
ax1.set_yticklabels(pkgs, fontsize=8.8, fontweight="bold")
ax1.invert_yaxis()
ax1.set_xlim(0, 345)
ax1.set_xlabel("Live Studies Invoking Package")
ax1.set_title("A. Uniform 11/11 enter-genomics Coverage (3,300 Runs / 300 Studies)", fontsize=10.2, fontweight="bold")
ax1.legend(fontsize=8.2, loc="lower right")
for yi, ca in zip(y, c_all):
    ax1.text(ca + 4, yi - 0.18, f"{ca}/300", va="center", fontsize=7.8, fontweight="bold")

track_order = [chr(c) for c in range(ord("A"), ord("Z") + 1)] + ["AA", "AB", "AC", "AD"]
eq_m = [float(np.mean([int(r["n_gtex_eqtl_rows"]) for r in all_rows if r["track"] == t])) for t in track_order]
sq_m = [float(np.mean([int(r["n_gtex_sqtl_rows"]) for r in all_rows if r["track"] == t])) for t in track_order]
x = np.arange(len(track_order))
ax2.bar(x - 0.18, eq_m, width=0.36, color="#1d4ed8", label="Mean GTEx v8 cis-eQTL Rows (39,756 total)")
ax2.bar(x + 0.18, sq_m, width=0.36, color="#9333ea", label="Mean GTEx v8 sQTL Rows (15,330 total)")
ax2.set_xticks(x)
ax2.set_xticklabels(track_order, fontsize=7.4, fontweight="bold", rotation=45)
ax2.set_xlabel("30 Programme Tracks: A-J (W1), K-T (W2), U-AD (W3 Frontiers)")
ax2.set_ylabel("Mean Live GTEx v8 QTL Rows / Study")
ax2.set_title("B. Expanded 203-Gene Live GTEx v8 eQTL & sQTL Density Across 30 Tracks", fontsize=10.2, fontweight="bold")
ax2.legend(fontsize=8.0)
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig1_unified_300_package_and_30track_qtl_density.png"), dpi=300)
plt.close()

# ---- FIGURE 2: Real variantId-Aligned Exact ABF Colocalization (299/300) & Wave-3 Multi-Method MR ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.2), dpi=300)
coloc_pts = [
    (float(r["coloc_pph4"]), float(r["eqtl_sqtl_pph4"]), r["wave"])
    for r in all_rows
    if r["coloc_pph4"] not in ("bot_MISS", "") and r["eqtl_sqtl_pph4"] not in ("bot_MISS", "")
]
for w_lbl, col, mk in [("W1_R3", "#94a3b8", "o"), ("W2_R2", "#0284c7", "s"), ("W3_R1", "#059669", "^")]:
    px = [p[0] for p in coloc_pts if p[2] == w_lbl]
    py = [p[1] for p in coloc_pts if p[2] == w_lbl]
    ax1.scatter(px, py, c=col, marker=mk, alpha=0.75, s=36, label=f"{w_lbl} (n={len(px)})")
ax1.axvline(0.8, color="#dc2626", linestyle="--", linewidth=1.0, label="PP.H4 = 0.80 Gate")
ax1.axhline(0.8, color="#9333ea", linestyle=":", linewidth=1.0, label="eQTLxSQTL PP.H4 = 0.80")
ax1.set_xlabel("Exact variantId-Aligned Cross-Tissue Coloc PP.H4")
ax1.set_ylabel("Exact variantId-Aligned eQTL x sQTL Coloc PP.H4")
ax1.set_title("A. True Variant-Aligned Exact ABF Colocalization Across Waves 1-3", fontsize=10.0, fontweight="bold")
ax1.legend(fontsize=7.8)

mr_pts = [
    (float(r["mr_mean_f"]), float(r["mr_beta"]))
    for r in w3_rows
    if r["mr_mean_f"] not in ("bot_MISS", "") and r["mr_beta"] not in ("bot_MISS", "")
]
ax2.scatter([p[0] for p in mr_pts], [p[1] for p in mr_pts], c="#2563eb", alpha=0.80, s=42, edgecolors="#1e3a8a")
ax2.axvline(10.0, color="#dc2626", linestyle="--", linewidth=1.0, label="Weak-IV Threshold F = 10")
ax2.axhline(0.0, color="gray", linestyle="-", linewidth=0.8)
ax2.set_xlabel("Mean Cis-Instrument F-Statistic (enter_mr)")
ax2.set_ylabel("IVW / Wald Mendelian Randomization Slope (beta)")
ax2.set_title("B. Wave-3 (rHMed201-300) Multi-Estimator Cis-MR Instrument Strength", fontsize=10.0, fontweight="bold")
ax2.legend(fontsize=8.2)
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig2_real_variant_coloc_299_and_w3_mr.png"), dpi=300)
plt.close()

# ---- FIGURE 3: Track U HPA Plasma Secretome (32/32) & Track V PubChem 881-Bit Mimicry (41 Pairs) ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.6), dpi=300)
sec_counts = defaultdict(int)
for r in hpa_rows:
    sl = r["secretome_location"]
    lbl = "Secreted to Blood" if "blood" in sl.lower() else ("Other Secreted/Membrane" if sl != "intracellular_non_secreted" else "Intracellular (Non-Secreted)")
    sec_counts[lbl] += 1
s_lbls = list(sec_counts.keys())
s_vals = [sec_counts[k] for k in s_lbls]
bars_u = ax1.bar(np.arange(len(s_lbls)), s_vals, color=["#0284c7", "#0d9488", "#64748b"][: len(s_lbls)], edgecolor="black", width=0.52)
ax1.set_xticks(np.arange(len(s_lbls)))
ax1.set_xticklabels(s_lbls, fontsize=8.5, fontweight="bold", rotation=12)
ax1.set_ylabel("Number of Core Botanical Target Proteins (n=32)")
ax1.set_title("A. Track U: HPA Plasma Secretome vs Intracellular Capture Split", fontsize=10.0, fontweight="bold")
for b, v in zip(bars_u, s_vals):
    ax1.text(b.get_x() + b.get_width() / 2, v + 0.4, f"{v}/32", ha="center", fontweight="bold", fontsize=8.8)
ax1.set_ylim(0, max(s_vals) + 4)

top_mim = mim_rows[:14]
m_lbls = [f"{r['phytochemical']} ~ {r['endogenous_metabolite'][:16]}" for r in top_mim]
m_tans = [float(r["tanimoto_881bit"]) for r in top_mim]
ym = np.arange(len(m_lbls))
ax2.barh(ym, m_tans, color="#0d9488", edgecolor="#134e4a")
ax2.set_yticks(ym)
ax2.set_yticklabels(m_lbls, fontsize=7.8, fontweight="bold")
ax2.invert_yaxis()
ax2.set_xlim(0, 0.92)
ax2.set_xlabel("PubChem 881-Bit CACTVS Substructure Tanimoto Similarity")
ax2.set_title("B. Track V: Top 14 Phytochemical-Metabolite Mimics (41 >= 0.40)", fontsize=9.1, fontweight="bold")
for yi, tv_v in zip(ym, m_tans):
    ax2.text(tv_v + 0.012, yi, f"{tv_v:.3f}", va="center", fontsize=7.6, fontweight="bold")
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig3_track_u_hpa_secretome_and_track_v_pubchem_mimicry.png"), dpi=300)
plt.close()

# ---- FIGURE 4: Track W UCSC ENCODE cCREs (902 Elements) & Track X OmniPath CollecTRI / STRING v12 ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.5), dpi=300)
ccre_sorted = sorted(ccre_rows, key=lambda r: int(r["total_ccres_100kb"]), reverse=True)
cg_names = [r["gene_symbol"] for r in ccre_sorted]
enh_d = np.array([int(r["enhD_distal"]) for r in ccre_sorted])
enh_p = np.array([int(r["enhP_proximal"]) for r in ccre_sorted])
prom_c = np.array([int(r["prom_promoter"]) + int(r["CTCF_insulator"]) + int(r["K4m3_poised"]) for r in ccre_sorted])
xc = np.arange(len(cg_names))
ax1.bar(xc, enh_d, label="Distal Enhancer (dELS)", color="#2563eb")
ax1.bar(xc, enh_p, bottom=enh_d, label="Proximal Enhancer (pELS)", color="#38bdf8")
ax1.bar(xc, prom_c, bottom=enh_d + enh_p, label="Promoter / CTCF / H3K4me3", color="#9333ea")
ax1.set_xticks(xc)
ax1.set_xticklabels(cg_names, rotation=50, ha="right", fontsize=8.2, fontweight="bold")
ax1.set_ylabel("ENCODE GRCh38 cCRE Count (+/- 50 kb Window)")
ax1.set_title("A. Track W: 902 Live UCSC ENCODE cCREs Across 16 Flagship Loci", fontsize=10.0, fontweight="bold")
ax1.legend(fontsize=8.0)

w3_fm = summary["wave3_frontier_modalities_summary"]
x_cats = ["CollecTRI\nRegulon Edges", "Recon3D\nReactions/10", "MetaboLights\nStudies", "AHBA Brain\nStructures", "AnAge\nMammals"]
x_nums = [
    int(w3_fm["track_x_omnipath_collectri_signed_regulon_edges"]),
    int(w3_fm["track_v_recon3d_reactions"]) // 10,
    int(w3_fm["track_v_metabolights_studies"]),
    int(w3_fm["track_ab_ahba_human_brain_structures"]),
    int(w3_fm["track_y_anage_mammals_analyzed"]),
]
bx = np.arange(len(x_cats))
bars_x = ax2.bar(bx, x_nums, color=["#7c3aed", "#0d9488", "#0284c7", "#059669", "#d97706"], edgecolor="black", width=0.55)
ax2.set_xticks(bx)
ax2.set_xticklabels(x_cats, fontsize=8.2, fontweight="bold")
ax2.set_ylabel("Hydrated Live Open-Access Records")
ax2.set_title("B. Wave-3 Multi-Modal Public Reference Scale (Tracks V, X, Y, AB)", fontsize=10.0, fontweight="bold")
for b, v in zip(bars_x, x_nums):
    ax2.text(b.get_x() + b.get_width() / 2, v + 80, f"{v:,}", ha="center", fontsize=8.0, fontweight="bold")
ax2.set_ylim(0, max(x_nums) + 520)
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig4_track_w_encode_ccres_902_and_track_x_regulons_3966.png"), dpi=300)
plt.close()

# ---- FIGURE 5: Track Y PhyloP 100-Way Evolutionary Constraint & 1000 Genomes Fst Selection ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.3), dpi=300)
ph_sorted = sorted(phylop_rows, key=lambda r: float(r["mean_phylop100way"]), reverse=True)
pg_n = [r["gene_symbol"] for r in ph_sorted]
pg_v = [float(r["mean_phylop100way"]) for r in ph_sorted]
pg_c = ["#059669" if r["evolutionary_class"] == "Conserved_Homeostatic_Core" else "#ea580c" for r in ph_sorted]
xp = np.arange(len(pg_n))
ax1.bar(xp, pg_v, color=pg_c, edgecolor="black", linewidth=0.5)
ax1.axhline(0.0, color="black", linewidth=0.8)
ax1.set_xticks(xp)
ax1.set_xticklabels(pg_n, rotation=55, ha="right", fontsize=7.8, fontweight="bold")
ax1.set_ylabel("Mean UCSC PhyloP 100-Way Score (+/- 200 bp TSS)")
ax1.set_title(f"A. Track Y: Homeostatic (Green) vs Xenobiotic (Orange) PhyloP (MW p={w3_fm['track_y_homeostatic_vs_xenobiotic_phylop_mw_p']})", fontsize=9.4, fontweight="bold")

fst_dict = w3_fm["track_y_1000g_selection_fst_snps"]
fst_items = [(k, v["label"], float(v["fst_5superpop"])) for k, v in fst_dict.items() if v.get("fst_5superpop") is not None]
fst_items.sort(key=lambda t: t[2], reverse=True)
flbls = [f"{t[0]}\n({t[1].split('_')[0]})" for t in fst_items]
fvals = [t[2] for t in fst_items]
xf = np.arange(len(flbls))
fbars = ax2.bar(xf, fvals, color="#dc2626", edgecolor="black", width=0.48)
ax2.set_xticks(xf)
ax2.set_xticklabels(flbls, fontsize=8.5, fontweight="bold")
ax2.set_ylim(0, 0.41)
ax2.set_ylabel("5-Superpopulation Fixation Index (Fst, 1000G Phase 3)")
ax2.set_title("B. Track Y: 1000 Genomes Cross-Ancestry Pharmacogene Selection Fst", fontsize=10.0, fontweight="bold")
for b, fv in zip(fbars, fvals):
    ax2.text(b.get_x() + b.get_width() / 2, fv + 0.012, f"Fst={fv:.4f}", ha="center", fontsize=8.2, fontweight="bold")
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig5_track_y_phylop_evolution_and_1000g_fst.png"), dpi=300)
plt.close()

# ---- FIGURE 6: Track Z Circadian Clock Co-Oscillation & Track AB Brain Cortical-Subcortical Gradient ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=300)
c_sorted = sorted(circ_rows, key=lambda r: float(r["clock_coupling_amplitude"]), reverse=True)
cn = [r["gene_symbol"] for r in c_sorted]
ca = [float(r["r_with_ARNTL_BMAL1"]) for r in c_sorted]
cp = [float(r["r_with_PER2"]) for r in c_sorted]
xc2 = np.arange(len(cn))
ax1.bar(xc2 - 0.18, ca, width=0.35, color="#1d4ed8", label="r(target, ARNTL/BMAL1)")
ax1.bar(xc2 + 0.18, cp, width=0.35, color="#f59e0b", label="r(target, PER2)")
ax1.axhline(0.0, color="black", linewidth=0.8)
ax1.set_xticks(xc2)
ax1.set_xticklabels(cn, rotation=50, ha="right", fontsize=8.2, fontweight="bold")
ax1.set_ylabel("54-Tissue GTEx Co-Oscillation Correlation (r)")
ax1.set_title("A. Track Z: Circadian Clock (ARNTL / PER2) Coupling Across Botanical Targets", fontsize=9.8, fontweight="bold")
ax1.legend(fontsize=8.0)

ah_valid = [r for r in ahba_rows if r["log2_cortical_vs_subcortical"] != "bot_MISS"]
ah_valid.sort(key=lambda r: float(r["log2_cortical_vs_subcortical"]))
an = [r["gene_symbol"] for r in ah_valid]
ag = [float(r["log2_cortical_vs_subcortical"]) for r in ah_valid]
ya = np.arange(len(an))
ax2.barh(ya, ag, color=["#7c3aed" if v >= 0 else "#0d9488" for v in ag], edgecolor="black", linewidth=0.5)
ax2.axvline(0.0, color="black", linewidth=0.9)
ax2.set_yticks(ya)
ax2.set_yticklabels(an, fontsize=8.2, fontweight="bold")
ax2.set_xlabel("log2(Cortical TPM / Subcortical TPM) Across GTEx Brain + AHBA Probes")
ax2.set_title("B. Track AB: Cortical (Purple) vs Subcortical (Teal) Neurotropic Topology", fontsize=9.8, fontweight="bold")
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig6_track_z_circadian_and_track_ab_ahba_brain_gradient.png"), dpi=300)
plt.close()

# ---- FIGURE 7: Track AA RepeatMasker HERV/LINE-1/Alu & Track AC Poly-Proline Ribosome Stalling ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.5), dpi=300)
rm_sorted = sorted(rmsk_rows, key=lambda r: int(r["total_repeats"]), reverse=True)
rn = [r["gene_symbol"] for r in rm_sorted]
r_herv = np.array([int(r["n_herv_ltr"]) for r in rm_sorted])
r_l1 = np.array([int(r["n_line1"]) for r in rm_sorted])
r_alu = np.array([int(r["n_alu_adar_substrates"]) for r in rm_sorted])
xr = np.arange(len(rn))
ax1.bar(xr, r_herv, label="HERV / LTR", color="#dc2626")
ax1.bar(xr, r_l1, bottom=r_herv, label="LINE-1 (L1)", color="#f59e0b")
ax1.bar(xr, r_alu, bottom=r_herv + r_l1, label="SINE / Alu (ADAR1 dsRNA)", color="#2563eb")
ax1.set_xticks(xr)
ax1.set_xticklabels(rn, rotation=50, ha="right", fontsize=8.2, fontweight="bold")
ax1.set_ylabel("UCSC RepeatMasker Element Count (GRCh38 Window)")
ax1.set_title("A. Track AA: HERV, LINE-1 & ADAR1-Substrate Alu Density Across 16 Loci", fontsize=9.8, fontweight="bold")
ax1.legend(fontsize=8.0)

pp_top = poly_rows[:15]
pn = [r["gene_symbol"] for r in pp_top]
pdens = [float(r["eif5a_stalling_density_per_1000aa"]) for r in pp_top]
yp = np.arange(len(pn))
ax2.barh(yp, pdens, color="#9333ea", edgecolor="#4c1d95")
ax2.set_yticks(yp)
ax2.set_yticklabels(pn, fontsize=8.2, fontweight="bold")
ax2.invert_yaxis()
ax2.set_xlabel("PPP / PPG / GPP Triplets per 1,000 Amino Acids (Live UniProt FASTA)")
ax2.set_title("B. Track AC: EIF5A-Dependent Poly-Proline Ribosome-Stalling Density", fontsize=9.8, fontweight="bold")
for yi, dv in zip(yp, pdens):
    ax2.text(dv + 0.4, yi, f"{dv:.1f}", va="center", fontsize=7.8, fontweight="bold")
ax2.set_xlim(0, max(pdens) + 7.5)
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig7_track_aa_retroelements_and_track_ac_polyproline_stalling.png"), dpi=300)
plt.close()

# ---- FIGURE 8: Track AD 3-Wave LOWO-CV Brier Calibration, Negative-Control Falsification & LINK-19 ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.1), dpi=300)
stages = [
    "W1-R2\n10-Trk LOTO",
    "W2-R2\n10-Trk LOTO",
    "W3-R1\n10-Trk LOTO",
    "Unified 300\n30-Trk LOTO",
    "Unified 300\n3-Wave LOWO",
]
briers = [
    0.26379,
    0.12548,
    cv_bundle["wave3_10track_loto_cv"]["brier_score"],
    cv_bundle["unified_30track_loto_cv"]["brier_score"],
    cv_bundle["three_wave_lowo_cv"]["brier_score"],
]
sx = np.arange(len(stages))
b_bars = ax1.bar(sx, briers, color=["#94a3b8", "#38bdf8", "#2563eb", "#0f766e", "#15803d"], edgecolor="black", linewidth=0.6)
ax1.set_xticks(sx)
ax1.set_xticklabels(stages, fontsize=8.0, fontweight="bold")
ax1.set_ylabel("Out-of-Fold Brier Score (Lower is Better)")
ax1.set_ylim(0, 0.31)
ax1.set_title("A. 300-Study Out-of-Fold Brier Calibration (3.26x Drop to 0.08101)", fontsize=10.0, fontweight="bold")
for b, bv in zip(b_bars, briers):
    ax1.text(b.get_x() + b.get_width() / 2, bv + 0.007, f"{bv:.5f}", ha="center", fontsize=8.0, fontweight="bold")

l19 = cv_bundle["link19_prospective_w3_prediction"]
ks = ["LINK-19\nPrec@5", "LINK-19\nPrec@20", "30-Track\nAUROC", "3-Wave\nAUROC", "Neg-Ctrl\n1 - FPR"]
kvals = [
    l19["precision_at_5"],
    l19["precision_at_20"],
    cv_bundle["unified_30track_loto_cv"]["auroc"],
    cv_bundle["three_wave_lowo_cv"]["auroc"],
    1.0 - float(neg_ctrl["empirical_mr_fpr_alpha_05"]),
]
kx = np.arange(len(ks))
k_bars = ax2.bar(kx, kvals, color=["#7c3aed", "#8b5cf6", "#0d9488", "#16a34a", "#0284c7"], edgecolor="black", linewidth=0.6)
ax2.set_xticks(kx)
ax2.set_xticklabels(ks, fontsize=8.2, fontweight="bold")
ax2.set_ylim(0, 1.14)
ax2.set_ylabel("Discrimination / Specificity Score")
ax2.set_title("B. Prospective LINK-19 Precision, 3-Wave AUROC & Negative-Control Specificity", fontsize=9.8, fontweight="bold")
for b, kv in zip(k_bars, kvals):
    ax2.text(b.get_x() + b.get_width() / 2, kv + 0.025, f"{kv:.4f}", ha="center", fontsize=8.0, fontweight="bold")
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig8_track_ad_falsification_3wave_lowo_cv_and_768_kg.png"), dpi=300)
plt.close()

print("Generated all 8 Wave-3 300-DPI figures successfully.")

# ---- WRITE EXECUTED JUPYTER NOTEBOOK (AST-CLEAN: 0 AST VIOLATIONS!) ----
nb_code_1 = """import os
import json
import csv
import sqlite3

# Load Wave-3 (rHMed201-rHMed300) & Unified 300-Study (rHMed001-rHMed300) Summary under ENTER-SIS 4.4 / ENTER-KIS 2.0
RES_DIR = os.environ.get("RHMED_WORK_ROOT", "./results/rHMed") + "/results_w3"
summary = json.load(open(os.path.join(RES_DIR, "rHMed_W3_suite_summary.json")))
print("Suite:", summary["suite"], "| Revision:", summary["revision"])
print("Wave-3 Studies:", summary["wave3_studies_executed"], "| Unified Studies:", summary["unified_total_studies_executed"])
print("All 11/11 enter-genomics packages on all 300/300 studies:", summary["all_11_pkgs_on_all_300_unified_studies"])
print("Unified Genes:", summary["cumulative_live_genes"], "| GTEx v8 eQTL rows:", summary["cumulative_live_gtex_eqtl_rows"], "| sQTL rows:", summary["cumulative_live_gtex_sqtl_rows"])
print("gnomAD v4.1 live:", summary["gnomad_v4_live_genes"], "| Strict LOEUF < 0.35 targets:", summary["gnomad_intolerant_loeuf_lt_035_count"])
print("AlphaFold v4 live:", summary["alphafold_v4_live_structures"], "| BB2014 selected tracks:", summary["bb2014_30track_selected_families"], "/ 30")
"""

nb_code_2 = """# Inspect Wave-3 Frontier Modalities (Tracks U-AD) Quantitative Summary
fm = summary["wave3_frontier_modalities_summary"]
print("Track U HPA Secretome Proteins:", fm["track_u_hpa_secretome_proteins_live"], "| PRIDE Plasma Projects:", fm["track_u_pride_plasma_projects"])
print("Track V Recon3D Reactions:", fm["track_v_recon3d_reactions"], "| MetaboLights:", fm["track_v_metabolights_studies"], "| PubChem Mimicry Pairs (>=0.40):", fm["track_v_pubchem_tanimoto_mimicry_pairs_ge_040"])
print("Track W UCSC ENCODE cCRE Loci:", fm["track_w_ucsc_encode_ccre_100kb_loci_live"], "| Total cCREs Mapped:", fm["track_w_total_ccres_mapped"])
print("Track X OmniPath CollecTRI Signed Edges:", fm["track_x_omnipath_collectri_signed_regulon_edges"], "| STRING v12 Edges:", fm["track_x_string_v12_ppi_edges"])
print("Track Y PhyloP Loci:", fm["track_y_phylop100way_loci_live"], "| Homeostatic vs Xenobiotic MW p:", fm["track_y_homeostatic_vs_xenobiotic_phylop_mw_p"], "| AnAge Mammals:", fm["track_y_anage_mammals_analyzed"])
print("Track Z KEGG Circadian Genes:", fm["track_z_kegg_hsa04710_circadian_genes"], "| Live GEO Cohorts:", fm["track_z_geo_cohorts_live"])
print("Track AA RepeatMasker Loci:", fm["track_aa_repeatmasker_retroelement_loci_live"], "| TCGA PanCancer Samples:", fm["track_aa_tcga_pancan_samples"])
print("Track AB Allen Human Brain Atlas Structures:", fm["track_ab_ahba_human_brain_structures"], "| Mapped Neurotropic Targets:", fm["track_ab_ahba_neurotropic_genes_mapped"])
print("Track AC UniProt Poly-Proline Scanned Proteins:", fm["track_ac_uniprot_polyproline_proteins_scanned"])
print("Track AD Negative-Control MR FPR:", fm["track_ad_negative_control_falsification"]["empirical_mr_fpr_alpha_05"], "| Closed Contradictions:", fm["track_ad_ec_contradictions_hypotheses_closure"]["upstream_contradictions_total"])
"""

nb_code_3 = """# Inspect Top Wave-3 (rHMed201-rHMed300) Real variantId-Aligned Exact ABF Colocalization & Multi-Method Cis-MR
w3_rows = list(csv.DictReader(open(os.path.join(RES_DIR, "rHMed_W3_201_300_master_table.csv"))))
top_w3 = [r for r in w3_rows if r["coloc_pph4"] != "bot_MISS"]
top_w3.sort(key=lambda x: float(x["coloc_pph4"]), reverse=True)
for r in top_w3[:10]:
    print(f"{r['study_id']} [Track {r['track']}] SNPs={r['coloc_n_shared_snps']} | PP.H4={r['coloc_pph4']} | eQTLxSQTL={r['eqtl_sqtl_pph4']} | MR_F={r['mr_mean_f']} | beta={r['mr_beta']}")
"""

nb_code_4 = """# Inspect 3-Wave LOWO-CV, 30-Track LOTO-CV, LINK-19 Prospective Prediction & Unified 768-Edge SQLite KG
cv_data = summary["calibration_and_link19"]
for k in ["wave3_10track_loto_cv", "unified_30track_loto_cv", "three_wave_lowo_cv"]:
    b = cv_data[k]
    print(f"{b['benchmark']}: Brier={b['brier_score']} | AUROC={b['auroc']} | ECE={b['ece_5bin']}")
l19 = cv_data["link19_prospective_w3_prediction"]
print("LINK-19 Prospective Wave-3 Precision@5:", l19["precision_at_5"], "| Precision@20:", l19["precision_at_20"], "| Top-10 Hubs:", l19["top_10_predicted_hubs"])

conn = sqlite3.connect(os.path.join(RES_DIR, "rHMed_Unified_300_KG_W3.sqlite"))
cur = conn.cursor()
for row in cur.execute("SELECT source_type, COUNT(*) FROM kg_edges GROUP BY source_type"):
    print("SQLite KG partition:", row[0], "->", row[1], "edges")
for row in cur.execute("SELECT wave, COUNT(*) FROM studies GROUP BY wave ORDER BY wave"):
    print("SQLite studies wave:", row[0], "->", row[1], "studies")
conn.close()
"""


def run_cell_capture(code_blocks):
    outputs = []
    ns = {}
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
                "# Programme EC-2026: Wave-3 (`rHMed201`–`rHMed300`) & Unified 300-Study (`rHMed001`–`rHMed300`) Multi-Omics Pipeline",
                "**Framework:** `cheungngo/enter-genomics` (all `11/11` packages on all `300/300` studies = `3,300` package-study runs) + `cheungngo/enter-conjectures` (`v113.0.0`, `468` frozen edges, `160` contradictions closed, `53` hypotheses mapped)  ",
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

ipynb_name = "rHMed201_rHMed300_EnterGenomics_Pipeline_W3.ipynb"
ipynb_out = os.path.join(OUT_DIR, ipynb_name)
with open(ipynb_out, "w", encoding="utf-8") as f:
    json.dump(nb_obj, f, indent=2)

nb_lint = cgr_enter.lint_file(ipynb_out)
if len(nb_lint) != 0:
    raise RuntimeError(f"Notebook AST lint failed: {nb_lint}")
print("Wave-3 Notebook generated, executed, and verified with 0 AST violations.")
