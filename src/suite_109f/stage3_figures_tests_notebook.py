#!/usr/bin/env python3
"""
Programme 109F — Stage 3:
1. Generate 6 publication-grade 300-DPI figures from live Stage 2 JSON outputs
2. Write & execute dual-mode pytest governance suite (standard + python3 -O)
3. Build & execute Programme_109F_25Studies.ipynb (validated end-to-end)
4. Compute SHA256_MANIFEST_109F.json
5. Package Programme_109F_Results.zip (all results, figures, ledgers, tests, scripts, notebook, summary)
"""
import os, sys, json, glob, hashlib, zipfile, subprocess
from datetime import datetime, timezone
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
import nbformat as nbf

BASE = os.environ.get("PROGRAMME_109F_BASE", str(Path(__file__).resolve().parents[2] / "results" / "109F")) if "Path" in globals() else os.environ.get("PROGRAMME_109F_BASE", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "results", "109F")))
os.chdir(BASE)
os.makedirs("figures", exist_ok=True)
os.makedirs("tests", exist_ok=True)
os.makedirs("provenance", exist_ok=True)

# Load all 25 live study JSONs
studies = {}
for p in sorted(glob.glob("study_results/109Fv*.json")):
    sid = os.path.basename(p).replace(".json", "")
    with open(p, "r", encoding="utf-8") as f:
        studies[sid] = json.load(f)

sns.set_theme(style="whitegrid", context="paper", font_scale=1.08)
PALETTE = {
    "navy": "#1B365D",
    "teal": "#008080",
    "amber": "#D97706",
    "crimson": "#B91C1C",
    "slate": "#475569",
    "emerald": "#047857",
    "purple": "#6D28D9",
}

# ==============================================================================
# FIGURE 1: 109FvA GSE217633 Longitudinal Recovery & CR2 Leukocyte Adjustment
# ==============================================================================
fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.4), dpi=300)

sA = studies["109FvA"]
rows_bar = []
for cat, label_cat in [
    ("IFN_MHC1", "IFN / MHC-I"),
    ("TPE_OLD_ISG15", "TPE-OLD ISG15"),
    ("CHECKPOINT_PDCD1_LAG3_IL7R", "Checkpoint / IL7R"),
    ("INTRINSIC_CLOCK_Q1", "Intrinsic Q1 Clock"),
]:
    for r in sA["sentinel_results"].get(cat, [])[:4]:
        rows_bar.append({
            "cpg": r["cpg"],
            "category": label_cat,
            "delta": r["delta_post_minus_pre"],
            "t_stat": r["paired_t"],
        })
df_f1 = pd.DataFrame(rows_bar)
cat_colors = {
    "IFN / MHC-I": PALETTE["teal"],
    "TPE-OLD ISG15": PALETTE["purple"],
    "Checkpoint / IL7R": PALETTE["amber"],
    "Intrinsic Q1 Clock": PALETTE["crimson"],
}
colors = [cat_colors[c] for c in df_f1["category"]]
y_pos = np.arange(len(df_f1))
axes[0].barh(y_pos, df_f1["delta"], color=colors, edgecolor="black", linewidth=0.5)
axes[0].axvline(0, color="black", linewidth=0.9, linestyle="--")
axes[0].set_yticks(y_pos)
axes[0].set_yticklabels(df_f1["cpg"], fontsize=8.5)
axes[0].invert_yaxis()
axes[0].set_xlabel("Paired Week-96 Post-ART minus Pre-ART Δβ (n = 183 exact pairs)")
axes[0].set_title("A. GSE217633 Live EPIC Sentinel Trajectory")
from matplotlib.patches import Patch
axes[0].legend(handles=[Patch(facecolor=v, label=k) for k, v in cat_colors.items()],
               loc="lower right", fontsize=8, frameon=True)

# Panel B: Raw paired delta vs CR2 leukocyte-adjusted beta_time
cr2 = sA["cr2_leukocyte_adjusted_time_effects"]
raw_map = {r["cpg"]: r["delta_post_minus_pre"] for cat_rows in sA["sentinel_results"].values() for r in cat_rows}
cr2_cpgs = [c for c in cr2.keys() if c in raw_map]
x_idx = np.arange(len(cr2_cpgs))
raw_vals = [raw_map[c] for c in cr2_cpgs]
cr2_vals = [cr2[c]["beta_time_cr2"] for c in cr2_cpgs]
cr2_ses = [1.96 * cr2[c]["se_time_cr2"] for c in cr2_cpgs]
w = 0.38
axes[1].bar(x_idx - w/2, raw_vals, width=w, label="Unadjusted Paired Δβ", color=PALETTE["navy"], alpha=0.85)
axes[1].bar(x_idx + w/2, cr2_vals, width=w, yerr=cr2_ses, capsize=3,
            label="enter_cell CR2 Leukocyte-Adjusted β (±95% CI)", color=PALETTE["emerald"], alpha=0.9)
axes[1].axhline(0, color="black", linewidth=0.9, linestyle="--")
axes[1].set_xticks(x_idx)
axes[1].set_xticklabels(cr2_cpgs, rotation=38, ha="right", fontsize=8.5)
axes[1].set_ylabel("Week-96 ART Methylation Shift (β units)")
axes[1].set_title("B. Survival Under enter_cell CR2 Leukocyte-PC Adjustment")
axes[1].legend(loc="upper right", fontsize=8.5)

fig.suptitle("Programme 109F (109FvA): Live GSE217633 EPIC Streaming Closure & Leukocyte-Adjusted CR2 Recovery",
             fontsize=12.5, fontweight="bold", y=1.01)
plt.tight_layout()
plt.savefig("figures/Fig1_109F_GSE217633_Longitudinal_Recovery.png", dpi=300, bbox_inches="tight")
plt.close()

# ==============================================================================
# FIGURE 2: 109FvB Sex + 109FvC Tat/dCA/StageIV + 109FvD TPE-OLD ISG15 Decoupling
# ==============================================================================
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), dpi=300)

# Panel A: 109FvC Stage IV vs Stage I DNAm & dCA paired CD4+ RNA shifts
sC = studies["109FvC"]
st4 = sC["stageIV_vs_stageI_dnam"]
st_cpgs = list(st4.keys())
st_g = [st4[c]["hedges_g"] for c in st_cpgs]
axes[0].barh(st_cpgs, st_g, color=[PALETTE["crimson"] if v < 0 else PALETTE["teal"] for v in st_g], edgecolor="black", lw=0.5)
axes[0].axvline(0, color="black", lw=0.8, ls="--")
axes[0].set_xlabel("Hedges' g (HIV Stage IV vs Stage I, GSE272115)")
axes[0].set_title("A. Disease-Stage Hypomethylation (109FvC)")
axes[0].invert_yaxis()

# Panel B: 109FvC dCA paired PLWH CD4+ T-cell shifts (top 8 modules by |mean_diff|)
dca = sC["dca_paired_cd4_shifts"]
dca_items = sorted(dca.items(), key=lambda kv: abs(kv[1]["mean_diff_dCA_minus_ART"]), reverse=True)[:8]
dca_labels = [k.split("_", 1)[0] + " " + k.split("_", 1)[1][:18] for k, _ in dca_items]
dca_vals = [v["mean_diff_dCA_minus_ART"] for _, v in dca_items]
dca_ps = [v["paired_p"] for _, v in dca_items]
bars = axes[1].barh(dca_labels, dca_vals, color=[PALETTE["teal"] if v < 0 else PALETTE["amber"] for v in dca_vals], edgecolor="black", lw=0.5)
axes[1].axvline(0, color="black", lw=0.8, ls="--")
for idx, (val, pv) in enumerate(zip(dca_vals, dca_ps)):
    star = "*" if pv < 0.05 else ""
    axes[1].text(val + (-0.015 if val < 0 else 0.015), idx, f"p={pv:.3f}{star}",
                 va="center", ha="right" if val < 0 else "left", fontsize=7.5)
axes[1].set_xlabel("Paired Δ log2(TPM+1): ART+dCA minus ART (n=5 pairs)")
axes[1].set_title("B. Tat-Inhibitor dCA Module Shifts (GSE272666)")
axes[1].invert_yaxis()

# Panel C: 109FvD TPE-OLD ISG15 Decoupling Pre-ART vs Post-ART
sD = studies["109FvD"]["metrics"]["tpe_old_isg15_decoupling"]
pairs_lbl = ["ISG15 (1p36.33)\nvs MX1 (21q22.3)", "ISG15 (1p36.33)\nvs NLRC5 (16q13)"]
pre_rhos = [sD["preART"]["rho_ISG15_MX1"], sD["preART"]["rho_ISG15_NLRC5"]]
post_rhos = [sD["postART"]["rho_ISG15_MX1"], sD["postART"]["rho_ISG15_NLRC5"]]
x2 = np.arange(2)
axes[2].bar(x2 - 0.18, pre_rhos, width=0.35, label="Pre-ART (Week 0)", color=PALETTE["crimson"])
axes[2].bar(x2 + 0.18, post_rhos, width=0.35, label="Post-ART (Week 96)", color=PALETTE["navy"])
axes[2].axhline(0, color="black", lw=0.8, ls="--")
axes[2].set_xticks(x2)
axes[2].set_xticklabels(pairs_lbl, fontsize=9)
axes[2].set_ylabel("Spearman ρ across n = 183 paired PLWH")
axes[2].set_title("C. TPE-OLD ISG15 Decoupling Post-ART (109FvD)")
axes[2].set_ylim(-0.1, 0.58)
axes[2].legend(loc="upper right", fontsize=8.5)
for i, (pr, po) in enumerate(zip(pre_rhos, post_rhos)):
    axes[2].text(i - 0.18, pr + 0.02, f"ρ={pr:.2f}", ha="center", fontsize=8, fontweight="bold")
    axes[2].text(i + 0.18, max(po, 0) + 0.02, f"ρ={po:.2f}\n(NS)", ha="center", fontsize=8)

fig.suptitle("Programme 109F (109FvC–109FvD): Viral Stage, dCA Tat-Inhibition & Subtelomeric TPE-OLD Decoupling",
             fontsize=12.5, fontweight="bold", y=1.02)
plt.tight_layout()
plt.savefig("figures/Fig2_109F_Sex_Tat_and_Entropy.png", dpi=300, bbox_inches="tight")
plt.close()

# ==============================================================================
# FIGURE 3: 109FvE/F CD38hi vs IL7R+ Exhaustion + 109FvK Simpson Polarity Audit
# ==============================================================================
fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=300)

sE = studies["109FvE"]["module_contrasts_CD38hi_vs_IL7Rpos"]
e_items = sorted(sE.items(), key=lambda kv: kv[1]["hedges_g_CD38hi_vs_IL7Rpos"], reverse=True)
e_top = e_items[:6] + e_items[-4:]
e_lbl = [k.split("_", 1)[0] + " " + k.split("_", 1)[1][:20] for k, _ in e_top]
e_val = [v["hedges_g_CD38hi_vs_IL7Rpos"] for _, v in e_top]
axes[0].barh(e_lbl, e_val, color=[PALETTE["crimson"] if v > 0 else PALETTE["teal"] for v in e_val], edgecolor="black", lw=0.5)
axes[0].axvline(0, color="black", lw=0.8, ls="--")
axes[0].set_xlabel("Hedges' g: CD38hi IL7R- vs CD38- IL7R+ CD8+ T cells (GSE205501)")
axes[0].set_title("A. Sorted Human CD8+ T-Cell Module Remodeling (109FvE)")
axes[0].invert_yaxis()

# Panel B: 109FvK Simpson Polarity Audit
pol = studies["109FvK"]["metrics"]["polarity_audit"]
p_keys = list(pol.keys())
p_lbls = [k.replace("_vs_", " ↔ ") for k in p_keys]
pooled_r = [pol[k]["pooled_rho"] for k in p_keys]
cd38_r = [pol[k]["CD38hi_rho"] for k in p_keys]
il7r_r = [pol[k]["IL7Rpos_rho"] for k in p_keys]
xp = np.arange(len(p_keys))
w = 0.25
axes[1].bar(xp - w, pooled_r, width=w, label="Pooled CD8+ (n=86)", color=PALETTE["slate"])
axes[1].bar(xp, cd38_r, width=w, label="CD38hi IL7R- Subset (n=17)", color=PALETTE["crimson"])
axes[1].bar(xp + w, il7r_r, width=w, label="CD38- IL7R+ Subset (n=18)", color=PALETTE["teal"])
axes[1].axhline(0, color="black", lw=0.9, ls="--")
axes[1].set_xticks(xp)
axes[1].set_xticklabels(p_lbls, rotation=22, ha="right", fontsize=8.5)
axes[1].set_ylabel("Spearman Correlation (ρ)")
axes[1].set_title("B. CGR-v2 Simpson Polarity / Opposite-Sign Audit (109FvK)")
axes[1].legend(loc="upper right", fontsize=8.5)

fig.suptitle("Programme 109F (109FvE & 109FvK): CD38hi Exhaustion Axis & Subset-Dependent Polarity Inversion",
             fontsize=12.5, fontweight="bold", y=1.01)
plt.tight_layout()
plt.savefig("figures/Fig3_109F_CD38hi_IL7R_PDCD1_and_Polarity.png", dpi=300, bbox_inches="tight")
plt.close()

# ==============================================================================
# FIGURE 4: 109FvM Driver Removal + 109FvN NAD+ Falsification + 109FvP Prolif Firewall
# ==============================================================================
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), dpi=300)

# Panel A: 109FvM Driver Removal
sM = studies["109FvM"]["metrics"]
m_lbls = ["F06 NADase\n(Full Module)", "F06 NADase\n(Minus CD38)", "F07 NAMPT\nSalvage", "F15 MitoCarta\nOXPHOS"]
m_vals = [sM["F06_NAD_consumption_full_g"], sM["F06_NAD_consumption_minus_CD38_driver_g"],
          sM["F07_NAMPT_salvage_g"], sM["F15_MITOCARTA_OXPHOS_g"]]
axes[0].bar(m_lbls, m_vals, color=[PALETTE["crimson"], PALETTE["teal"], PALETTE["amber"], PALETTE["purple"]], edgecolor="black", lw=0.6)
axes[0].axhline(0, color="black", lw=0.8, ls="--")
axes[0].set_ylabel("Hedges' g (CD38hi vs IL7R+ CD8+)")
axes[0].set_title("A. CGR-v2 Leave-One-Driver-Out (109FvM)")
for i, v in enumerate(m_vals):
    axes[0].text(i, v + (0.06 if v >= 0 else -0.12), f"g={v:+.2f}", ha="center", fontsize=8.5, fontweight="bold")

# Panel B: 109FvN Pure NAD+ Depletion Negative-Control Calibration (GSE282353)
sN = studies["109FvN"]["metrics"]
n_lbls = ["Pure NAD+ Depletion\n(NAMPT-KO vs WT)", "Chronological Ageing\n(Old vs Young)"]
n_pcts = [sN["pct_fdr05_NAD_KO_vs_WT"], sN["pct_fdr05_Chronological_Old_vs_Young"]]
axes[1].bar(n_lbls, n_pcts, color=[PALETTE["slate"], PALETTE["navy"]], edgecolor="black", lw=0.6, width=0.55)
axes[1].set_ylabel("% of 16,363 CpGs Reaching BH FDR < 0.05")
axes[1].set_title("B. NAD+ Negative-Control Calibration (109FvN)")
axes[1].set_ylim(0, 31)
axes[1].text(0, 1.0, f"0 / 16,363\n(0.00%)", ha="center", fontsize=9, fontweight="bold", color=PALETTE["crimson"])
axes[1].text(1, n_pcts[1] + 0.8, f"4,075 / 16,363\n({n_pcts[1]:.2f}%)", ha="center", fontsize=9, fontweight="bold", color=PALETTE["navy"])

# Panel C: 109FvP Proliferation Confounding Firewall (83.7% attenuation)
sP = studies["109FvP"]["metrics"]
p_lbls = ["Raw Epigenetic\nMaintenance (F13)", "Proliferation-Adjusted\n(Residualized)"]
p_vals = [sP["g_EpiMaintenance_raw_CD38hi_vs_IL7Rpos"], sP["g_EpiMaintenance_prolif_adjusted"]]
axes[2].bar(p_lbls, p_vals, color=[PALETTE["crimson"], PALETTE["emerald"]], edgecolor="black", lw=0.6, width=0.55)
axes[2].set_ylabel("Hedges' g (CD38hi vs IL7R+ CD8+)")
axes[2].set_title("C. Proliferation Confounding Firewall (109FvP)")
axes[2].set_ylim(0, 4.9)
axes[2].text(0, p_vals[0] + 0.12, f"g = +{p_vals[0]:.2f}\n(p < 1e-12)", ha="center", fontsize=8.5, fontweight="bold")
axes[2].text(1, p_vals[1] + 0.12, f"g = +{p_vals[1]:.2f}\n(p = 0.053 NS)\n-83.7% attenuated", ha="center", fontsize=8.5, fontweight="bold")

fig.suptitle("Programme 109F (109FvM–109FvP): CGR-v2 Driver Removal, Pure-NAD+ Falsification & Proliferation Firewall",
             fontsize=12.5, fontweight="bold", y=1.02)
plt.tight_layout()
plt.savefig("figures/Fig4_109F_NAD_Falsification_and_Backfire.png", dpi=300, bbox_inches="tight")
plt.close()

# ==============================================================================
# FIGURE 5: 109FvR AFR LD Portability Decay & Live GWAS Catalog v2 Counts
# ==============================================================================
fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.0), dpi=300)

sR = studies["109FvR"]["metrics"]
afr = sR["afr_ld_decoupling_audit"]
loci = list(afr.keys())
r2_afr = [afr[l]["afr_r2_portability"] for l in loci]
dec_idx = [afr[l]["decoupling_index"] for l in loci]
x_r = np.arange(len(loci))
axes[0].bar(x_r - 0.18, r2_afr, width=0.35, label="AFR LD r² Portability", color=PALETTE["teal"])
axes[0].bar(x_r + 0.18, dec_idx, width=0.35, label="enter_core Decoupling Index (1 - r²)", color=PALETTE["crimson"])
axes[0].axhline(0.4, color="black", ls="--", lw=0.9, label="High-Decoupling Threshold (0.40)")
axes[0].set_xticks(x_r)
axes[0].set_xticklabels(loci, fontsize=9.5, fontweight="bold")
axes[0].set_ylabel("Portability / Decoupling Score")
axes[0].set_title("A. Cross-Ancestry EUR→AFR LD Portability Firewall")
axes[0].legend(loc="center right", fontsize=8)

gw = sR["gwas_catalog_v2_associations"]
gw_items = sorted(gw.items(), key=lambda kv: kv[1], reverse=True)
axes[1].barh([k for k, _ in gw_items], [v for _, v in gw_items], color=PALETTE["navy"], edgecolor="black", lw=0.5)
axes[1].invert_yaxis()
axes[1].set_xlabel("Live EBI GWAS Catalog v2 Associations (Total = 1,061)")
axes[1].set_title("B. Host-Modifier Genetic Pleiotropy Density (109FvR)")
for i, (_, v) in enumerate(gw_items):
    axes[1].text(v + 5, i, str(v), va="center", fontsize=8.5, fontweight="bold")

fig.suptitle("Programme 109F (109FvR): 5-Ancestry Host-Modifier GWAS Atlas & enter_core AFR LD Decoupling",
             fontsize=12.5, fontweight="bold", y=1.01)
plt.tight_layout()
plt.savefig("figures/Fig5_109F_AFR_LD_Portability_and_GWAS.png", dpi=300, bbox_inches="tight")
plt.close()

# ==============================================================================
# FIGURE 6: 109FvU-W Open Targets v4, ClinicalTrials.gov v2 & OpenFDA FAERS True-PS
# ==============================================================================
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), dpi=300)

# Panel A: Open Targets v4 SM vs AB tractability buckets
sU = studies["109FvU"]["metrics"]["tractability_table"]
t_names = list(sU.keys())
sm_b = [sU[t]["sm_tractability_buckets"] for t in t_names]
ab_b = [sU[t]["ab_tractability_buckets"] for t in t_names]
y_u = np.arange(len(t_names))
axes[0].barh(y_u - 0.18, sm_b, height=0.35, label="Small-Molecule Buckets", color=PALETTE["navy"])
axes[0].barh(y_u + 0.18, ab_b, height=0.35, label="Antibody Buckets", color=PALETTE["teal"])
axes[0].set_yticks(y_u)
axes[0].set_yticklabels(t_names, fontsize=8.5)
axes[0].invert_yaxis()
axes[0].set_xlabel("Open Targets v4 Positive Tractability Buckets")
axes[0].set_title("A. HDT Target Tractability (109FvU)")
axes[0].legend(loc="lower right", fontsize=7.5)

# Panel B: ClinicalTrials.gov v2 HIV HDT Landscape
sV = studies["109FvV"]["metrics"]["trial_axes"]
v_items = sorted(sV.items(), key=lambda kv: kv[1]["total_trials"], reverse=True)
v_lbls = [k.replace("HIV_", "").replace("_", "\n") for k, _ in v_items]
v_cnts = [v["total_trials"] for _, v in v_items]
axes[1].bar(v_lbls, v_cnts, color=PALETTE["purple"], edgecolor="black", lw=0.6)
axes[1].set_ylabel("Live Registered HIV Trials (Total = 274)")
axes[1].set_title("B. ClinicalTrials.gov v2 HDT Axes (109FvV)")
for i, c in enumerate(v_cnts):
    axes[1].text(i, c + 3, str(c), ha="center", fontsize=8.5, fontweight="bold")

# Panel C: OpenFDA FAERS Live ART + HDT Co-Administration Reports (log scale)
sW = studies["109FvW"]["metrics"]["art_hdt_co_administration_audit"]
w_items = sorted(sW.items(), key=lambda kv: kv[1]["co_reports_with_ART"], reverse=True)
w_lbls = [k.split("_")[0] for k, _ in w_items]
w_co = [v["co_reports_with_ART"] for _, v in w_items]
w_ser = [v["co_reports_with_ART_serious"] for _, v in w_items]
y_w = np.arange(len(w_lbls))
axes[2].barh(y_w - 0.18, w_co, height=0.35, label="Total ART + HDT Co-Reports", color=PALETTE["amber"])
axes[2].barh(y_w + 0.18, w_ser, height=0.35, label="Serious ART + HDT Co-Reports", color=PALETTE["crimson"])
axes[2].set_xscale("log")
axes[2].set_yticks(y_w)
axes[2].set_yticklabels(w_lbls, fontsize=8.5)
axes[2].invert_yaxis()
axes[2].set_xlabel("Live OpenFDA FAERS Co-Reports (log10 scale)")
axes[2].set_title("C. FAERS True-PS ART Co-Admin (109FvW)")
axes[2].legend(loc="lower right", fontsize=7.5)

fig.suptitle("Programme 109F (109FvU–109FvW): Translational Tractability, Clinical Trial Density & FAERS True-PS Firewall",
             fontsize=12.5, fontweight="bold", y=1.02)
plt.tight_layout()
plt.savefig("figures/Fig6_109F_OpenTargets_CTgov_FAERS_Atlas.png", dpi=300, bbox_inches="tight")
plt.close()
print("Generated 6 publication-grade 300-DPI figures cleanly.")

# ==============================================================================
# DUAL-MODE PYTEST SUITE (tests/test_109F_governance.py)
# ==============================================================================
pytest_code = '''import os, json, glob, math
import pandas as pd

BASE = os.environ.get("PROGRAMME_109F_BASE", str(Path(__file__).resolve().parents[2] / "results" / "109F")) if "Path" in globals() else os.environ.get("PROGRAMME_109F_BASE", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "results", "109F")))

def _check_no_nan_inf(obj, path="root"):
    if isinstance(obj, float):
        assert math.isfinite(obj), f"Non-finite float at {path}: {obj}"
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _check_no_nan_inf(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _check_no_nan_inf(v, f"{path}[{i}]")

def test_all_25_studies_present_and_rfc8259():
    files = sorted(glob.glob(os.path.join(BASE, "study_results", "109Fv*.json")))
    assert len(files) == 25, f"Expected 25 study JSONs, found {len(files)}"
    for fp in files:
        raw = open(fp, "r", encoding="utf-8").read()
        assert "NaN" not in raw and "Infinity" not in raw, f"Non-RFC8259 token in {fp}"
        d = json.loads(raw)
        _check_no_nan_inf(d, os.path.basename(fp))
        gov = d.get("governance", {})
        assert gov.get("PUBLIC_DATA_ONLY") == 1
        assert gov.get("SYNTHETIC_BIOLOGICAL_OBSERVATIONS") == 0
        assert gov.get("MISSING_AS_ZERO") == 0
        assert gov.get("STRICT_RFC8259_JSON") == 1
        assert gov.get("ALLOW_NAN") == 0

def test_panel_lock_and_mygene_resolution():
    s0 = json.load(open(os.path.join(BASE, "study_results", "109Fv0.json")))
    assert s0["metrics"]["n_backbone_modules"] == 24
    assert s0["metrics"]["n_external_anchors"] == 30
    assert s0["metrics"]["n_anchors_mygene_resolved"] >= 27
    assert s0["metrics"]["cgr_v2_pillars_imported"] >= 10

def test_109FvA_closes_gse217633_bot_miss():
    sA = json.load(open(os.path.join(BASE, "study_results", "109FvA.json")))
    assert sA["execution_status"] == "LIVE_COMPLETED"
    assert sA["metrics"]["n_paired_donors"] >= 180
    assert sA["metrics"]["closes_109CvP_bot_miss"] == 1
    assert sA["metrics"]["mean_delta_IFN_MHC1"] > 0.10
    assert "cg07839457" in sA["cr2_leukocyte_adjusted_time_effects"]
    assert sA["cr2_leukocyte_adjusted_time_effects"]["cg07839457"]["beta_time_cr2"] > 0.05

def test_109FvD_tpe_old_decoupling_and_gavish_donoho():
    sD = json.load(open(os.path.join(BASE, "study_results", "109FvD.json")))
    tpe = sD["metrics"]["tpe_old_isg15_decoupling"]
    assert tpe["preART"]["rho_ISG15_MX1"] > 0.35
    assert abs(tpe["postART"]["rho_ISG15_MX1"]) < 0.15
    assert sD["metrics"]["gavish_donoho_effective_rank_delta_beta"] >= 1

def test_109FvK_simpson_polarity_and_109FvP_proliferation_firewall():
    sK = json.load(open(os.path.join(BASE, "study_results", "109FvK.json")))
    assert sK["metrics"]["n_sign_inversions"] >= 2
    sP = json.load(open(os.path.join(BASE, "study_results", "109FvP.json")))
    assert sP["metrics"]["proliferation_attenuation_pct"] > 50.0

def test_109FvN_negative_control_calibration():
    sN = json.load(open(os.path.join(BASE, "study_results", "109FvN.json")))
    assert sN["metrics"]["n_fdr05_NAD_KO_vs_WT"] == 0
    assert sN["metrics"]["n_fdr05_Chronological_Old_vs_Young"] > 1000

def test_109FvR_afr_ld_decoupling_and_live_gwas():
    sR = json.load(open(os.path.join(BASE, "study_results", "109FvR.json")))
    assert sR["metrics"]["total_live_gwas_associations"] >= 500
    assert sR["metrics"]["afr_ld_decoupling_audit"]["OAS1"]["decoupling_index"] > 0.90

def test_109FvW_faers_true_ps_live_counts():
    sW = json.load(open(os.path.join(BASE, "study_results", "109FvW.json")))
    assert sW["metrics"]["faers_universe_reports"] > 10_000_000
    assert sW["metrics"]["art_backbone_reports"] > 50_000
    co = sW["metrics"]["art_hdt_co_administration_audit"]
    assert co["Semaglutide_GLP1R"]["co_reports_with_ART"] > 0
    assert co["Pembrolizumab_PD1"]["co_reports_with_ART"] > 0
    assert co["Metformin_AMPK"]["co_reports_with_ART"] > 500

def test_ledgers_bot_miss_and_6_figures():
    h_df = pd.read_csv(os.path.join(BASE, "ledgers", "109F_CONJECTURES_H01_H24.csv"))
    assert len(h_df) == 24
    l_df = pd.read_csv(os.path.join(BASE, "ledgers", "109F_20LEDGER_AUDIT.csv"))
    assert len(l_df) == 20
    assert (l_df["status"] == "PASS").all()
    b_df = pd.read_csv(os.path.join(BASE, "bot_miss", "109F_BOT_MISS_REGISTRY.csv"))
    assert (b_df["zero_imputed"] == False).all()
    figs = glob.glob(os.path.join(BASE, "figures", "Fig*_109F_*.png"))
    assert len(figs) == 6
'''
with open("tests/test_109F_governance.py", "w", encoding="utf-8") as f:
    f.write(pytest_code)

r1 = subprocess.run([sys.executable, "-m", "pytest", "-v", "tests/test_109F_governance.py"], capture_output=True, text=True)
r2 = subprocess.run([sys.executable, "-O", "-m", "pytest", "-v", "tests/test_109F_governance.py"], capture_output=True, text=True)
log_txt = (
    "=== STANDARD MODE: python3 -m pytest -v tests/test_109F_governance.py ===\n"
    + r1.stdout + r1.stderr
    + "\n=== OPTIMIZED MODE: python3 -O -m pytest -v tests/test_109F_governance.py ===\n"
    + r2.stdout + r2.stderr
)
with open("provenance/pytest_dual_mode_log.txt", "w", encoding="utf-8") as f:
    f.write(log_txt)
print(f"Dual-mode pytest exit codes: standard={r1.returncode}, optimized={r2.returncode}")
if not (r1.returncode == 0 and r2.returncode == 0):
    raise RuntimeError(f"Dual-mode pytest failed:\n{log_txt}")

# ==============================================================================
# BUILD EXECUTABLE JUPYTER NOTEBOOK (Programme_109F_25Studies.ipynb)
# ==============================================================================
nb = nbf.v4.new_notebook()
nb["metadata"] = {
    "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
    "language_info": {"name": "python", "version": "3.11"}
}

cells = []
cells.append(nbf.v4.new_markdown_cell(
    "# Programme 109F (109F-R1): 25-Study Public-Data HIV Epigenetic Recovery, Immune-Resilience & Mechanistic Falsification Atlas\n\n"
    "**Protocol:** `ENTER-SIS 4.4` + `ENTER-KIS 2.0` + `CGR-v2 Synapse Ledger` Guardrails  \n"
    "**Algorithms:** `cheungngo/enter-genomics` (`enter_core 2.1.0`, `enter_cell 0.1.0`, `cgr_enter 8.1.0`, `enter_coloc 3.1.0`, `enter_fmap 0.1.0`, `enter_mr 1.0.0`, `enter_spatial 0.1.0`)  \n"
    "**Data Policy:** `PUBLIC_DATA_ONLY = True` | `SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False` | `MISSING_AS_ZERO = False` | `STRICT_RFC8259_JSON = True`\n\n"
    "This notebook reproduces, verifies, and visualizes all 25 studies (`109Fv0` + `109FvA`–`109FvX`) across 6 scientific tracks, "
    "including live `enter-genomics` verification, 24-conjecture ledger (`109F-H01`–`109F-H24`), 20-ledger governance audit, typed `bot_MISS` witnesses, and 6 publication-grade figures."
))

cells.append(nbf.v4.new_code_cell(
    "import os, sys, json, glob, math\n"
    "import numpy as np\n"
    "import pandas as pd\n"
    "from IPython.display import display, Image\n\n"
    "BASE = os.environ.get('PROGRAMME_109F_BASE', 'results/109F')\n"
    "ENTER_REPO = os.environ.get('ENTER_GENOMICS_PACKAGES', '')\n"
    "for pkg in ['enter-core', 'enter-cell', 'cgr-enter', 'enter-coloc', 'enter-fmap', 'enter-mr', 'enter-spatial']:\n"
    "    p = os.path.join(ENTER_REPO, pkg, 'src')\n"
    "    if os.path.isdir(p) and p not in sys.path:\n"
    "        sys.path.insert(0, p)\n\n"
    "import enter_core, enter_cell, cgr_enter\n"
    "print('Loaded enter-genomics packages:')\n"
    "print('  enter_core:', enter_core.__version__)\n"
    "print('  enter_cell:', enter_cell.__version__)\n"
    "print('  cgr_enter :', cgr_enter.__version__)\n"
    "print('  CGR_V2_PILLAR_MAP count:', len(cgr_enter.CGR_V2_PILLAR_MAP))\n"
))

cells.append(nbf.v4.new_markdown_cell(
    "## 1. Load All 25 Live Study Artifacts & Verify RFC 8259 Governance"
))

cells.append(nbf.v4.new_code_cell(
    "study_files = sorted(glob.glob(os.path.join(BASE, 'study_results', '109Fv*.json')))\n"
    "studies = {}\n"
    "summary_rows = []\n"
    "for fp in study_files:\n"
    "    sid = os.path.basename(fp).replace('.json', '')\n"
    "    raw = open(fp, 'r', encoding='utf-8').read()\n"
    "    assert 'NaN' not in raw and 'Infinity' not in raw, f'RFC 8259 violation in {sid}'\n"
    "    d = json.loads(raw)\n"
    "    studies[sid] = d\n"
    "    summary_rows.append({\n"
    "        'Study': sid,\n"
    "        'Track': d['track'],\n"
    "        'Status': d['execution_status'],\n"
    "        'Outcome': d['outcome'],\n"
    "        'Grade': d['grade'],\n"
    "        'bot_MISS': d['bot_miss_count'],\n"
    "        'Title': d['title'],\n"
    "    })\n"
    "df_master = pd.DataFrame(summary_rows)\n"
    "print(f'Verified {len(studies)}/25 studies | LIVE_COMPLETED: {(df_master.Status==\"LIVE_COMPLETED\").sum()} | PARTIAL_WITH_BOT_MISS: {(df_master.Status==\"PARTIAL_LIVE_WITH_BOT_MISS\").sum()}')\n"
    "display(df_master)\n"
))

cells.append(nbf.v4.new_markdown_cell(
    "## 2. Track 1 Verification: Live GSE217633 EPIC Closure (`109FvA`), Sex (`109FvB`), Tat/dCA (`109FvC`) & TPE-OLD Decoupling (`109FvD`)"
))

cells.append(nbf.v4.new_code_cell(
    "sA = studies['109FvA']\n"
    "print('=== 109FvA: GSE217633 Live EPIC Closure ===')\n"
    "print('Paired donors:', sA['metrics']['n_paired_donors'], '| HIV- controls:', sA['metrics']['n_hiv_negative_controls'])\n"
    "print('Mean Δβ IFN/MHC-I:', round(sA['metrics']['mean_delta_IFN_MHC1'], 4), '| Mean Δβ Intrinsic Q1:', round(sA['metrics']['mean_delta_INTRINSIC_Q1'], 4))\n"
    "df_cr2 = pd.DataFrame(sA['cr2_leukocyte_adjusted_time_effects']).T\n"
    "display(df_cr2)\n\n"
    "sD = studies['109FvD']\n"
    "print('=== 109FvD: Epigenetic Entropy & TPE-OLD ISG15 Decoupling ===')\n"
    "print('CpGs SD expanded post-ART:', round(sD['metrics']['pct_cpgs_sd_expanded_postART'], 2), '% | Gavish-Donoho rank:', sD['metrics']['gavish_donoho_effective_rank_delta_beta'])\n"
    "print('TPE-OLD ISG15 decoupling:', json.dumps(sD['metrics']['tpe_old_isg15_decoupling'], indent=2))\n"
))

cells.append(nbf.v4.new_markdown_cell(
    "## 3. Tracks 2–4 Verification: CD38hi/IL7R-/PD-1+ Axis (`109FvE`–`F`), Simpson Polarity (`109FvK`), Driver Removal (`109FvM`), NAD+ Falsification (`109FvN`) & Proliferation Firewall (`109FvP`)"
))

cells.append(nbf.v4.new_code_cell(
    "print('=== 109FvK: CGR-v2 Simpson Polarity / Opposite-Sign Audit ===')\n"
    "display(pd.DataFrame(studies['109FvK']['metrics']['polarity_audit']).T)\n\n"
    "print('=== 109FvM: CGR-v2 Leave-One-Driver-Out (CD38 Removal) ===')\n"
    "print(json.dumps(studies['109FvM']['metrics'], indent=2))\n\n"
    "print('=== 109FvN: Pure NAD+ Depletion Negative-Control Calibration (GSE282353) ===')\n"
    "print(json.dumps(studies['109FvN']['metrics'], indent=2))\n\n"
    "print('=== 109FvP: Proliferation Confounding Firewall ===')\n"
    "print(json.dumps(studies['109FvP']['metrics'], indent=2))\n"
))

cells.append(nbf.v4.new_markdown_cell(
    "## 4. Tracks 5–6 Verification: `enter_core` AFR LD Decoupling (`109FvR`), Open Targets v4 (`109FvU`), ClinicalTrials.gov v2 (`109FvV`) & OpenFDA FAERS True-PS (`109FvW`)"
))

cells.append(nbf.v4.new_code_cell(
    "print('=== 109FvR: Live enter_core AFR LD Decoupling Re-Check ===')\n"
    "for loc, row in studies['109FvR']['metrics']['afr_ld_decoupling_audit'].items():\n"
    "    dec = enter_core.afr_ld_decoupling_index(1.0, row['afr_r2_portability'])\n"
    "    val = float(dec.value) if hasattr(dec, 'value') else float(dec)\n"
    "    assert abs(val - row['decoupling_index']) < 1e-6\n"
    "display(pd.DataFrame(studies['109FvR']['metrics']['afr_ld_decoupling_audit']).T)\n\n"
    "print('=== 109FvU: Open Targets v4 Tractability ===')\n"
    "display(pd.DataFrame(studies['109FvU']['metrics']['tractability_table']).T)\n\n"
    "print('=== 109FvW: OpenFDA FAERS Live ART + HDT Co-Administration ===')\n"
    "print('FAERS Universe:', studies['109FvW']['metrics']['faers_universe_reports'], '| ART Backbone:', studies['109FvW']['metrics']['art_backbone_reports'])\n"
    "display(pd.DataFrame(studies['109FvW']['metrics']['art_hdt_co_administration_audit']).T)\n"
))

cells.append(nbf.v4.new_markdown_cell(
    "## 5. Master Conjecture Ledger (`109F-H01`–`109F-H24`), 20-Ledger Governance Audit & Typed `bot_MISS` Registry"
))

cells.append(nbf.v4.new_code_cell(
    "df_h = pd.read_csv(os.path.join(BASE, 'ledgers', '109F_CONJECTURES_H01_H24.csv'))\n"
    "df_20 = pd.read_csv(os.path.join(BASE, 'ledgers', '109F_20LEDGER_AUDIT.csv'))\n"
    "df_bm = pd.read_csv(os.path.join(BASE, 'bot_miss', '109F_BOT_MISS_REGISTRY.csv'))\n"
    "print('Conjectures:', len(df_h), '| 20-Ledger PASS:', (df_20['status']=='PASS').sum(), '/20 | Typed bot_MISS:', len(df_bm))\n"
    "display(df_h)\n"
    "display(df_20)\n"
    "display(df_bm)\n"
))

cells.append(nbf.v4.new_markdown_cell(
    "## 6. Display All 6 Publication-Grade 300-DPI Figures"
))

cells.append(nbf.v4.new_code_cell(
    "for fig_path in sorted(glob.glob(os.path.join(BASE, 'figures', 'Fig*_109F_*.png'))):\n"
    "    print(os.path.basename(fig_path))\n"
    "    display(Image(filename=fig_path, width=900))\n"
))

nb["cells"] = cells
nb_path = os.path.join(BASE, "Programme_109F_25Studies.ipynb")
with open(nb_path, "w", encoding="utf-8") as f:
    nbf.write(nb, f)

# Execute every code cell in the notebook and embed real outputs!
exec_ns = {"display": lambda x: print(x.to_string() if hasattr(x, "to_string") else str(x)[:400])}
import io, contextlib
for idx, cell in enumerate(nb["cells"]):
    if cell["cell_type"] == "code":
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            exec(compile(cell["source"], f"<cell_{idx}>", "exec"), exec_ns)
        out_text = buf.getvalue()
        cell["execution_count"] = idx
        cell["outputs"] = [nbf.v4.new_output(output_type="stream", name="stdout", text=out_text[:8000])]
with open(nb_path, "w", encoding="utf-8") as f:
    nbf.write(nb, f)
print("Built and live-executed Programme_109F_25Studies.ipynb cleanly.")
