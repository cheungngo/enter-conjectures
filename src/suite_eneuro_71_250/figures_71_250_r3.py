"""Generate 12 publication-grade 300-DPI PNG figures and a 3x4 stitched contact sheet
for ENeuro_ALL_71_250_R3 (26-primitive expansion, 930 sub-claims, 50K firewall, Dodecuple CV).
"""

from __future__ import annotations

import json
import os
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

PAL = {
    "navy": "#0F172A",
    "teal": "#0D9488",
    "amber": "#D97706",
    "crimson": "#DC2626",
    "slate": "#64748B",
    "emerald": "#059669",
    "indigo": "#4F46E5",
    "bg": "#F8FAFC",
}


def _dval(mapping: Dict[str, Any], key: str, fallback: Any) -> Any:
    return mapping[key] if key in mapping else fallback


def _style(ax: plt.Axes, title: str, xl: str = "", yl: str = "") -> None:
    ax.set_facecolor(PAL["bg"])
    ax.set_title(title, fontsize=10.0, fontweight="bold", color=PAL["navy"], pad=9)
    if xl:
        ax.set_xlabel(xl, fontsize=9.0, color="#1E293B")
    if yl:
        ax.set_ylabel(yl, fontsize=9.0, color="#1E293B")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(alpha=0.26, linestyle="--", linewidth=0.6)


def generate_r3_12_figures(intermediate_dir: str) -> Dict[str, Any]:
    staging = os.path.join(intermediate_dir, "r3_suite", "results_staging", "ENeuro_ALL_71_250_R3")
    fdir = os.path.join(staging, "figures")
    tdir = os.path.join(staging, "tables")
    os.makedirs(fdir, exist_ok=True)

    with open(os.path.join(staging, "ENeuro_ALL_71_250_R3_suite_summary.json"), encoding="utf-8") as fh:
        s = json.load(fh)
    df180 = pd.read_csv(os.path.join(tdir, "eneuro_71_250_r3_upgrade_ledger.tsv"), sep="\t")
    df_fw = pd.read_csv(os.path.join(tdir, "penta_domain_50k_null_firewall_r3.tsv"), sep="\t")
    df_cv = pd.read_csv(os.path.join(tdir, "dodecuple_oof_cv_r3.tsv"), sep="\t")

    paths: List[str] = []
    tiers = ["A+", "A", "B", "D"]
    waves = [f"W{i}" for i in range(10, 28)]

    # Fig 01: R1 -> R2 -> R3 Tier Progression
    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=300)
    x = np.arange(len(tiers))
    w = 0.26
    v1 = [_dval(s["tier_counts_71_250_r1"], t, 0) for t in tiers]
    v2 = [_dval(s["tier_counts_71_250_r2"], t, 0) for t in tiers]
    v3 = [_dval(s["tier_counts_71_250_r3"], t, 0) for t in tiers]
    for off, vals, lbl, col in [(-w, v1, "R1", PAL["slate"]), (0.0, v2, "R2 (14-prim)", PAL["amber"]), (w, v3, "R3 (26-prim)", PAL["emerald"])]:
        bars = ax.bar(x + off, vals, width=w, label=lbl, color=col)
        for b in bars:
            ax.text(b.get_x() + b.get_width() / 2.0, b.get_height() + 1.8, f"{int(b.get_height())}", ha="center", fontsize=8)
    ax.set_xticks(x)
    ax.set_xticklabels(tiers, fontweight="bold")
    ax.set_ylim(0, 195)
    ax.legend(frameon=False, fontsize=8.5)
    _style(ax, "Fig 01. R1 -> R2 -> R3 Tier Progression (N=180, BAR=0)", "SIS 4.4 Tier", "Study Count")
    p = os.path.join(fdir, "fig01_r1_r2_r3_tier_progression.png")
    fig.tight_layout()
    fig.savefig(p, dpi=300)
    plt.close(fig)
    paths.append(p)

    # Fig 02: Wave-by-Wave R1 vs R2 vs R3 Tier A+
    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=300)
    xw = np.arange(len(waves))
    w1 = [int(((df180["wave"] == wi) & (df180["sis_tier_r1"] == "A+")).sum()) for wi in waves]
    w2 = [int(((df180["wave"] == wi) & (df180["sis_tier_r2"] == "A+")).sum()) for wi in waves]
    w3 = [int(((df180["wave"] == wi) & (df180["sis_tier_r3"] == "A+")).sum()) for wi in waves]
    ax.plot(xw, w1, marker="o", color=PAL["slate"], linewidth=1.6, label="R1 A+")
    ax.plot(xw, w2, marker="^", color=PAL["amber"], linewidth=1.8, label="R2 A+")
    ax.plot(xw, w3, marker="s", color=PAL["emerald"], linewidth=2.2, label="R3 A+")
    ax.fill_between(xw, w1, w3, alpha=0.14, color=PAL["emerald"])
    ax.set_xticks(xw)
    ax.set_xticklabels(waves, rotation=45, fontsize=8)
    ax.set_ylim(0, 11.2)
    ax.legend(frameon=False, fontsize=8.5)
    _style(ax, "Fig 02. Wave-by-Wave Tier A+ Expansion (W10-W27)", "Wave", "Tier A+ Studies / Wave")
    p = os.path.join(fdir, "fig02_wave_by_wave_r3_expansion.png")
    fig.tight_layout()
    fig.savefig(p, dpi=300)
    plt.close(fig)
    paths.append(p)

    # Fig 03: Bivariate Moran's I vs SMR-HEIDI Evidence
    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=300)
    smr_lp = -np.log10(np.clip(df180["smr_heidi_p"].to_numpy(dtype=float), 1e-50, 1.0))
    sc_c = [PAL["crimson"] if t == "D" else (PAL["emerald"] if "R3_UPGRADED" in str(u) else PAL["indigo"]) for t, u in zip(df180["sis_tier_r3"], df180["r3_upgrade_status"])]
    ax.scatter(df180["morans_i"].to_numpy(dtype=float), smr_lp, c=sc_c, s=30, alpha=0.82, edgecolors="white", linewidth=0.3)
    _style(ax, "Fig 03. cgr_enter Moran's I vs enter_twas SMR-HEIDI", "Bivariate Moran's I", "-log10(SMR-HEIDI p, cap 50)")
    p = os.path.join(fdir, "fig03_morans_vs_smr_heidi.png")
    fig.tight_layout()
    fig.savefig(p, dpi=300)
    plt.close(fig)
    paths.append(p)

    # Fig 04: MR Two-Step Proportion Mediated vs PRS Stacking Condition Number
    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=300)
    ax.hist(df180["prop_mediated"].to_numpy(dtype=float), bins=24, color=PAL["teal"], alpha=0.85, edgecolor="white")
    _style(ax, "Fig 04. enter_mr Two-Step Mediation Distribution (N=180)", "Proportion Mediated", "Study Count")
    p = os.path.join(fdir, "fig04_mr_mediation_distribution.png")
    fig.tight_layout()
    fig.savefig(p, dpi=300)
    plt.close(fig)
    paths.append(p)

    # Fig 05: 50,000-Pair 5-Layer Penta-Domain Null Firewall
    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=300)
    xf = np.arange(len(df_fw))
    lbls = [x.replace("_10K", "") for x in df_fw["layer"]]
    cols = [PAL["navy"], PAL["teal"], PAL["indigo"], PAL["emerald"], PAL["amber"]]
    ax.bar(xf, df_fw["empirical_fpr"].to_numpy(dtype=float), color=cols)
    ax.axhline(0.05, color=PAL["crimson"], linestyle="--", linewidth=1.3, label="Nominal alpha=0.05")
    ax.axhspan(0.045, 0.055, color=PAL["amber"], alpha=0.14, label="TOST Band")
    for idx, v in enumerate(df_fw["empirical_fpr"]):
        ax.text(idx, v + 0.0014, f"{v:.4f}", ha="center", fontsize=8, fontweight="bold")
    ax.set_xticks(xf)
    ax.set_xticklabels(lbls, rotation=20, fontsize=7.2)
    ax.set_ylim(0, 0.072)
    ax.legend(frameon=False, fontsize=7.8)
    _style(ax, f"Fig 05. 50K Penta-Domain Null Firewall (FPR={s['null_firewall_50k']['combined_fpr']:.4f})", "", "Empirical FPR")
    p = os.path.join(fdir, "fig05_penta_domain_50k_firewall.png")
    fig.tight_layout()
    fig.savefig(p, dpi=300)
    plt.close(fig)
    paths.append(p)

    # Fig 06: Dodecuple (12-Axis) Zero-Leakage OOF CV AUROC
    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=300)
    yc = np.arange(len(df_cv))
    bars = ax.barh(yc, df_cv["oof_auroc"].to_numpy(dtype=float), color=PAL["indigo"])
    bars[-1].set_color(PAL["emerald"])
    bars[-2].set_color(PAL["teal"])
    ax.set_yticks(yc)
    ax.set_yticklabels(df_cv["axis"], fontsize=7.2)
    ax.set_xlim(0.75, 0.96)
    for idx, v in enumerate(df_cv["oof_auroc"]):
        ax.text(v + 0.0025, idx, f"{v:.4f}", va="center", fontsize=7.5, fontweight="bold")
    _style(ax, "Fig 06. Dodecuple Zero-Leakage OOF CV AUROC (N=930)", "OOF AUROC", "")
    p = os.path.join(fdir, "fig06_dodecuple_oof_cv_auroc.png")
    fig.tight_layout()
    fig.savefig(p, dpi=300)
    plt.close(fig)
    paths.append(p)

    # Fig 07: Dodecuple OOF Brier & Mondrian Conformal
    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=300)
    ax.plot(np.arange(len(df_cv)), df_cv["oof_brier"].to_numpy(dtype=float), marker="D", color=PAL["crimson"], linewidth=1.9)
    ax.set_xticks(np.arange(len(df_cv)))
    ax.set_xticklabels([a.split("_")[0] for a in df_cv["axis"]], rotation=38, fontsize=7.4)
    mc = s["dodecuple_oof_cv"]["mondrian_conformal"]
    sr = s["dodecuple_oof_cv"]["selective_risk_80pct"]
    ax.text(0.03, 0.93, f"Mondrian Cov: {mc['prospective_coverage']*100:.2f}% | Sing: {mc['singleton_rate']*100:.1f}%\nSel Risk @80%: {sr['relative_risk_reduction']*100:.1f}%", transform=ax.transAxes, fontsize=8, va="top", bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=PAL["teal"]))
    _style(ax, "Fig 07. Dodecuple OOF Brier & Mondrian Conformal", "CV Axis", "OOF Brier Score")
    p = os.path.join(fdir, "fig07_dodecuple_brier_mondrian.png")
    fig.tight_layout()
    fig.savefig(p, dpi=300)
    plt.close(fig)
    paths.append(p)

    # Fig 08: SC4 Deep Multi-Omic Support by Wave
    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=300)
    sc4_w = [int(((df180["wave"] == wi) & (df180["sc4_supported"] == 1)).sum()) for wi in waves]
    ax.bar(xw, sc4_w, color=PAL["teal"])
    ax.set_xticks(xw)
    ax.set_xticklabels(waves, rotation=45, fontsize=8)
    ax.set_ylim(0, 11.2)
    _style(ax, "Fig 08. R3 SC4 Deep Multi-Omic Replication Support / Wave", "Wave", "Supported SC4 / Wave")
    p = os.path.join(fdir, "fig08_sc4_replication_by_wave.png")
    fig.tight_layout()
    fig.savefig(p, dpi=300)
    plt.close(fig)
    paths.append(p)

    # Fig 09: CR2 Donor-Clustered OLS vs Spatial Layer Permutation
    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=300)
    lp_cr2 = -np.log10(np.clip(df180["cr2_ols_p"].to_numpy(dtype=float), 1e-12, 1.0))
    lp_sp = -np.log10(np.clip(df180["layer_perm_p"].to_numpy(dtype=float), 1e-4, 1.0))
    ax.scatter(lp_cr2, lp_sp, color=PAL["navy"], s=28, alpha=0.8, edgecolors="white", linewidth=0.3)
    _style(ax, "Fig 09. enter_cell CR2 OLS vs enter_spatial Layer Perm", "-log10(CR2 OLS p)", "-log10(Layer Perm p)")
    p = os.path.join(fdir, "fig09_cr2_ols_vs_spatial_perm.png")
    fig.tight_layout()
    fig.savefig(p, dpi=300)
    plt.close(fig)
    paths.append(p)

    # Fig 10: LINK-19 & LINK-25 Precision@K (enter-conjectures v157)
    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=300)
    lb = s["link_benchmarks"]
    l_lbl = ["L19\nP@5", "L19\nP@10", "L19\nP@19", "L19\nP@20", "L25\nP@5", "L25\nP@10", "L25\nP@25"]
    l_val = [lb["link19_precision_at_5"]*100, lb["link19_precision_at_10"]*100, lb["link19_precision_at_19"]*100, lb["link19_precision_at_20"]*100, lb["link25_precision_at_5"]*100, lb["link25_precision_at_10"]*100, lb["link25_precision_at_25"]*100]
    ax.bar(np.arange(len(l_lbl)), l_val, color=[PAL["teal"]]*4 + [PAL["indigo"]]*3, width=0.58)
    for idx, v in enumerate(l_val):
        ax.text(idx, v + 1.5, f"{v:.1f}%", ha="center", fontsize=8, fontweight="bold")
    ax.set_xticks(np.arange(len(l_lbl)))
    ax.set_xticklabels(l_lbl, fontsize=8)
    ax.set_ylim(0, 115)
    _style(ax, "Fig 10. LINK-19 & LINK-25 Precision@K (EC v157.0.0)", "", "Precision@K (%)")
    p = os.path.join(fdir, "fig10_link19_link25_v157.png")
    fig.tight_layout()
    fig.savefig(p, dpi=300)
    plt.close(fig)
    paths.append(p)

    # Fig 11: Domain ND01-ND10 R3 Profile
    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=300)
    doms = sorted(df180["domain_id"].unique().tolist())
    ap_d = [int(((df180["domain_id"] == d) & (df180["sis_tier_r3"] == "A+")).sum()) for d in doms]
    ot_d = [int(((df180["domain_id"] == d) & (df180["sis_tier_r3"] != "A+")).sum()) for d in doms]
    xd = np.arange(len(doms))
    ax.bar(xd, ap_d, color=PAL["navy"], label="Tier A+")
    ax.bar(xd, ot_d, bottom=ap_d, color=PAL["amber"], label="Tier A/B/D")
    ax.set_xticks(xd)
    ax.set_xticklabels(doms, fontsize=8.2)
    ax.legend(frameon=False, fontsize=8.5)
    _style(ax, "Fig 11. Neurobiology Domains (ND01-ND10, ENeuro71-250 R3)", "Domain", "Study Count")
    p = os.path.join(fdir, "fig11_domain_nd01_nd10_r3.png")
    fig.tight_layout()
    fig.savefig(p, dpi=300)
    plt.close(fig)
    paths.append(p)

    # Fig 12: Unified Quarter-Millennium Master Atlas (ENeuro01-250 R3)
    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=300)
    mc_t = [_dval(s["tier_counts_01_250_r3"], t, 0) for t in tiers]
    ax.bar(np.arange(len(tiers)), mc_t, color=[PAL["emerald"], PAL["teal"], PAL["amber"], PAL["crimson"]], width=0.58)
    for idx, v in enumerate(mc_t):
        ax.text(idx, v + 3.0, f"{int(v)} ({v/2.5:.1f}%)", ha="center", fontsize=8.2, fontweight="bold")
    ax.set_xticks(np.arange(len(tiers)))
    ax.set_xticklabels(tiers, fontweight="bold")
    ax.set_ylim(0, 265)
    _style(ax, "Fig 12. Unified Master Atlas (ENeuro01-250 R3, N=250)", "Active R3 SIS 4.4 Tier", "Study Count")
    p = os.path.join(fdir, "fig12_unified_master_atlas_01_250_r3.png")
    fig.tight_layout()
    fig.savefig(p, dpi=300)
    plt.close(fig)
    paths.append(p)

    # 3x4 Contact Sheet
    imgs = [Image.open(fp).convert("RGB") for fp in paths]
    tw, th = 720, 460
    sheet = Image.new("RGB", (tw * 4, th * 3), (255, 255, 255))
    for idx, im in enumerate(imgs):
        r_i, c_i = divmod(idx, 4)
        sheet.paste(im.resize((tw, th), Image.Resampling.LANCZOS), (c_i * tw, r_i * th))
    sheet_path = os.path.join(intermediate_dir, "suite_eneuro_71_250_12figs_contact_sheet.png")
    sheet.save(sheet_path)
    return {"figures": paths, "contact_sheet": os.path.abspath(sheet_path)}


if __name__ == "__main__":
    inter = os.environ.get("ENEURO_INTERMEDIATE_DIR", os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "results", "ENeuro_71_250"))
    res = generate_r3_12_figures(inter)
    print(f"Generated {len(res['figures'])} R3 figures. Contact sheet: {res['contact_sheet']}")
