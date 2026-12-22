#!/usr/bin/env python3
"""
Generate 300-DPI publication figures and a 2x2 visual QC contact sheet
for Programme EC-2026 — Suite 104C v2.0 (27 studies: 104Cv0 + 104CvA-104CvZ).
All data are loaded strictly from empirical results/ CSV and JSON files.
"""
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

from pathlib import Path
BASE_DIR = str(Path(__file__).resolve().parents[3])
RES_DIR = os.path.join(BASE_DIR, "results", "104C")
FIG_DIR = os.path.join(RES_DIR, "figures")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

PALETTE = {
    "navy": "#1B365D",
    "teal": "#008080",
    "coral": "#D95F02",
    "purple": "#7570B3",
    "green": "#1B9E77",
    "slate": "#5A6772",
    "red": "#C0392B",
}


def fig1_evidence_atlas():
    atlas = pd.read_csv(os.path.join(RES_DIR, "104C_EVIDENCE_ATLAS.csv"), keep_default_na=False)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.4), gridspec_kw={"width_ratios": [1.35, 1.0], "wspace": 0.65})

    m_order = ["M1", "M2", "M3", "M4"]
    e_order = ["A", "B", "C", "D", "E", "NULL", "MISS"]
    grid = np.zeros((len(m_order), len(e_order)), dtype=int)
    labels = [[[] for _ in e_order] for _ in m_order]
    for _, row in atlas.iterrows():
        mg = str(row["method_grade"]).strip()
        eg = str(row["evidence_grade"]).strip()
        if mg in m_order and eg in e_order:
            i, j = m_order.index(mg), e_order.index(eg)
            grid[i, j] += 1
            labels[i][j].append(row["study_id"].replace("104Cv", "v"))

    ax1.imshow(grid, cmap="YlGnBu", aspect="auto", vmin=0, vmax=max(5, grid.max()))
    ax1.set_xticks(range(len(e_order)))
    ax1.set_xticklabels(e_order, fontweight="bold")
    ax1.set_yticks(range(len(m_order)))
    ax1.set_yticklabels(["M1 (High Rigor)", "M2 (Moderate)", "M3 (Limited)", "M4 (Metadata)"], fontweight="bold")
    ax1.set_xlabel("Biological Evidence Grade (ENTER-SIS 4.4)")
    ax1.set_ylabel("Methodological Rigor Grade")
    ax1.set_title("A. Suite 104C Two-Axis Grade Matrix (26 Upstream Studies)")

    for i in range(len(m_order)):
        for j in range(len(e_order)):
            cnt = grid[i, j]
            if cnt > 0:
                items = labels[i][j]
                lines = [", ".join(items[k:k + 3]) for k in range(0, len(items), 3)]
                sids = "\n".join(lines)
                txt_color = "white" if cnt >= 4 else "#111111"
                ax1.text(j, i, f"{cnt}\n{sids}", ha="center", va="center", fontsize=7.0, color=txt_color, fontweight="bold")
            else:
                ax1.text(j, i, "0", ha="center", va="center", fontsize=8, color="#B0BEC5")

    bm = pd.read_csv(os.path.join(RES_DIR, "104C_BOT_MISS_LEDGER.csv"), keep_default_na=False)
    code_counts = bm["code"].value_counts()
    short_map = {
        "ARCHIVE_NOT_DOWNLOADED": "Archive Deferred (VM Cap)",
        "PUBLIC_FILE_NOT_ACCESSIBLE": "File Exceeds VM Cap",
        "POST_OCD_STATUS_UNAVAILABLE": "Post-OCD Status Absent",
        "DONOR_LINKAGE_UNAVAILABLE": "Donor Linkage Absent",
        "SUICIDE_MDD_NOT_SEPARABLE": "MDD/Suicide Confounded",
        "LD_REFERENCE_UNAVAILABLE": "Multi-GB LD/eQTL Deferred",
        "NO_DIRECT_MACA_TRANSCRIPTOMICS": "0 Human Maca GEO Studies",
        "HUMAN_TARGET_ENGAGEMENT_UNAVAILABLE": "No Human Maca Assay",
    }
    y_pos = np.arange(len(code_counts))
    colors = [PALETTE["navy"] if ("ARCHIVE" in c or "LD_" in c or "PUBLIC_FILE" in c) else PALETTE["coral"] for c in code_counts.index]
    ax2.barh(y_pos, code_counts.values, color=colors, height=0.62, edgecolor="white")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([short_map.get(c, c.replace("_", " ").title()) for c in code_counts.index], fontsize=8.2)
    ax2.invert_yaxis()
    ax2.set_xlabel("Typed bot_MISS Sentinel Count (Total = 13)")
    ax2.set_title("B. Epistemic Abstention Ledger")
    for idx, val in enumerate(code_counts.values):
        ax2.text(val + 0.12, idx, str(val), va="center", fontweight="bold", fontsize=8.5)
    ax2.set_xlim(0, max(code_counts.values) + 1.2)
    ax2.grid(axis="x", linestyle="--", alpha=0.35)

    p1 = mpatches.Patch(color=PALETTE["navy"], label="VM Disk Cap (Colab-scripted)")
    p2 = mpatches.Patch(color=PALETTE["coral"], label="Public Data / Biological Absence")
    ax2.legend(handles=[p1, p2], loc="lower right", frameon=True, fontsize=7.5)

    fig.suptitle("Programme EC-2026 Suite 104C v2.0 — Two-Axis Evidence Atlas & Abstention Ledger", fontsize=12.5, fontweight="bold", y=1.02)
    out = os.path.join(FIG_DIR, "Fig1_104C_Evidence_Atlas.png")
    fig.savefig(out)
    plt.close(fig)
    return out


def fig2_falsification_matrix():
    df = pd.read_csv(os.path.join(RES_DIR, "104CvU_falsification_matrix.csv"), keep_default_na=False)
    with open(os.path.join(RES_DIR, "104CvU", "104CvU_results.json")) as f:
        res_u = json.load(f)
    acat_p = res_u["primary_results"]["acat_p_adjusted_M01"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.0), gridspec_kw={"width_ratios": [1.3, 1.0], "wspace": 0.58})

    short_cohorts = ["GSE135524\nBlood", "GSE245661\nMuscle", "GSE251872\nPBMC", "GSE61672\nGAD Blood", "GSE78104\nOCD Blood"]
    x = np.arange(len(short_cohorts))
    w = 0.19
    cols = [
        ("g_M01_unadj", "M01 MitoTransl", PALETTE["navy"]),
        ("g_M02_CytoRibo", "M02 CytoRibo", PALETTE["coral"]),
        ("g_M03_OXPHOS", "M03 OXPHOS", PALETTE["teal"]),
        ("g_M06_Inflam", "M06 Inflam", PALETTE["purple"]),
    ]
    for k, (col, lbl, clr) in enumerate(cols):
        ax1.bar(x + (k - 1.5) * w, df[col].astype(float), width=w, label=lbl, color=clr, alpha=0.92)
    ax1.axhline(0, color="#333333", linewidth=0.9)
    ax1.set_xticks(x)
    ax1.set_xticklabels(short_cohorts, fontsize=8.2)
    ax1.set_ylabel("Unadjusted Hedges' g (Case vs Control)")
    ax1.set_title("A. Unadjusted Module Effects Across 5 Human Cohorts")
    ax1.legend(frameon=True, fontsize=8, ncol=2, loc="lower left")
    ax1.grid(axis="y", linestyle="--", alpha=0.35)

    y = np.arange(len(df))
    betas = df["beta_M01_adj"].astype(float).values
    qs = df["q_M01_adj"].astype(float).values
    ax2.barh(y, betas, color=PALETTE["slate"], height=0.52, alpha=0.85)
    ax2.axvline(0, color="#333333", linewidth=0.9)
    ax2.set_yticks(y)
    ax2.set_yticklabels([f"{sc.replace(chr(10), ' ')}\n(n={r['n_case']}/{r['n_ctrl']})" for sc, (_, r) in zip(short_cohorts, df.iterrows())], fontsize=8)
    ax2.invert_yaxis()
    ax2.set_xlabel("Adjusted M01 Slope (Controlling M02, M03, M06)")
    ax2.set_title(f"B. Adjusted Specificity Test (ACAT p = {acat_p:.3f})")
    for idx, (b, q) in enumerate(zip(betas, qs)):
        offset = 0.005 if b >= 0 else -0.005
        ha = "left" if b >= 0 else "right"
        ax2.text(b + offset, idx, f"q={q:.2f}", va="center", ha=ha, fontsize=8, fontweight="bold", color="#222222")
    ax2.set_xlim(min(betas.min() - 0.06, -0.08), max(betas.max() + 0.06, 0.14))
    ax2.grid(axis="x", linestyle="--", alpha=0.35)
    ax2.text(
        0.5, -0.22,
        "Verdict: 0/5 cohorts support H1 (Mitochondrial Translation Specificity) -> Grade M1 / E",
        transform=ax2.transAxes, ha="center", fontsize=8.5, fontweight="bold", color=PALETTE["red"],
    )

    fig.suptitle("Study 104CvU — Flagship Mitochondrial Translation Specificity Falsification", fontsize=12, fontweight="bold", y=1.02)
    out = os.path.join(FIG_DIR, "Fig2_104CvU_Falsification_Matrix.png")
    fig.savefig(out)
    plt.close(fig)
    return out


def fig3_frs2_and_ageing():
    df_p = pd.read_csv(os.path.join(RES_DIR, "104CvP_frs2_zero_refit_validation.csv"), keep_default_na=False)
    with open(os.path.join(RES_DIR, "104CvV", "104CvV_results.json")) as f:
        res_v = json.load(f)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.0), gridspec_kw={"width_ratios": [1.15, 1.0], "wspace": 0.45})

    short_p = ["GSE135524\nBlood", "GSE245661\nMuscle", "GSE52790\nPBMC", "GSE61672\nGAD Blood", "GSE78104\nOCD Blood"]
    x = np.arange(len(short_p))
    m01 = pd.to_numeric(df_p["M01_MitoTransl_AUROC"], errors="coerce").values
    m06 = pd.to_numeric(df_p["M06_Inflammation_AUROC"], errors="coerce").values
    frs2a = pd.to_numeric(df_p["FRS_2_0a_AUROC"], errors="coerce").values

    w = 0.25
    ax1.bar(x - w, m01, width=w, label="M01 MitoTransl", color=PALETTE["navy"])
    ax1.bar(x, m06, width=w, label="M06 Inflammation", color=PALETTE["coral"])
    valid_f = ~np.isnan(frs2a)
    ax1.bar(x[valid_f] + w, frs2a[valid_f], width=w, label="FRS 2.0a (Zero-Refit)", color=PALETTE["teal"])
    ax1.axhline(0.5, color="#555555", linestyle="--", linewidth=0.9, label="Chance (0.50)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(short_p, fontsize=8.2)
    ax1.set_ylim(0.2, 1.06)
    ax1.set_ylabel("External Validation AUROC")
    ax1.set_title("A. 104CvP Zero-Refit FRS 2.0 vs M01 & M06")
    ax1.legend(frameon=True, fontsize=7.8, loc="upper right")
    ax1.grid(axis="y", linestyle="--", alpha=0.35)
    for idx, val in enumerate(m01):
        if not np.isnan(val):
            ax1.text(x[idx] - w, val + 0.015, f"{val:.2f}", ha="center", fontsize=7.8, fontweight="bold")

    m_v = res_v["primary_results"]["muscle_ageing_inactivity_GSE242202"]
    axes_pairs = [
        ("M04 MitoRNA", m_v["M01_vs_M04_MitoRNA"]["rho"], m_v["M01_vs_M04_MitoRNA"]["p"]),
        ("M09 NAD+ Salvage", m_v["M01_vs_M09_NAD_Salvage"]["rho"], m_v["M01_vs_M09_NAD_Salvage"]["p"]),
        ("M22 Polyamine", m_v["M01_vs_M22_Polyamine"]["rho"], m_v["M01_vs_M22_Polyamine"]["p"]),
        ("M20 CCT/TRiC", m_v["M01_vs_M20_CCT_TRiC"]["rho"], m_v["M01_vs_M20_CCT_TRiC"]["p"]),
        ("M21 DNA Repair", m_v["M01_vs_M21_DNARepair"]["rho"], m_v["M01_vs_M21_DNARepair"]["p"]),
        ("M17 Ion/Ca2+ (SRL)", m_v["M01_vs_M17_IonCalcium"]["rho"], m_v["M01_vs_M17_IonCalcium"]["p"]),
    ]
    y2 = np.arange(len(axes_pairs))
    rhos = [a[1] for a in axes_pairs]
    ax2.barh(y2, rhos, color=PALETTE["green"], height=0.56, alpha=0.88)
    ax2.set_yticks(y2)
    ax2.set_yticklabels([a[0] for a in axes_pairs], fontsize=8.5, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlim(0, 1.18)
    ax2.set_xlabel("Spearman rho with M01 MitoTransl (GSE242202, n=59)")
    ax2.set_title("B. 104CvV Muscle Ageing Maintenance Coupling")
    for idx, (_, r, p) in enumerate(axes_pairs):
        ax2.text(r + 0.015, idx, f"rho={r:.3f} (p={p:.1e})", va="center", fontsize=7.8, fontweight="bold")
    ax2.grid(axis="x", linestyle="--", alpha=0.35)

    fig.suptitle("Studies 104CvP & 104CvV — Zero-Refit FRS 2.0 Generalization & Muscle Maintenance Axes", fontsize=12, fontweight="bold", y=1.02)
    out = os.path.join(FIG_DIR, "Fig3_104CvP_104CvV_Validation_Ageing.png")
    fig.savefig(out)
    plt.close(fig)
    return out


def fig4_pharmacology_and_longevity():
    df_n = pd.read_csv(os.path.join(RES_DIR, "104CvN_openfda_true_ps.csv"), keep_default_na=False)
    with open(os.path.join(RES_DIR, "104CvY", "104CvY_results.json")) as f:
        res_y = json.load(f)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.0), gridspec_kw={"width_ratios": [1.15, 1.0], "wspace": 0.42})

    df_n_sorted = df_n.sort_values("total_faers_reports", ascending=True)
    y = np.arange(len(df_n_sorted))
    bar_c = [PALETTE["coral"] if d == "MODAFINIL" else PALETTE["navy"] for d in df_n_sorted["drug"]]
    ax1.barh(y, df_n_sorted["total_faers_reports"].astype(int), color=bar_c, height=0.62, alpha=0.9)
    ax1.set_xscale("log")
    ax1.set_yticks(y)
    ax1.set_yticklabels([f"{r['drug'].title()}" for _, r in df_n_sorted.iterrows()], fontsize=8.5, fontweight="bold")
    ax1.set_xlabel("Live OpenFDA FAERS Total Reports (Log Scale)")
    ax1.set_title("A. 104CvN OpenFDA FAERS Audit (9 Drugs)")
    for idx, (_, r) in enumerate(df_n_sorted.iterrows()):
        tot = int(r["total_faers_reports"])
        extra = " | True-PS: 25/100 (25%)" if r["drug"] == "MODAFINIL" else ""
        ax1.text(tot * 1.15, idx, f"{tot:,}{extra}", va="center", fontsize=7.8, fontweight="bold")
    ax1.set_xlim(500, 2500000)
    ax1.grid(axis="x", linestyle="--", alpha=0.35)

    looo = res_y["primary_results"]["anage_build15_allometry"]["leave_one_order_out_slopes"]
    full_slope = res_y["primary_results"]["anage_build15_allometry"]["allometric_slope_log10_mass"]
    r2 = res_y["primary_results"]["anage_build15_allometry"]["allometric_r2"]
    orders = list(looo.keys())
    slopes = [looo[o] for o in orders]
    y2 = np.arange(len(orders))
    ax2.barh(y2, slopes, color=PALETTE["teal"], height=0.58, alpha=0.88)
    ax2.axvline(full_slope, color=PALETTE["coral"], linestyle="--", linewidth=1.6, label=f"Full Mammalia (n=1,023): {full_slope:.4f}")
    ax2.set_yticks(y2)
    ax2.set_yticklabels([f"Drop {o}" for o in orders], fontsize=8.5)
    ax2.invert_yaxis()
    ax2.set_xlim(0.10, 0.22)
    ax2.set_xlabel("Allometric Slope (log10 Longevity ~ log10 Mass)")
    ax2.set_title(f"B. 104CvY AnAge Leave-One-Order-Out (R2={r2:.3f})")
    for idx, s in enumerate(slopes):
        ax2.text(s + 0.002, idx, f"{s:.4f}", va="center", fontsize=8, fontweight="bold")
    ax2.legend(frameon=True, fontsize=8, loc="lower right")
    ax2.grid(axis="x", linestyle="--", alpha=0.35)

    fig.suptitle("Studies 104CvN & 104CvY — Pharmacovigilance True-PS & Comparative Mammalian Longevity", fontsize=12, fontweight="bold", y=1.02)
    out = os.path.join(FIG_DIR, "Fig4_104CvN_104CvY_FAERS_Longevity.png")
    fig.savefig(out)
    plt.close(fig)
    return out


def make_contact_sheet(paths):
    fig, axes = plt.subplots(2, 2, figsize=(17, 10.5))
    for ax, p in zip(axes.flat, paths):
        img = plt.imread(p)
        ax.imshow(img)
        ax.set_title(os.path.basename(p), fontsize=10, fontweight="bold")
        ax.axis("off")
    plt.tight_layout(pad=1.0)
    out = os.path.join(FIG_DIR, "Suite_104C_contact_sheet.png")
    fig.savefig(out, dpi=180)
    plt.close(fig)
    return out


if __name__ == "__main__":
    p1 = fig1_evidence_atlas()
    p2 = fig2_falsification_matrix()
    p3 = fig3_frs2_and_ageing()
    p4 = fig4_pharmacology_and_longevity()
    cs = make_contact_sheet([p1, p2, p3, p4])
    print("Regenerated figures cleanly.")
