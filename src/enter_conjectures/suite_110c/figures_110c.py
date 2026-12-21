"""Generate 300-DPI publication figures for Programme EC-2026 Suite 110C from exported numerical outputs."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def generate_all_figures(out_dir: Path) -> List[str]:
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    tables_dir = out_dir / "tables"
    generated: List[str] = []

    plt.rcParams.update({
        "font.size": 9,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 300,
    })

    # Fig 01: 110CvA GPR139 GTEx v10 Brain Region Specificity
    ld_a = json.loads((out_dir / "110CvA_ledger.json").read_text())
    br_tpm = ld_a.get("gpr139_brain_tpm_by_region", {})
    if br_tpm:
        items = sorted(br_tpm.items(), key=lambda x: x[1], reverse=True)
        labels = [k for k, _ in items]
        vals = [v for _, v in items]
        fig, ax = plt.subplots(figsize=(7.5, 4.5))
        colors = ["#0B5563" if v == max(vals) else "#4B8B9B" for v in vals]
        ax.barh(labels[::-1], vals[::-1], color=colors[::-1])
        ax.set_xlabel("Median TPM (GTEx v10)")
        ax.set_title("110CvA: GPR139 Expression Across 13 Human Brain Regions (GTEx v10)")
        fig.tight_layout()
        p = fig_dir / "fig01_110CvA_gpr139_brain_gtex_v10.png"
        fig.savefig(p, dpi=300)
        plt.close(fig)
        generated.append(p.name)

    # Fig 02: 110CvB GSE25453 Within-Patient Paired Spiking vs Non-Spiking Delta S
    p_b = tables_dir / "110CvB_gse25453_paired_patients.csv"
    if p_b.exists():
        dfb = pd.read_csv(p_b)
        fig, ax = plt.subplots(figsize=(7.0, 4.2))
        cols = ["#C0392B" if v > 0 else "#2471A3" for v in dfb["delta_S"]]
        ax.bar(dfb["patient_title"], dfb["delta_S"], color=cols, edgecolor="#222222", linewidth=0.6)
        ax.axhline(0, color="#333333", linewidth=0.9, linestyle="--")
        ax.axhline(dfb["delta_S"].mean(), color="#111111", linewidth=1.2, label=f"Mean ΔS = {dfb['delta_S'].mean():.3f}")
        ax.set_ylabel("Within-Patient ΔS = ΔZ(Exc) − ΔZ(K+)")
        ax.set_title("110CvB: GSE25453 Paired Surgical Cortex Excitation/K+ Contrast (n=10)")
        ax.legend(frameon=False)
        plt.xticks(rotation=35, ha="right")
        fig.tight_layout()
        p = fig_dir / "fig02_110CvB_paired_epilepsy_gse25453.png"
        fig.savefig(p, dpi=300)
        plt.close(fig)
        generated.append(p.name)

    # Fig 03: 110CvC Nuclear Maintenance Across Human Brain & Muscle Aging + AD
    p_c_mus = tables_dir / "110CvC_gse167186_muscle_aging.csv"
    p_c_ad = tables_dir / "110CvC_gse125583_ad_de.csv"
    if p_c_mus.exists() and p_c_ad.exists():
        dm = pd.read_csv(p_c_mus)
        da = pd.read_csv(p_c_ad)
        fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.2))
        axes[0].barh(dm["module"], dm["age_slope_per_decade"], xerr=1.96 * dm["se_per_decade"], color="#1F618D", capsize=3)
        axes[0].axvline(0, color="#333", lw=0.8, ls="--")
        axes[0].set_xlabel("Age Slope (Z / decade, 95% CI)")
        axes[0].set_title("GSE167186 Skeletal Muscle Aging")
        axes[1].barh(da["module"], da["hedges_g_AD_vs_CTRL"], xerr=1.96 * da["se_g"], color="#8E44AD", capsize=3)
        axes[1].axvline(0, color="#333", lw=0.8, ls="--")
        axes[1].set_xlabel("Hedges' g (AD vs Control, 95% CI)")
        axes[1].set_title("GSE125583 AD Fusiform Gyrus (n=289)")
        fig.suptitle("110CvC: Nuclear-Envelope & Nuclear-Pore Maintenance Modules", fontweight="bold")
        fig.tight_layout()
        p = fig_dir / "fig03_110CvC_nuclear_maintenance.png"
        fig.savefig(p, dpi=300)
        plt.close(fig)
        generated.append(p.name)

    # Fig 04: 110CvF GSE310344 Repeated Disuse Molecular Memory
    p_f = tables_dir / "110CvF_gse310344_paired_disuse.csv"
    if p_f.exists():
        dff = pd.read_csv(p_f)
        sub = dff[dff["contrast"].isin(["Delta1_Atrophy1_vs_Base", "Delta2_Atrophy2_vs_Recov", "MemoryContrast_D2_minus_D1"])]
        fig, ax = plt.subplots(figsize=(8.0, 4.4))
        mods = list(sub["module"].unique())
        conts = ["Delta1_Atrophy1_vs_Base", "Delta2_Atrophy2_vs_Recov", "MemoryContrast_D2_minus_D1"]
        x = np.arange(len(mods))
        w = 0.25
        clrs = ["#2E86C1", "#D35400", "#16A085"]
        for i, c in enumerate(conts):
            vals = [sub[(sub["module"] == m) & (sub["contrast"] == c)]["mean_delta"].values[0] for m in mods]
            ax.bar(x + (i - 1) * w, vals, width=w, label=c.replace("_", " "), color=clrs[i])
        ax.axhline(0, color="#333", lw=0.8, ls="--")
        ax.set_xticks(x)
        ax.set_xticklabels(mods)
        ax.set_ylabel("Donor-Paired Mean ΔZ (n=9)")
        ax.set_title("110CvF: GSE310344 Repeated Muscle Disuse & Molecular Memory (2^9=512 Exact)")
        ax.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        p = fig_dir / "fig04_110CvF_disuse_memory.png"
        fig.savefig(p, dpi=300)
        plt.close(fig)
        generated.append(p.name)

    # Fig 05: 110CvG Pan-Mammalian Allometry & Longevity
    p_g = tables_dir / "110CvG_mammalian_anage_refseq_merged.csv"
    if p_g.exists():
        dfg = pd.read_csv(p_g)
        fig, ax = plt.subplots(figsize=(7.2, 4.6))
        top_ords = dfg["Order"].value_counts().head(6).index.tolist()
        palette = ["#1B4F72", "#B03A2E", "#196F3D", "#7D3C98", "#D68910", "#117A65", "#7F8C8D"]
        for i, ord_name in enumerate(top_ords + ["Other"]):
            sub = dfg[dfg["Order"] == ord_name] if ord_name != "Other" else dfg[~dfg["Order"].isin(top_ords)]
            if not sub.empty:
                ax.scatter(sub["log10_mass"], sub["log10_lifespan"], s=28, alpha=0.8, color=palette[i], label=f"{ord_name} (n={len(sub)})")
        ax.set_xlabel("log10(Adult Body Mass, g)")
        ax.set_ylabel("log10(Maximum Lifespan, yrs)")
        ax.set_title(f"110CvG: Pan-Mammalian Allometry (AnAge × NCBI RefSeq, n={len(dfg)} species)")
        ax.legend(frameon=False, fontsize=7.5, loc="lower right")
        fig.tight_layout()
        p = fig_dir / "fig05_110CvG_mammalian_longevity.png"
        fig.savefig(p, dpi=300)
        plt.close(fig)
        generated.append(p.name)

    # Fig 06: 110CvH Cancer-Neurodegeneration Polarity (Raw vs Proliferation-Adjusted)
    p_h = tables_dir / "110CvH_cancer_neuro_polarity.csv"
    if p_h.exists():
        dfh = pd.read_csv(p_h)
        sub = dfh[dfh["neuro_cohort"] == "AD_GSE125583"]
        if not sub.empty:
            fig, ax = plt.subplots(figsize=(8.0, 4.4))
            x = np.arange(len(sub))
            w = 0.35
            ax.bar(x - w / 2, sub["P_raw_inverse"], width=w, label="Raw Inverse Polarity (−ρ)", color="#7D3C98")
            ax.bar(x + w / 2, sub["P_prolif_adjusted"], width=w, label="Proliferation-Adjusted (−ρ)", color="#1ABC9C")
            ax.axhline(0, color="#333", lw=0.8, ls="--")
            ax.set_xticks(x)
            ax.set_xticklabels(sub["cancer_cohort"], rotation=30, ha="right")
            ax.set_ylabel("Inverse Polarity Score P = −Spearman ρ")
            ax.set_title("110CvH: TCGA Cancer vs AD (GSE125583) Polarity Before & After Proliferation Adjustment")
            ax.legend(frameon=False)
            fig.tight_layout()
            p = fig_dir / "fig06_110CvH_cancer_brain_polarity.png"
            fig.savefig(p, dpi=300)
            plt.close(fig)
            generated.append(p.name)

    # Fig 07: 110CvI Comparative Ig Domain-Class Stratified GRAVY Biophysics
    p_i = tables_dir / "110CvI_4_ig_biophysics_domain_stratified.csv"
    if p_i.exists():
        dfi = pd.read_csv(p_i)
        sub = dfi[dfi["domain_class"] == "V_domain_isolated_90_180aa"]
        if not sub.empty:
            clades = [c for c in ["Camelid", "Shark", "Human", "Hippo"] if c in sub["clade"].values]
            data_g = [sub[sub["clade"] == c]["gravy"].values for c in clades]
            fig, ax = plt.subplots(figsize=(7.0, 4.2))
            bp = ax.boxplot(data_g, tick_labels=clades, patch_artist=True)
            for patch, clr in zip(bp["boxes"], ["#2E86C1", "#16A085", "#8E44AD", "#D35400"]):
                patch.set_facecolor(clr)
                patch.set_alpha(0.75)
            ax.axhline(0, color="#333", lw=0.8, ls="--")
            ax.set_ylabel("Kyte-Doolittle GRAVY (Hydrophilicity < 0)")
            ax.set_title("110CvI.4: Domain-Class-Matched V-Domain (90-180 aa) Ig Biophysics")
            fig.tight_layout()
            p = fig_dir / "fig07_110CvI_ig_domain_biophysics.png"
            fig.savefig(p, dpi=300)
            plt.close(fig)
            generated.append(p.name)

    # Fig 08: 110CvL Master 13-Study Governance Score E & 18-Module Atlas
    p_l = out_dir / "110C_MASTER_EVIDENCE_MATRIX.csv"
    if p_l.exists():
        dfl = pd.read_csv(p_l)
        fig, ax = plt.subplots(figsize=(8.2, 4.6))
        clrs = ["#196F3D" if c in ("REPLICATED", "SUPPORTED") else ("#D68910" if c == "EXPLORATORY_ONLY" else "#7F8C8D")
                for c in dfl["finding_classification"]]
        bars = ax.barh(dfl["study_id"][::-1], dfl["E_score"][::-1], color=clrs[::-1])
        ax.axvline(90, color="#196F3D", lw=0.9, ls="--", label="Tier A threshold (90)")
        ax.axvline(80, color="#D68910", lw=0.9, ls=":", label="Tier B threshold (80)")
        ax.set_xlim(0, 105)
        ax.set_xlabel("5-Dimension Governance Score E = 25(0.30D+0.25R+0.15Q+0.15C+0.15S)")
        ax.set_title("110CvL: Suite 110C-R2 Master Evidence & Governance Matrix (13 Studies)")
        ax.legend(frameon=False, loc="lower right")
        fig.tight_layout()
        p = fig_dir / "fig08_110CvL_master_evidence_matrix.png"
        fig.savefig(p, dpi=300)
        plt.close(fig)
        generated.append(p.name)

    return generated
