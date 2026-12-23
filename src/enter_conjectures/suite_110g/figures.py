"""Publication-quality 300-DPI PNG + vector PDF figure pack for Programme EC-2026 — Suite 110G-R1."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .governance import get_results_dir

PAL = {
    "navy": "#1B365D",
    "teal": "#008080",
    "coral": "#D95F02",
    "red": "#C0392B",
    "gold": "#E6AB02",
    "purple": "#7570B3",
    "slate": "#5B6770",
    "green": "#1B9E77",
}


def _style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
    })


def _save(fig, fig_dir: Path, stem: str) -> Path:
    png = fig_dir / f"{stem}.png"
    pdf = fig_dir / f"{stem}.pdf"
    fig.savefig(png)
    fig.savefig(pdf)
    plt.close(fig)
    return png


def generate_all_figures() -> list[Path]:
    _style()
    res = get_results_dir()
    fig_dir = res / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    outs: list[Path] = []

    # Fig 01: 24 Prespecified Hypotheses Verdict Distribution
    falsif = pd.read_csv(res / "FALSIFICATION_LEDGER_110G.tsv", sep="\t")
    vc = falsif["verdict"].value_counts().sort_values(ascending=True)
    fig, ax = plt.subplots(figsize=(8.8, 4.8))
    cols = [PAL["teal"] if "SUPPORTED" in k else (PAL["slate"] if k == "NOT_IDENTIFIABLE" else PAL["coral"]) for k in vc.index]
    bars = ax.barh(vc.index, vc.values, color=cols, height=0.68)
    for b, v in zip(bars, vc.values):
        ax.text(v + 0.15, b.get_y() + b.get_height() / 2, str(int(v)), va="center", fontweight="bold")
    ax.set_xlabel("Number of Prespecified Hypotheses (Total = 24: H01–H24)")
    ax.set_title("Suite 110G-R1 — Final ENTER-SIS 4.4 Falsification Verdicts")
    ax.set_xlim(0, vc.max() + 1.8)
    ax.grid(axis="x", linestyle="--", alpha=0.3)
    outs.append(_save(fig, fig_dir, "Fig01_110G_24Hypotheses_Verdicts"))

    # Fig 02: 110GvB True Spot-Level Visium Spatial Coupling
    vb = pd.read_csv(res / "110GvB" / "110GvB_visium_spatial_coupling.csv")
    vb["label"] = vb["source_module"] + " -> " + vb["neighbor_module"]
    vb = vb.sort_values("I_1hop_comp_adj", ascending=True)
    fig, ax = plt.subplots(figsize=(10.0, 5.8))
    y = np.arange(len(vb))
    h = 0.36
    ax.barh(y - h / 2, vb["I_1hop"], height=h, color=PAL["navy"], label="1-Hop Moran's I_XY (Raw)")
    ax.barh(y + h / 2, vb["I_1hop_comp_adj"], height=h, color=PAL["teal"], label="1-Hop Composition-Adjusted")
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(vb["label"], fontsize=8.5)
    ax.set_xlabel("Cross-Neighborhood Moran's I_XY (GSE288365 CNS Visium)")
    ax.set_title("110GvB — Spot-Level Visium 1-Hop vs Composition-Adjusted Coupling")
    ax.legend(frameon=False, loc="lower right")
    ax.grid(axis="x", linestyle="--", alpha=0.3)
    outs.append(_save(fig, fig_dir, "Fig02_110G_Visium_Spatial_Coupling"))

    # Fig 03: 110GvC C9orf72 Isogenic Motor Neuron DE (C9 Expansion vs C9KO)
    vc_df = pd.read_csv(res / "110GvC" / "110GvC_GSE143743_C9_isogenic_DE.csv").dropna(subset=["log2fc_c9_vs_iso"])
    vc_top = vc_df.reindex(vc_df["log2fc_c9_vs_iso"].abs().sort_values(ascending=False).index).head(20).sort_values("log2fc_c9_vs_iso")
    fig, ax = plt.subplots(figsize=(9.5, 6.2))
    y = np.arange(len(vc_top))
    h = 0.36
    ax.barh(y - h / 2, vc_top["log2fc_c9_vs_iso"], height=h, color=PAL["coral"], label="C9 Expansion vs Isogenic GC")
    if "log2fc_ko_vs_iso" in vc_top.columns:
        ax.barh(y + h / 2, vc_top["log2fc_ko_vs_iso"].fillna(0), height=h, color=PAL["navy"], label="C9 Knockout vs Isogenic GC")
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(vc_top["gene"], fontsize=8.5)
    ax.set_xlabel("log2 Fold Change (GSE143743 Isogenic Motor Neurons)")
    ax.set_title("110GvC — Top 20 Priority Targets: C9 Expansion vs Knockout Divergence")
    ax.legend(frameon=False)
    ax.grid(axis="x", linestyle="--", alpha=0.3)
    outs.append(_save(fig, fig_dir, "Fig03_110G_C9orf72_Isogenic_DE"))

    # Fig 04: 110GvD TDP-43 Event-Level Splicing Atlas + Complexity-Matched Controls
    vd_df = pd.read_csv(res / "110GvD" / "110GvD_event_level_splicing_atlas.csv")
    vd_json = json.loads((res / "110GvD" / "110GvD_results.json").read_text(encoding="utf-8"))["summary"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.8))
    tc = vd_df["highest_evidence_tier"].value_counts()
    ax1.barh(tc.index, tc.values, color=PAL["purple"], height=0.6)
    for i, v in enumerate(tc.values):
        ax1.text(v + 0.3, i, str(int(v)), va="center", fontweight="bold")
    ax1.set_xlabel("Priority Targets (N = 50)")
    ax1.set_title("A. Event-Level Splicing Evidence Tiers")
    ax1.grid(axis="x", linestyle="--", alpha=0.3)

    ax2.bar(["10 Synaptic Targets\n(Observed)", "500 Matched Nulls\n(Exon-Count Deciles)"],
            [vd_json["complexity_matched_obs_rate"], vd_json["complexity_matched_null_rate"]],
            color=[PAL["teal"], PAL["slate"]], width=0.52)
    ax2.set_ylabel("DEXSeq Exon-Bin Hit Rate (padj < 0.05)")
    ax2.set_title(f"B. Complexity-Matched Controls (p = {vd_json['complexity_matched_p']})")
    ax2.grid(axis="y", linestyle="--", alpha=0.3)
    fig.suptitle("110GvD — TDP-43 Cryptic Splicing & PacBio Full-Length Isoform Corroboration", fontweight="bold", y=1.02)
    outs.append(_save(fig, fig_dir, "Fig04_110G_TDP43_Splicing_Atlas"))

    # Fig 05: 110GvE eQTL Catalogue R8 & Open Targets ALS Genetics
    ot_df = pd.read_csv(res / "110GvE" / "110GvE_targets50_als_opentargets.csv")
    ot_top = ot_df[ot_df["als_genetic_score"] > 0].sort_values("als_genetic_score", ascending=True).tail(15)
    cov_df = pd.read_csv(res / "110GvE" / "110GvE_r8_susie_coverage.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 5.0))
    ax1.barh(ot_top["gene"], ot_top["als_genetic_score"], color=PAL["navy"], height=0.65)
    ax1.axvline(0.05, color=PAL["red"], linestyle="--", linewidth=1.0, label="Threshold = 0.05")
    ax1.set_xlabel("Open Targets v4 ALS Genetic Association Score")
    ax1.set_title("A. Top ALS Germline Genetic Targets")
    ax1.legend(frameon=False)
    ax1.grid(axis="x", linestyle="--", alpha=0.3)

    ax2.barh(cov_df["dataset"], cov_df["targets50_with_cs"], color=PAL["teal"], height=0.6)
    for i, v in enumerate(cov_df["targets50_with_cs"]):
        ax2.text(v + 0.25, i, str(int(v)), va="center", fontweight="bold")
    ax2.set_xlabel("Priority Targets with R8 SuSiE Credible Set (out of 50)")
    ax2.set_title("B. eQTL Catalogue R8 (GTEx v10) Coverage")
    ax2.grid(axis="x", linestyle="--", alpha=0.3)
    fig.suptitle("110GvE — Release-8 SuSiE Fine-Mapping & ALS Genetic Architecture", fontweight="bold", y=1.02)
    outs.append(_save(fig, fig_dir, "Fig05_110G_eQTL_R8_And_OpenTargets"))

    # Fig 06: 110GvF Blood Mean Shift vs Brown-Forsythe Differential Variability
    vf_path = res / "110GvF" / "110GvF_GSE112680_mean_vs_variance_audit.csv"
    fig, ax = plt.subplots(figsize=(8.6, 5.4))
    if vf_path.exists():
        vdf = pd.read_csv(vf_path).dropna(subset=["mean_diff", "log2_var_ratio"])
        sig_v = (vdf["bf_p"] < 0.01) & (vdf["mean_p"] >= 0.05)
        ax.scatter(vdf.loc[~sig_v, "mean_diff"], vdf.loc[~sig_v, "log2_var_ratio"], alpha=0.55, s=24, color=PAL["slate"], label="Other variable probes")
        ax.scatter(vdf.loc[sig_v, "mean_diff"], vdf.loc[sig_v, "log2_var_ratio"], alpha=0.95, s=45, color=PAL["coral"], label="Variance-only (BF p<0.01, Mean p>=0.05)")
        ax.axhline(0, color="black", linestyle="--", linewidth=0.7)
        ax.axvline(0, color="black", linestyle="--", linewidth=0.7)
        ax.legend(frameon=False)
    ax.set_xlabel("ALS vs Control Mean Expression Shift (GSE112680, N=164 vs 137)")
    ax.set_ylabel("log2(Variance Ratio: ALS / Control)")
    ax.set_title("110GvF — Mean Shift vs Brown–Forsythe Differential Variability (M6)")
    ax.grid(linestyle="--", alpha=0.25)
    outs.append(_save(fig, fig_dir, "Fig06_110G_Blood_Variance_Vs_Mean"))

    # Fig 07: 110GvH NMN 6-Axis Reversal & Backfire Guard
    vh_df = pd.read_csv(res / "110GvH" / "110GvH_NMN_6axis_reversal_backfire.csv").sort_values("reversal_score", ascending=True)
    fig, ax = plt.subplots(figsize=(9.2, 4.8))
    cols = [PAL["teal"] if v > 0 else PAL["red"] for v in vh_df["reversal_score"]]
    ax.barh(vh_df["axis"], vh_df["reversal_score"], color=cols, height=0.62)
    ax.axvline(0, color="black", linewidth=0.9)
    ax.axvline(-0.1, color=PAL["red"], linestyle="--", linewidth=0.8, label="Backfire Guard (-0.10)")
    for i, (_, r) in enumerate(vh_df.iterrows()):
        v = r["reversal_score"]
        ax.text(v + (0.02 if v >= 0 else -0.02), i, f"{v:+.3f}", va="center", ha="left" if v >= 0 else "right", fontsize=8.5, fontweight="bold")
    ax.set_xlabel("ALS Six-Axis Reversal Score (-r: Positive = Favorable, Negative = Backfire)")
    ax.set_title("110GvH — Live NMN (GSE157988) vs ALS FCX 6-Axis Reversal & Backfire Guard")
    ax.legend(frameon=False)
    ax.grid(axis="x", linestyle="--", alpha=0.3)
    outs.append(_save(fig, fig_dir, "Fig07_110G_NMN_6Axis_Reversal_Backfire"))

    # Fig 08: 110GvI Bioenergetic Pathways Frontal Cortex vs Cerebellum Polarity Flips
    vi_df = pd.read_csv(res / "110GvI" / "110GvI_bioenergetic_tissue_sex_pathways.csv")
    fcx = vi_df[vi_df["tissue_cohort"] == "Frontal_Cortex_GSE67196"].set_index("pathway")
    cb = vi_df[vi_df["tissue_cohort"] == "Cerebellum_GSE67196"].set_index("pathway")
    shared_p = sorted(set(fcx.index) & set(cb.index))
    fig, ax = plt.subplots(figsize=(9.5, 5.2))
    y = np.arange(len(shared_p))
    h = 0.36
    ax.barh(y - h / 2, [fcx.loc[p, "effect_diff"] for p in shared_p], height=h, color=PAL["coral"], label="Frontal Cortex (Vulnerable)")
    ax.barh(y + h / 2, [cb.loc[p, "effect_diff"] for p in shared_p], height=h, color=PAL["navy"], label="Cerebellum (Relatively Spared)")
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(shared_p)
    ax.set_xlabel("ALS vs Healthy Pathway Score Difference (log2 CPM)")
    ax.set_title("110GvI — Bioenergetic Pathway Polarity Flip: Frontal Cortex vs Cerebellum (GSE67196)")
    ax.legend(frameon=False)
    ax.grid(axis="x", linestyle="--", alpha=0.3)
    outs.append(_save(fig, fig_dir, "Fig08_110G_Bioenergetics_FCX_vs_Cereb"))

    # Fig 09: 110GvJ FDA FAERS 2026 Q3 Strict ROLE_COD='PS' Pharmacovigilance
    vj_df = pd.read_csv(res / "110GvJ" / "110GvJ_FAERS_2026Q3_PS_vs_ALL_matrix.csv")
    vj_top = vj_df[vj_df["a_PS"] >= 3].sort_values("ror_PS", ascending=True).tail(15)
    fig, ax = plt.subplots(figsize=(9.8, 5.6))
    labels = vj_top["drug"] + " × " + vj_top["outcome_family"]
    cols = [PAL["red"] if bool(s) else PAL["slate"] for s in vj_top["signal_persists_PS"]]
    ax.barh(labels, vj_top["ror_PS"], color=cols, height=0.64)
    ax.axvline(1.0, color="black", linestyle="--", linewidth=0.9)
    ax.set_xscale("log")
    ax.set_xlabel("Primary-Suspect Reporting Odds Ratio (ROR, Log Scale; Red = BH-FDR < 0.05 & CI_lo > 1)")
    ax.set_title("110GvJ — FDA FAERS 2026 Q3 Verified Primary-Suspect (ROLE_COD='PS') Signals")
    ax.grid(axis="x", linestyle="--", alpha=0.3)
    outs.append(_save(fig, fig_dir, "Fig09_110G_FAERS_2026Q3_PS_vs_ALL"))

    # Fig 10: 110GvL Unified 1,000-Cell Evidence Atlas Heatmap (50 Targets x 20 Dimensions)
    atl = pd.read_csv(res / "110G_EVIDENCE_ATLAS.tsv", sep="\t")
    status_code = {
        "SUPPORTED_REPLICATED": 4, "REPLICATED": 4, "SUPPORTED": 3, "SUPPORTED_SINGLE_COHORT": 3,
        "PARTIALLY_SUPPORTED": 2, "EVALUATED_SINGLE_COHORT": 2, "EVALUATED_PATHWAY": 2, "EVALUATED_BULK": 2, "EVALUATED_NMN_AXIS": 2, "DRUG_LEVEL_SEPARATED": 2,
        "NULL_OR_WEAK": 1, "NO_R8_CREDIBLE_SET": 1, "SINGLE_COHORT_OR_PENDING": 1,
        "NOT_IDENTIFIABLE": 0,
    }
    atl["code"] = atl["status"].map(status_code).fillna(0)
    piv = atl.pivot(index="target", columns="dimension", values="code")
    fig, ax = plt.subplots(figsize=(11.5, 11.2))
    im = ax.imshow(piv.to_numpy(), aspect="auto", cmap="YlGnBu", vmin=0, vmax=4)
    ax.set_xticks(range(len(piv.columns)))
    ax.set_xticklabels(piv.columns, fontsize=8.2, fontweight="bold")
    ax.set_yticks(range(len(piv.index)))
    ax.set_yticklabels(piv.index, fontsize=7.5)
    cbar = fig.colorbar(im, ax=ax, shrink=0.55, ticks=[0, 1, 2, 3, 4])
    cbar.ax.set_yticklabels(["Not Identifiable", "Null / Weak", "Evaluated / Partial", "Supported", "Replicated"])
    ax.set_title("110GvL — Unified 1,000-Cell Evidence Atlas (50 Priority Targets × 20 Dimensions)")
    outs.append(_save(fig, fig_dir, "Fig10_110G_Evidence_Atlas_1000Cells"))

    return outs
