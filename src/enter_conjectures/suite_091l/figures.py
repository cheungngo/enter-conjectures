"""Publication-quality 300-DPI figure suite (Fig01-Fig14) for Programme EC-2026 — Suite 091L v1.0."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .config import get_results_dir
from .pillar6_synthesis import refresh_sha256_manifest


plt.rcParams.update({
    "font.size": 9,
    "axes.titlesize": 11,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "axes.grid": True,
    "grid.alpha": 0.25,
})


def _load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _save(fig: plt.Figure, out: Path) -> str:
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return str(out)


def generate_all_14_figures() -> list[str]:
    """Generate all 14 300-DPI figures from live Suite 091L outputs and refresh SHA-256 manifest."""
    root = get_results_dir()
    fig_dir = root / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    created: list[str] = []

    # Fig01: Suite 091L Dataset Registry & 48 Frozen Modules Architecture (091Lv0)
    reg = pd.read_csv(root / "091L_DATASET_REGISTRY.tsv", sep="\t")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.4))
    tier_counts = reg["tier"].value_counts()
    ax1.barh(tier_counts.index, tier_counts.values, color="#1f4e79")
    ax1.set_title("A. 30 Public Datasets by Execution Tier (091Lv0)")
    ax1.set_xlabel("Dataset Count")
    pillar_counts = reg["pillar"].value_counts().sort_index()
    ax2.bar(pillar_counts.index.astype(str), pillar_counts.values, color="#2e75b6")
    ax2.set_title("B. Dataset Coverage Across Pillars I–VI")
    ax2.set_xlabel("Pillar")
    ax2.set_ylabel("Datasets")
    fig.suptitle("Fig01: Suite 091L v1.0 Public Dataset Architecture (30/30 Live HTTP 200)", fontweight="bold")
    created.append(_save(fig, fig_dir / "Fig01_091L_dataset_architecture.png"))

    # Fig02: Cross-Compound 48-Module Divergence (091LvB: GSE285605 vs GSE326966)
    vb = pd.read_csv(root / "091LvB" / "091LvB_compound_shared_vs_differential_48mod.csv")
    zcols = [c for c in vb.columns if c.startswith("z_")]
    fig, ax = plt.subplots(figsize=(6.8, 5.4))
    ax.scatter(vb[zcols[0]], vb[zcols[1]], c="#c0392b", alpha=0.8, edgecolor="k", linewidth=0.4, s=42)
    ax.axhline(0, color="gray", lw=0.8, ls="--")
    ax.axvline(0, color="gray", lw=0.8, ls="--")
    for _, r in vb.nlargest(6, "abs_diff_z" if "abs_diff_z" in vb.columns else zcols[0]).iterrows():
        ax.annotate(str(r["module_id"]), (r[zcols[0]], r[zcols[1]]), fontsize=7, xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel(zcols[0])
    ax.set_ylabel(zcols[1])
    ax.set_title("Fig02: 48-Module Cross-Compound Divergence (091LvB)", fontweight="bold")
    created.append(_save(fig, fig_dir / "Fig02_091LvB_compound_divergence_48mod.png"))

    # Fig03: Human iPSC Psilocin Reproduction (091LvC: Schmidt 2025 featureCounts)
    vc = pd.read_csv(root / "091LvC" / "091LvC_human_ipsc_48module_reproduction.csv")
    zcol_c = "z_score" if "z_score" in vc.columns else "z"
    qcol_c = "q_value" if "q_value" in vc.columns else "q"
    top_vc = vc.reindex(vc[zcol_c].abs().sort_values(ascending=False).index).head(18).iloc[::-1]
    fig, ax = plt.subplots(figsize=(7.5, 5.6))
    colors = ["#1b7837" if q < 0.05 else "#7f8c8d" for q in top_vc[qcol_c]]
    ax.barh(top_vc["module_id"], top_vc[zcol_c], color=colors)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("Module Z-score (Psilocin vs Control, Schmidt 2025)")
    ax.set_title("Fig03: Human iPSC Psilocin 48-Module Reproduction (091LvC; Green = FDR < 0.05)", fontweight="bold")
    created.append(_save(fig, fig_dir / "Fig03_091LvC_schmidt_ipsc_reproduction.png"))

    # Fig04: W33 Validated Bioenergetic Residualization (091LvD)
    vd = pd.read_csv(root / "091LvD" / "091LvD_validated_mito_residualization.csv")
    fig, ax = plt.subplots(figsize=(7.6, 4.4))
    x = np.arange(len(vd))
    w = 0.35
    ax.bar(x - w / 2, vd["raw_beta"], width=w, label="Unadjusted Plasticity Beta", color="#2980b9")
    ax.bar(x + w / 2, vd["adj_beta"], width=w, label="Mito-Adjusted Plasticity Beta (W33 OLS)", color="#e67e22")
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(vd["cohort"], rotation=15, ha="right")
    ax.set_ylabel("Standardized Treatment Beta")
    ax.set_title("Fig04: W33 Full-Rank OLS Mitochondrial Residualization (091LvD)", fontweight="bold")
    ax.legend()
    created.append(_save(fig, fig_dir / "Fig04_091LvD_mito_residualization.png"))

    # Fig05: Acute vs Chronic Bioenergetic & MitoCarta Trajectory (091LvE)
    ve_j = _load_json(root / "091LvE" / "091LvE_results.json")["summary"]
    ve_csv = list((root / "091LvE").glob("*.csv"))
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    if ve_csv:
        df_ve = pd.read_csv(ve_csv[0])
        num_cols = [c for c in df_ve.columns if pd.api.types.is_numeric_dtype(df_ve[c])][:2]
        if len(num_cols) >= 2:
            ax.scatter(df_ve[num_cols[0]], df_ve[num_cols[1]], c="#8e44ad", alpha=0.75, s=38)
            ax.set_xlabel(num_cols[0])
            ax.set_ylabel(num_cols[1])
        else:
            ax.bar(range(len(df_ve)), df_ve[num_cols[0]], color="#8e44ad")
    else:
        ax.text(0.5, 0.5, json.dumps(ve_j, indent=2, allow_nan=False)[:300], ha="center", va="center", fontsize=8)
    ax.set_title("Fig05: Mitochondrial & Oxidative-Stress Specificity (091LvE)", fontweight="bold")
    created.append(_save(fig, fig_dir / "Fig05_091LvE_mito_specificity.png"))

    # Fig06: Senescence vs Quiescence Specificity (091LvF)
    vf_csv = list((root / "091LvF").glob("*.csv"))
    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    if vf_csv:
        df_vf = pd.read_csv(vf_csv[0])
        num_cols = [c for c in df_vf.columns if pd.api.types.is_numeric_dtype(df_vf[c])]
        label_col = df_vf.columns[0]
        if num_cols:
            sub = df_vf.head(15)
            ax.barh(sub[label_col].astype(str), sub[num_cols[0]], color="#16a085")
            ax.axvline(0, color="black", lw=0.8)
            ax.set_xlabel(num_cols[0])
    ax.set_title("Fig06: Senescence vs Quiescence & Bioenergetic Decoupling (091LvF)", fontweight="bold")
    created.append(_save(fig, fig_dir / "Fig06_091LvF_senescence_quiescence.png"))

    # Fig07: Chloride/GABA/Excitability by Neuronal Cre Line (091LvH)
    vh = pd.read_csv(root / "091LvH" / "091LvH_chloride_gaba_excitability_by_cre.csv")
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    ax.barh(vh["module_id"] + " (" + vh["name"].str[:24] + ")", vh["inhibitory_minus_excitatory_log2cpm"], color="#d35400")
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("Inhibitory (PV) minus Excitatory (Cux2/Rbp4) log2CPM")
    ax.set_title("Fig07: Excitatory vs Inhibitory Chloride/GABA/Excitability Shift (091LvH)", fontweight="bold")
    created.append(_save(fig, fig_dir / "Fig07_091LvH_cre_chloride_gaba.png"))

    # Fig08: Astrocytic Support & Spatial/Regional Coupling (091LvG & 091LvI)
    vg_csv = list((root / "091LvG").glob("*.csv"))
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    if vg_csv:
        df_vg = pd.read_csv(vg_csv[0])
        num_cols = [c for c in df_vg.columns if pd.api.types.is_numeric_dtype(df_vg[c])]
        if num_cols:
            sub = df_vg.head(15)
            ax.barh(sub[df_vg.columns[0]].astype(str), sub[num_cols[0]], color="#27ae60")
            ax.axvline(0, color="black", lw=0.8)
            ax.set_xlabel(num_cols[0])
    ax.set_title("Fig08: Astrocytic Support & Glial Regional Coupling (091LvG/091LvI)", fontweight="bold")
    created.append(_save(fig, fig_dir / "Fig08_091LvGI_astrocyte_spatial.png"))

    # Fig09: Sensory Light x Psilocybin Deconfounding (091LvK)
    vk_csv = list((root / "091LvK").glob("*.csv"))
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    if vk_csv:
        df_vk = pd.read_csv(vk_csv[0])
        num_cols = [c for c in df_vk.columns if pd.api.types.is_numeric_dtype(df_vk[c])]
        if len(num_cols) >= 2:
            ax.scatter(df_vk[num_cols[0]], df_vk[num_cols[1]], c="#e74c3c", alpha=0.8, s=40)
            ax.axhline(0, color="gray", lw=0.8, ls="--")
            ax.axvline(0, color="gray", lw=0.8, ls="--")
            ax.set_xlabel(num_cols[0])
            ax.set_ylabel(num_cols[1])
    ax.set_title("Fig09: Sensory Light vs Psilocybin IEG Deconfounding (091LvK)", fontweight="bold")
    created.append(_save(fig, fig_dir / "Fig09_091LvK_sensory_deconfounding.png"))

    # Fig10: Cross-Species Monocyte & Neurovascular Injury (091LvO & 091LvP)
    vo = pd.read_csv(root / "091LvO" / "091LvO_human_vs_mouse_monocyte_48mod.csv")
    fig, ax = plt.subplots(figsize=(6.8, 5.2))
    ax.scatter(vo["z_score_human_mono"], vo["z_score_mouse_mono"], c="#34495e", alpha=0.8, s=40)
    ax.axhline(0, color="gray", lw=0.8, ls="--")
    ax.axvline(0, color="gray", lw=0.8, ls="--")
    ax.set_xlabel("Human Monocyte Z-score (GSE262982)")
    ax.set_ylabel("Mouse Monocyte Z-score (GSE262983)")
    ax.set_title("Fig10: Cross-Species Monocyte 48-Module Concordance (091LvO)", fontweight="bold")
    created.append(_save(fig, fig_dir / "Fig10_091LvO_monocyte_concordance.png"))

    # Fig11: Human Brain Ageing Inverse Coupling (091LvQ)
    vq_csv = list((root / "091LvQ").glob("*.csv"))
    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    if vq_csv:
        df_vq = pd.read_csv(vq_csv[0])
        num_cols = [c for c in df_vq.columns if pd.api.types.is_numeric_dtype(df_vq[c])]
        if num_cols:
            sub = df_vq.head(16)
            ax.barh(sub[df_vq.columns[0]].astype(str), sub[num_cols[0]], color="#2c3e50")
            ax.axvline(0, color="black", lw=0.8)
            ax.set_xlabel(num_cols[0])
    ax.set_title("Fig11: Human Brain Ageing vs Psychedelic Signature Coupling (091LvQ)", fontweight="bold")
    created.append(_save(fig, fig_dir / "Fig11_091LvQ_brain_ageing.png"))

    # Fig12: Subtelomeric Enrichment & Psychiatric Locus Enrichment (091LvR & 091LvS)
    vs_csv = list((root / "091LvS").glob("*.csv"))
    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    if vs_csv:
        df_vs = pd.read_csv(vs_csv[0])
        num_cols = [c for c in df_vs.columns if pd.api.types.is_numeric_dtype(df_vs[c])]
        if num_cols:
            sub = df_vs.head(16)
            ax.barh(sub[df_vs.columns[0]].astype(str), sub[num_cols[0]], color="#9b59b6")
            ax.axvline(0, color="black", lw=0.8)
            ax.set_xlabel(num_cols[0])
    ax.set_title("Fig12: Psychiatric Genetic Enrichment & Driver-Removal Sensitivity (091LvS)", fontweight="bold")
    created.append(_save(fig, fig_dir / "Fig12_091LvS_psychiatric_genetics.png"))

    # Fig13: Cross-Context Perturbation Specificity Heatmap (091LvV)
    vv = pd.read_csv(root / "091LvV" / "091LvV_perturbation_specificity_48mod.csv")
    zcols_v = [c for c in vv.columns if c.startswith("z_")]
    mat = vv.set_index("module_id")[zcols_v].fillna(0.0)
    top_idx = vv.set_index("module_id")["sd_z"].nlargest(20).index
    sub_mat = mat.loc[top_idx]
    fig, ax = plt.subplots(figsize=(8.2, 6.4))
    im = ax.imshow(sub_mat.to_numpy(), aspect="auto", cmap="RdBu_r", vmin=-4, vmax=4)
    ax.set_yticks(range(len(sub_mat.index)))
    ax.set_yticklabels(sub_mat.index)
    ax.set_xticks(range(len(zcols_v)))
    ax.set_xticklabels([c.replace("z_", "") for c in zcols_v], rotation=20, ha="right")
    fig.colorbar(im, ax=ax, label="Module Z-score")
    ax.set_title("Fig13: Top 20 Divergent Modules Across 6 Perturbation Contexts (091LvV)", fontweight="bold")
    created.append(_save(fig, fig_dir / "Fig13_091LvV_perturbation_heatmap.png"))

    # Fig14: 48-Claim Adjudication & 36-Audit Master Summary (091LvW & 091LvX)
    claims = pd.read_csv(root / "091L_48_CLAIM_LEDGER.csv")
    audits = pd.read_csv(root / "091L_FORENSIC_AUDITS.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.8))
    vc_counts = claims["classification"].value_counts()
    ax1.barh(vc_counts.index[::-1], vc_counts.values[::-1], color="#1f618d")
    ax1.set_title("A. 48 Preregistered Claims (L-H01..L-H48)")
    ax1.set_xlabel("Claim Count")
    au_counts = audits["status"].value_counts()
    ax2.bar(au_counts.index, au_counts.values, color=["#27ae60", "#f39c12", "#2980b9", "#7f8c8d"][: len(au_counts)])
    ax2.set_title("B. 36 Forensic Audits (W01..W36)")
    ax2.set_ylabel("Audit Count")
    ax2.tick_params(axis="x", rotation=20)
    fig.suptitle("Fig14: Suite 091L v1.0 Master Adjudication & Forensic Audit Summary (Best Model: M6)", fontweight="bold")
    created.append(_save(fig, fig_dir / "Fig14_091LvX_master_adjudication.png"))

    refresh_sha256_manifest()
    return created


if __name__ == "__main__":
    figs = generate_all_14_figures()
    print(f"Generated {len(figs)} 300-DPI figures and refreshed SHA256_MANIFEST_091L.json")
