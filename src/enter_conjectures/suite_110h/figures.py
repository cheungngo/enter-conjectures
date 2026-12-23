"""Suite 110H (110H-R1) — 24 Publication-Quality 300-DPI Figures (Fig01–Fig24)."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .config import ALL_36_STUDY_IDS, EVIDENCE_DIMENSIONS_28, TARGETS_50
from .track8_synthesis import refresh_sha256_manifest


plt.rcParams.update({
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "font.size": 8.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "grid.alpha": 0.25,
})


def _j(root: Path, sid: str) -> dict[str, Any]:
    p = root / sid / f"{sid}_results.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}


def _tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t") if path.exists() else pd.DataFrame()


def _csv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path) if path.exists() else pd.DataFrame()


def _save(fig: plt.Figure, out_dir: Path, name: str) -> Path:
    p = out_dir / name
    fig.tight_layout()
    fig.savefig(p, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return p


def generate_all_24_figures(results_root: Path) -> list[Path]:
    fig_dir = results_root / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    saved: list[Path] = []

    master = json.loads((results_root / "110H_MASTER_SUMMARY.json").read_text(encoding="utf-8"))
    studies = master["studies"]
    df_st = pd.DataFrame(studies)

    # Fig01: Two-Axis Decoupling (Axis A Execution Rigor vs Axis B Evidence Tier across 36 studies)
    fig, ax = plt.subplots(figsize=(9, 4.8))
    tier_map = {"E0": 0, "E1": 1, "E2": 2, "E3": 3, "E4": 4, "E5": 5}
    x = df_st["axis_a_score"].to_numpy(dtype=float)
    y = df_st["axis_b_evidence_tier"].map(tier_map).fillna(0).to_numpy(dtype=float)
    rng = np.random.default_rng(42)
    yj = y + rng.uniform(-0.18, 0.18, size=len(y))
    verdict_colors = {
        "SUPPORTED_REPLICATED": "#1b7837",
        "SUPPORTED_DIRECT": "#2166ac",
        "PARTIALLY_SUPPORTED": "#fdae61",
        "CONTEXT_DEPENDENT": "#d73027",
    }
    colors = [verdict_colors.get(v, "#636363") for v in df_st["scientific_verdict"]]
    ax.scatter(x, yj, c=colors, s=75, edgecolors="black", linewidth=0.5, alpha=0.9)
    for i, r in df_st.iterrows():
        if i % 2 == 0 or r["study_id"] in {"110HvD", "110HvE", "110HvX", "110HvY", "110HvAJ"}:
            ax.annotate(r["study_id"].replace("110Hv", "v"), (x[i] + 0.15, yj[i]), fontsize=6.5)
    ax.set_yticks([0, 1, 2, 3, 4, 5])
    ax.set_yticklabels(["E0", "E1", "E2", "E3", "E4", "E5"])
    ax.set_xlabel("Axis A: Execution & Governance Rigor (0–100)")
    ax.set_ylabel("Axis B: Scientific Evidence Tier (E0–E5)")
    ax.set_title("Fig01: Suite 110H Two-Axis Decoupling Across All 36 Live Studies")
    ax.grid(True)
    handles = [plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=c, markersize=7, label=k) for k, c in verdict_colors.items()]
    ax.legend(handles=handles, frameon=False, fontsize=7.5, loc="lower left")
    saved.append(_save(fig, fig_dir, "Fig01_TwoAxis_Decoupling_36Studies.png"))

    # Fig02: Track-Level Execution Rigor & Verdict Breakdown
    fig, ax = plt.subplots(figsize=(9, 4.5))
    df_st["track_short"] = df_st["track"].str.split(":").str[0]
    ct = pd.crosstab(df_st["track_short"], df_st["scientific_verdict"])
    ct.plot(kind="bar", stacked=True, ax=ax, color=[verdict_colors.get(c, "#888") for c in ct.columns], edgecolor="black", linewidth=0.4)
    ax.set_title("Fig02: Scientific Verdict Distribution Across Tracks I–VIII")
    ax.set_xlabel("Suite 110H Track")
    ax.set_ylabel("Number of Studies")
    ax.tick_params(axis="x", rotation=30)
    ax.legend(frameon=False, fontsize=7.5, title="Verdict")
    saved.append(_save(fig, fig_dir, "Fig02_Track_Verdict_Breakdown.png"))

    # Fig03: 110HvD Seahorse Bioenergetics Contrasts (41 Biological-Replicate Tests)
    df_sea = _csv(results_root / "110HvD" / "110HvD_seahorse_respiration_contrasts.csv")
    fig, ax = plt.subplots(figsize=(8.5, 4.5))
    if not df_sea.empty:
        df_sea["neg_log10_p"] = -np.log10(df_sea["p_value"].clip(lower=1e-12))
        ax.scatter(df_sea["hedges_g"], df_sea["neg_log10_p"], c="#3182bd", s=55, edgecolors="black", linewidth=0.5)
        ax.axhline(-np.log10(0.05), color="#d73027", linestyle="--", linewidth=1, label="Nominal p = 0.05 (0/41 FDR<0.05)")
        ax.axvline(0, color="gray", linestyle=":", linewidth=0.8)
    ax.set_xlabel("Hedges' g (Mutant vs Control Biological Replicates)")
    ax.set_ylabel("-log10(Welch p-value)")
    ax.set_title("Fig03: 110HvD Live Seahorse Bioenergetics (0/41 FDR<0.05 — Null Flux Despite OXPHOS RNA)")
    ax.legend(frameon=False)
    ax.grid(True)
    saved.append(_save(fig, fig_dir, "Fig03_110HvD_Seahorse_Volcano.png"))

    # Fig04: 110HvE Axonal Mitochondrial Transport vs Whole-Cell Respiration
    df_tr = _tsv(results_root / "110HvE" / "110HvE_TRANSPORT_EFFECTS.tsv")
    fig, ax = plt.subplots(figsize=(8.5, 4.5))
    if not df_tr.empty:
        sub = df_tr[df_tr["endpoint"].str.contains("motile", case=False, na=False)].copy()
        if sub.empty:
            sub = df_tr.head(10).copy()
        cols_bar = ["#d73027" if p < 0.05 else "#74add1" for p in sub["p_value"]]
        ax.barh(sub["genotype"] + " | " + sub["endpoint"], sub["hedges_g"], color=cols_bar, edgecolor="black", linewidth=0.4)
        ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("Hedges' g (Mutant vs Control)")
    ax.set_title("Fig04: 110HvE Axonal Mitochondrial Transport Effects (Red = Nominal p < 0.05)")
    ax.grid(True, axis="x")
    saved.append(_save(fig, fig_dir, "Fig04_110HvE_Axonal_Transport.png"))

    # Fig05: 110HvF Single Motor Neuron Nuclear vs mtDNA Polarity (419 MNs)
    df_pol = _tsv(results_root / "110HvF" / "110HvF_nuclear_vs_mito_polarity.tsv")
    fig, ax = plt.subplots(figsize=(8, 4.4))
    if not df_pol.empty and "genotype" in df_pol.columns:
        num_cols = [c for c in df_pol.columns if pd.api.types.is_numeric_dtype(df_pol[c])][:2]
        if len(num_cols) >= 2:
            x_idx = np.arange(len(df_pol))
            w = 0.35
            ax.bar(x_idx - w/2, df_pol[num_cols[0]], width=w, label=num_cols[0], color="#4575b4")
            ax.bar(x_idx + w/2, df_pol[num_cols[1]], width=w, label=num_cols[1], color="#fc8d59")
            ax.set_xticks(x_idx)
            ax.set_xticklabels(df_pol["genotype"], rotation=25, ha="right")
            ax.legend(frameon=False)
    ax.set_title("Fig05: 110HvF Nuclear vs mtDNA Polarity Across 419 Single Motor Neurons")
    ax.grid(True, axis="y")
    saved.append(_save(fig, fig_dir, "Fig05_110HvF_Nuclear_vs_mtDNA_Polarity.png"))

    # Fig06: 110HvG GTEx v10 NAD Axis CNS vs Whole Blood Decomposition
    df_nad = _tsv(results_root / "110HvG" / "110HvG_nad_cns_vs_blood_decomposition.tsv")
    fig, ax = plt.subplots(figsize=(8, 4.5))
    if not df_nad.empty:
        df_nad_s = df_nad.sort_values("cns_vs_blood_log2ratio")
        c_nad = ["#2166ac" if v > 0 else "#b2182b" for v in df_nad_s["cns_vs_blood_log2ratio"]]
        ax.barh(df_nad_s["gene"], df_nad_s["cns_vs_blood_log2ratio"], color=c_nad, edgecolor="black", linewidth=0.4)
        ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("log2(CNS Median TPM / Whole Blood Median TPM)")
    ax.set_title("Fig06: 110HvG GTEx v10 NAD Salvage (NMNAT2/SARM1 CNS) vs Myeloid (CD38/NAMPT Blood)")
    ax.grid(True, axis="x")
    saved.append(_save(fig, fig_dir, "Fig06_110HvG_GTEx_NAD_Axis.png"))

    # Fig07: 110HvH Original Claim C02 Evidence Partition
    df_c02 = _tsv(results_root / "110HvH" / "110HvH_C02_evidence_partition.tsv")
    fig, ax = plt.subplots(figsize=(8, 4))
    if not df_c02.empty:
        vc = df_c02.iloc[:, -1].astype(str).value_counts()
        ax.barh(vc.index, vc.values, color="#66c2a5", edgecolor="black", linewidth=0.4)
    ax.set_title("Fig07: 110HvH Claim C02 Cross-Genotype Evidence Partition")
    ax.set_xlabel("Count")
    saved.append(_save(fig, fig_dir, "Fig07_110HvH_C02_Partition.png"))

    # Fig08: 110HvI TDP-43 Pathology Consensus 36-Module Profile
    df_tdp = _tsv(results_root / "110HvI" / "110HvI_TDP43_PATHOLOGY_CONSENSUS.tsv")
    fig, ax = plt.subplots(figsize=(9, 4.6))
    if not df_tdp.empty:
        zcols = [c for c in df_tdp.columns if "z_score" in c]
        if len(zcols) >= 2:
            ax.scatter(df_tdp[zcols[0]], df_tdp[zcols[1]], c="#7570b3", s=60, edgecolors="black", linewidth=0.4)
            ax.axhline(0, color="gray", linestyle=":")
            ax.axvline(0, color="gray", linestyle=":")
            ax.set_xlabel(zcols[0])
            ax.set_ylabel(zcols[1])
    ax.set_title("Fig08: 110HvI TDP-43 Knockdown vs Nuclear-Cleared Neuronal 36-Module Concordance")
    ax.grid(True)
    saved.append(_save(fig, fig_dir, "Fig08_110HvI_TDP43_Consensus.png"))

    # Fig09: 110HvJ Cryptic Splicing Proxy Validity (DEXSeq Exons)
    df_cry = _tsv(results_root / "110HvJ" / "110HvJ_cryptic_splicing_proxy_validity.tsv")
    fig, ax = plt.subplots(figsize=(8.5, 4.4))
    if not df_cry.empty:
        numc = [c for c in df_cry.columns if pd.api.types.is_numeric_dtype(df_cry[c])]
        if numc:
            sub = df_cry.head(15)
            ax.barh(sub.iloc[:, 0].astype(str), sub[numc[0]], color="#e7298a", edgecolor="black", linewidth=0.4)
    ax.set_title("Fig09: 110HvJ Cryptic Splicing & Exon-Level Proxy Validity (GSE121569 DEXSeq)")
    ax.grid(True, axis="x")
    saved.append(_save(fig, fig_dir, "Fig09_110HvJ_Cryptic_Splicing.png"))

    # Fig10: 110HvL C9orf72 Isogenic Model vs Human Frontal Cortex 36-Module Triangulation
    df_c9 = _tsv(results_root / "110HvL" / "110HvL_c9_model_vs_human_36mod.tsv")
    fig, ax = plt.subplots(figsize=(8, 4.5))
    if not df_c9.empty and "z_score_c9_model" in df_c9.columns:
        ax.scatter(df_c9["z_score_c9_model"], df_c9["z_score_c9_human_fcx"], c="#1b9e77", s=60, edgecolors="black", linewidth=0.4)
        ax.axhline(0, color="gray", linestyle=":")
        ax.axvline(0, color="gray", linestyle=":")
        ax.set_xlabel("GSE143743 C9orf72 iPSC-MN z-score")
        ax.set_ylabel("GSE67196 Human C9-ALS Frontal Cortex z-score")
    ax.set_title("Fig10: 110HvL C9orf72 Model vs Human Frontal Cortex 36-Module Triangulation")
    ax.grid(True)
    saved.append(_save(fig, fig_dir, "Fig10_110HvL_C9_Triangulation.png"))

    # Fig11: 110HvN Regional Vulnerability 36-Module Z-Scores (GSE67196 Ground-Truth)
    df_reg = _tsv(results_root / "110HvN" / "110HvN_regional_vulnerability_36mod.tsv")
    fig, ax = plt.subplots(figsize=(9, 5.2))
    if not df_reg.empty and "z_score" in df_reg.columns:
        top = pd.concat([df_reg.nsmallest(10, "z_score"), df_reg.nlargest(10, "z_score")]).drop_duplicates("module_id").sort_values("z_score")
        cols_r = ["#d73027" if v < 0 else "#1a9850" for v in top["z_score"]]
        ax.barh(top["module_id"], top["z_score"], color=cols_r, edgecolor="black", linewidth=0.4)
        ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("Module Z-Score (ALS vs Healthy Frontal Cortex)")
    ax.set_title("Fig11: 110HvN Top Up- & Down-Regulated Frozen 36 Modules in Human ALS Cortex")
    ax.grid(True, axis="x")
    saved.append(_save(fig, fig_dir, "Fig11_110HvN_Regional_36Mod.png"))

    # Fig12: 110HvO Astrocyte-Synaptic Coupling
    df_ast = _tsv(results_root / "110HvO" / "110HvO_astrocyte_synaptic_coupling.tsv")
    fig, ax = plt.subplots(figsize=(8, 4.4))
    if not df_ast.empty:
        numc = [c for c in df_ast.columns if pd.api.types.is_numeric_dtype(df_ast[c])]
        if numc:
            ax.barh(df_ast.iloc[:, 0].astype(str), df_ast[numc[0]], color="#386cb0", edgecolor="black", linewidth=0.4)
            ax.axvline(0, color="black", linewidth=0.8)
    ax.set_title("Fig12: 110HvO Astrocyte Reactivity vs Synaptic Coupling in Human ALS Cortex")
    ax.grid(True, axis="x")
    saved.append(_save(fig, fig_dir, "Fig12_110HvO_Astrocyte_Synaptic.png"))

    # Fig13: 110HvQ Complement M0-M2 Decomposition
    df_cmp = _tsv(results_root / "110HvQ" / "110HvQ_complement_M0_M2_decomposition.tsv")
    fig, ax = plt.subplots(figsize=(8, 4.4))
    if not df_cmp.empty:
        numc = [c for c in df_cmp.columns if pd.api.types.is_numeric_dtype(df_cmp[c])]
        if numc:
            ax.barh(df_cmp.iloc[:, 0].astype(str), df_cmp[numc[0]], color="#f0027f", edgecolor="black", linewidth=0.4)
            ax.axvline(0, color="black", linewidth=0.8)
    ax.set_title("Fig13: 110HvQ Complement Cascade M0–M2 Decomposition")
    ax.grid(True, axis="x")
    saved.append(_save(fig, fig_dir, "Fig13_110HvQ_Complement_M0_M2.png"))

    # Fig14: 110HvS SARM1 / SIRT5 / RAPGEF3 Genetic & Regulatory Summary
    df_ssr = _tsv(results_root / "110HvS" / "110HvS_sarm1_sirt5_rapgef3_genetics.tsv")
    fig, ax = plt.subplots(figsize=(8, 4.2))
    if not df_ssr.empty:
        numc = [c for c in df_ssr.columns if pd.api.types.is_numeric_dtype(df_ssr[c])]
        if numc:
            ax.bar(df_ssr.iloc[:, 0].astype(str), df_ssr[numc[0]], color="#bf5b17", edgecolor="black", linewidth=0.5)
    ax.set_title("Fig14: 110HvS SARM1 / SIRT5 / RAPGEF3 Human Genetic Evidence")
    ax.grid(True, axis="y")
    saved.append(_save(fig, fig_dir, "Fig14_110HvS_SARM1_SIRT5_RAPGEF3.png"))

    # Fig15: 110HvV Risk vs Disease-State Polarity Across 50 Targets
    df_rvd = _tsv(results_root / "110HvV" / "110HvV_risk_vs_disease_paradox_50targets.tsv")
    fig, ax = plt.subplots(figsize=(8.5, 4.5))
    if not df_rvd.empty and "paradox_category" in df_rvd.columns:
        vc = df_rvd["paradox_category"].value_counts()
        ax.barh(vc.index, vc.values, color="#6a3d9a", edgecolor="black", linewidth=0.4)
    ax.set_xlabel("Number of Targets (50-Target Panel)")
    ax.set_title("Fig15: 110HvV Genetic Risk vs Post-Mortem Disease-State Polarity Paradox")
    ax.grid(True, axis="x")
    saved.append(_save(fig, fig_dir, "Fig15_110HvV_Risk_vs_Disease_Paradox.png"))

    # Fig16: 110HvW C9-ALS vs sALS Direct Between-Disease 36-Module Comparison
    df_w = _tsv(results_root / "110HvW" / "110HvW_c9_vs_sals_direct_comparison_36mod.tsv")
    fig, ax = plt.subplots(figsize=(8, 4.6))
    if not df_w.empty and "z_score_c9" in df_w.columns:
        ax.scatter(df_w["z_score_c9"], df_w["z_score_sals"], c="#ff7f00", s=60, edgecolors="black", linewidth=0.4)
        ax.axhline(0, color="gray", linestyle=":")
        ax.axvline(0, color="gray", linestyle=":")
        ax.set_xlabel("C9-ALS vs Control Z-Score (GSE67196)")
        ax.set_ylabel("sALS vs Control Z-Score (GSE67196)")
    ax.set_title("Fig16: 110HvW C9-ALS vs sALS Direct 36-Module Regulatory Concordance")
    ax.grid(True)
    saved.append(_save(fig, fig_dir, "Fig16_110HvW_C9_vs_sALS.png"))

    # Fig17: 110HvX Chia Olink Plasma Proteomics Discovery vs Replication (2,868 Proteins)
    df_ol = _tsv(results_root / "110HvX" / "110HvX_olink_discovery_vs_replication.tsv")
    fig, ax = plt.subplots(figsize=(8.5, 5))
    if not df_ol.empty:
        rep = df_ol["replicated_fdr05"].fillna(False).astype(bool)
        ax.scatter(df_ol.loc[~rep, "effect_disc"], df_ol.loc[~rep, "effect_repl"], c="#bdbdbd", s=10, alpha=0.4, label="Other (n=2,851)")
        ax.scatter(df_ol.loc[rep, "effect_disc"], df_ol.loc[rep, "effect_repl"], c="#d73027", s=45, edgecolors="black", linewidth=0.4, label=f"Replicated FDR<0.05 (n={int(rep.sum())})")
        for _, r in df_ol.loc[rep].head(10).iterrows():
            ax.annotate(str(r["protein"]), (float(r["effect_disc"]) + 0.02, float(r["effect_repl"])), fontsize=7)
        ax.axhline(0, color="gray", linestyle=":")
        ax.axvline(0, color="gray", linestyle=":")
        ax.legend(frameon=False)
    ax.set_xlabel("Discovery Effect (Chia Olink Plasma)")
    ax.set_ylabel("Replication Effect (Chia Olink Plasma)")
    ax.set_title("Fig17: 110HvX Olink Plasma Proteomics Replication (2,868 Proteins, rho=0.475, p=1.5e-161)")
    ax.grid(True)
    saved.append(_save(fig, fig_dir, "Fig17_110HvX_Olink_Discovery_Replication.png"))

    # Fig18: 110HvY Whole-Blood External Validation: ALS vs Healthy vs Neurological Mimics
    j_y = _j(results_root, "110HvY").get("summary", {})
    fig, ax = plt.subplots(figsize=(7.5, 4.4))
    aucs = [j_y.get("auroc_als_vs_healthy", 0.0), j_y.get("auroc_als_vs_mimics", 0.0)]
    bars = ax.bar(["ALS vs Healthy\n(n=164 vs 137)", "ALS vs Neuro Mimics\n(n=164 vs 75)"], aucs, color=["#2166ac", "#d73027"], width=0.48, edgecolor="black")
    ax.axhline(0.5, color="gray", linestyle="--", label="Chance (0.50)")
    for b, v in zip(bars, aucs):
        ax.text(b.get_x() + b.get_width()/2, v + 0.015, f"AUROC = {v:.4f}", ha="center", fontweight="bold")
    ax.set_ylim(0, 0.95)
    ax.set_ylabel("External Test AUROC (GSE112680)")
    ax.set_title("Fig18: 110HvY Blood Classifier Specificity Collapse Against Neurological Mimics (-0.188)")
    ax.legend(frameon=False)
    saved.append(_save(fig, fig_dir, "Fig18_110HvY_Mimic_Specificity_Drop.png"))

    # Fig19: 110HvAD Top 20 Open Targets v4 ALS-Associated Targets in 50-Target Panel
    df_ad = _tsv(results_root / "110HvAD" / "110HvAD_TARGET_EVIDENCE_REGISTRY.tsv")
    fig, ax = plt.subplots(figsize=(8.8, 5.2))
    if not df_ad.empty:
        sub = df_ad.dropna(subset=["ot_als_overall_score"]).nlargest(20, "ot_als_overall_score").sort_values("ot_als_overall_score")
        c_sm = ["#1b7837" if b else "#999999" for b in sub["tractable_small_molecule"]]
        ax.barh(sub["gene"], sub["ot_als_overall_score"], color=c_sm, edgecolor="black", linewidth=0.4)
    ax.set_xlabel("Open Targets v4 ALS Overall Association Score (MONDO_0004976)")
    ax.set_title("Fig19: 110HvAD Top 20 Live Open Targets v4 ALS Targets (Green = Small-Molecule Tractable)")
    ax.grid(True, axis="x")
    saved.append(_save(fig, fig_dir, "Fig19_110HvAD_OpenTargets_Top20.png"))

    # Fig20: 110HvAE ClinicalTrials.gov v2 ALS Interventional Trial Mechanism Attrition (500 Trials)
    df_ae = _tsv(results_root / "110HvAE" / "110HvAE_MECHANISM_TRIAL_DISCREPANCY.tsv")
    fig, ax = plt.subplots(figsize=(9, 4.6))
    if not df_ae.empty:
        df_ae_s = df_ae.sort_values("n_trials")
        ax.barh(df_ae_s["mechanism_class"], df_ae_s["n_trials"], color="#4575b4", edgecolor="black", linewidth=0.4, label="Total Interventional Trials")
        ax.barh(df_ae_s["mechanism_class"], df_ae_s["n_terminated_withdrawn"], color="#d73027", edgecolor="black", linewidth=0.4, label="Terminated / Withdrawn")
        ax.legend(frameon=False)
    ax.set_xlabel("Number of Live ClinicalTrials.gov v2 ALS Interventional Trials")
    ax.set_title("Fig20: 110HvAE ALS Interventional Trial Landscape & Attrition Across 500 Live Trials")
    ax.grid(True, axis="x")
    saved.append(_save(fig, fig_dir, "Fig20_110HvAE_ClinicalTrials_Attrition.png"))

    # Fig21: 110HvAF OpenFDA FAERS True-PS ROR Forest Plot (Labeled Signals vs Indication Confounders)
    df_af = _tsv(results_root / "110HvAF" / "110HvAF_REPORTING_SIGNAL_TABLE.tsv")
    fig, ax = plt.subplots(figsize=(9, 5.2))
    if not df_af.empty:
        sub = df_af[(df_af["a_drug_event"] >= 3) & (df_af["ror"].notna())].copy()
        sub = sub.sort_values("ror", ascending=False).head(16).iloc[::-1]
        if not sub.empty:
            y_pos = np.arange(len(sub))
            c_af = ["#d73027" if cat == "TRUE_DRUG_SIGNAL_LABELED" else "#fdae61" for cat in sub["signal_category"]]
            ax.scatter(np.log10(sub["ror"].clip(lower=0.01)), y_pos, c=c_af, s=55, edgecolors="black", zorder=3)
            for idx_i, (_, r) in enumerate(sub.iterrows()):
                lo = np.log10(max(0.01, float(r["ror_ci95_lo"])))
                hi = np.log10(max(0.01, float(r["ror_ci95_hi"])))
                ax.plot([lo, hi], [idx_i, idx_i], color="#333333", linewidth=1.1, zorder=2)
            ax.axvline(0, color="gray", linestyle="--", linewidth=0.9)
            ax.set_yticks(y_pos)
            ax.set_yticklabels([f"{r['drug']} | {r['meddra_pt'][:22]}" for _, r in sub.iterrows()], fontsize=7.5)
    ax.set_xlabel("log10(Reporting Odds Ratio, Woolf 95% CI) — Primary Suspect Only")
    ax.set_title("Fig21: 110HvAF Live OpenFDA FAERS (21.05M Reports): Drug Signals (Red) vs ALS Confounders (Orange)")
    ax.grid(True, axis="x")
    saved.append(_save(fig, fig_dir, "Fig21_110HvAF_FAERS_Forest.png"))

    # Fig22: 110HvAG Leave-One-Out Stress Test Invariance Matrix
    df_ag = _tsv(results_root / "110HvAG" / "110HvAG_STRESS_TEST_MATRIX.tsv")
    fig, ax = plt.subplots(figsize=(8.5, 4.4))
    if not df_ag.empty:
        grp = df_ag.groupby("stress_family")["conclusion_invariant"].agg(["sum", "count"])
        grp["rate"] = grp["sum"] / grp["count"]
        ax.barh(grp.index, grp["rate"] * 100.0, color="#1a9850", edgecolor="black", linewidth=0.4)
        ax.set_xlim(0, 110)
    ax.set_xlabel("Conclusion Invariance Rate (%)")
    ax.set_title("Fig22: 110HvAG Leave-One-Genotype / Cohort / Modality-Out Stress Tests (18/19 Invariant)")
    ax.grid(True, axis="x")
    saved.append(_save(fig, fig_dir, "Fig22_110HvAG_Stress_Tests.png"))

    # Fig23: 110HvAH & 110HvAI — 12-Paradox Taxonomy & 14 Reopened 075_MND Claims
    df_p12 = _tsv(results_root / "ledgers" / "110H_PARADOX_LEDGER.tsv")
    df_f14 = _tsv(results_root / "ledgers" / "110H_FALSIFICATION_LEDGER.tsv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.3))
    if not df_p12.empty:
        vc1 = df_p12["paradox_class"].value_counts()
        ax1.barh(vc1.index, vc1.values, color="#7570b3", edgecolor="black", linewidth=0.4)
        ax1.set_title("12 Paradoxes (P01–P12)")
        ax1.set_xlabel("Count")
    if not df_f14.empty:
        sub14 = df_f14[df_f14["entity_type"] == "ORIGINAL_075_MND_CLAIM"]
        vc2 = sub14["adjudicated_state"].value_counts()
        ax2.barh(vc2.index, vc2.values, color="#e6ab02", edgecolor="black", linewidth=0.4)
        ax2.set_title("14 Reopened 075_MND Claims (C01–C14)")
        ax2.set_xlabel("Count")
    fig.suptitle("Fig23: 110HvAH Paradox Resolution & 110HvAI Reopened 075_MND Claim Adjudication", fontweight="bold")
    saved.append(_save(fig, fig_dir, "Fig23_110HvAH_AI_Paradox_Falsification.png"))

    # Fig24: 110HvAJ 50 × 28 = 1,400-Cell Integrated Typed Evidence Atlas Heatmap
    df_at = _tsv(results_root / "atlas" / "110H_EVIDENCE_ATLAS_1400.tsv")
    fig, ax = plt.subplots(figsize=(11, 7.5))
    if not df_at.empty:
        code_map = {
            "OBSERVED": 1,
            "DIRECT_FUNCTION_NOT_MEASURED": 2,
            "UNIDENTIFIABLE_LOW_DENSITY": 3,
            "ASSAY_NOT_COVERED": 4,
            "COMPARTMENT_MISMATCH": 5,
            "NO_CLINICAL_DATA": 6,
            "UNMEASURED_IN_PUBLIC_DATA": 7,
        }
        df_at["code_num"] = np.where(
            df_at["status"] == "OBSERVED",
            1,
            df_at["missing_evidence_code"].map(code_map).fillna(7),
        )
        piv = df_at.pivot(index="gene", columns="dimension", values="code_num")
        piv = piv.reindex(index=[t["gene"] for t in TARGETS_50], columns=EVIDENCE_DIMENSIONS_28)
        cmap = matplotlib.colors.ListedColormap(["#1b7837", "#d73027", "#7570b3", "#fdae61", "#4575b4", "#e7298a", "#e0e0e0"])
        im = ax.imshow(piv.to_numpy(), aspect="auto", cmap=cmap, vmin=1, vmax=7)
        ax.set_yticks(np.arange(len(piv.index)))
        ax.set_yticklabels(piv.index, fontsize=6)
        ax.set_xticks(np.arange(len(piv.columns)))
        ax.set_xticklabels([c[:14] for c in piv.columns], rotation=65, ha="right", fontsize=6)
        cbar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02, ticks=[1, 2, 3, 4, 5, 6, 7])
        cbar.ax.set_yticklabels(["Observed", "DirectFnMiss", "LowDensity", "AssayNotCov", "Compartment", "NoClinData", "Unmeasured"], fontsize=7)
    ax.set_title("Fig24: 110HvAJ Integrated 50 × 28 = 1,400-Cell Typed Evidence Atlas (Zero Missing-as-Zero)")
    saved.append(_save(fig, fig_dir, "Fig24_110HvAJ_1400Cell_Evidence_Atlas.png"))

    refresh_sha256_manifest(results_root)
    return saved


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[3] / "results" / "110H"
    out = generate_all_24_figures(root)
    print(f"Generated {len(out)} 300-DPI figures in {root / 'figures'}")
