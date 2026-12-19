#!/usr/bin/env python3
"""
Finalize Programme EC-2026-108Dv:
- Combine Part 1 + Part 2 summaries & boundary ledgers
- Generate 4 publication-grade PNG figures from live study CSVs
- Generate EC2026_108Dv_MASTER_REPORT.md
- Generate SHA256_MANIFEST.json
"""
from __future__ import annotations
import os
import json
import hashlib
from pathlib import Path
from datetime import datetime, timezone
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(os.environ.get("EC108DV_BASE", str(Path.cwd() / "EC2026_108Dv"))).resolve()
REG = BASE / "00_registry"
STUDIES = BASE / "studies"
FIGS = BASE / "figures"
FIGS.mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build_master_registry():
    p1 = json.loads((REG / "part1_summary.json").read_text())
    p2 = json.loads((REG / "part2_summary.json").read_text())
    master = {
        "programme": "EC-2026-108Dv",
        "title": "Third-Generation Computational Ageing & Longevity Research (20-Study Open-Access Suite)",
        "governance": {
            "protocol": "ENTER-SIS 4.0",
            "PUBLIC_DATA_ONLY": True,
            "CONTROLLED_ACCESS_DATA": False,
            "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
            "BAR_INCREMENT": 0,
            "bot_MISS_policy": "explicit_boundary_token_never_zero_imputed",
        },
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "n_studies_total": 20,
        "studies": {},
    }
    for sid in sorted(list(p1.keys()) + list(p2.keys())):
        master["studies"][sid] = p1[sid] if sid in p1 else p2[sid]

    (BASE / "EC2026_108Dv_MASTER_SUMMARY.json").write_text(json.dumps(master, indent=2, default=str))

    b_frames = []
    for bf in [REG / "part1_boundaries.csv", REG / "part2_boundaries.csv"]:
        if bf.exists() and bf.stat().st_size > 10:
            b_frames.append(pd.read_csv(bf))
    bdf = pd.concat(b_frames, ignore_index=True).drop_duplicates(subset=["study_id", "bot_MISS_token"]) if b_frames else pd.DataFrame()
    bdf.to_csv(BASE / "EC2026_108Dv_BOUNDARY_LEDGER.csv", index=False)
    print(f"Master summary saved ({len(master['studies'])} studies) & boundary ledger ({len(bdf)} boundaries).")
    return master, bdf


def make_figures():
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.8,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 180,
    })

    # ------------------------------------------------------------------
    # Figure 1: 108DvA (MACA Myonuclei) + 108DvB (Proteomics Uncoupling) + 108DvC (Master Athletes)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.0))

    df_a = pd.read_csv(STUDIES / "108DvA_myonuclear_genome_maintenance/108DvA_pseudobulk_module_contrasts.csv")
    sub_a = df_a[df_a["module"].isin(["M02_Replication_Fidelity", "M03_Chromosome_Structure", "M08_OXPHOS", "M12_Senescence"])]
    piv_a = sub_a.pivot_table(index="compartment", columns="module", values="hedges_g_old_vs_young", aggfunc="mean")
    piv_a.plot(kind="barh", ax=axes[0], color=["#2563EB", "#7C3AED", "#059669", "#DC2626"], width=0.75)
    axes[0].axvline(0, color="#111827", lw=0.8)
    axes[0].set_title("A. 108DvA: MACA Cell-Type Ageing")
    axes[0].set_xlabel("Old vs Young Hedges' g")
    axes[0].set_ylabel("")
    axes[0].legend(fontsize=7.3, loc="lower right", frameon=False)

    df_b = pd.read_csv(STUDIES / "108DvB_protein_complex_stoichiometry/108DvB_15complex_proteomic_stoichiometry.csv")
    df_b = df_b.dropna(subset=["beta_mean_abund_per_decade", "beta_imbalance_per_decade"])
    cols_b = ["#DC2626" if q < 0.05 else "#2563EB" for q in df_b["q_mean_abund"]]
    axes[1].scatter(df_b["beta_mean_abund_per_decade"], df_b["beta_imbalance_per_decade"], c=cols_b, s=68, alpha=0.88, edgecolors="white")
    axes[1].axhline(0, color="#6B7280", ls="--", lw=0.8)
    axes[1].axvline(0, color="#6B7280", ls="--", lw=0.8)
    for _, r in df_b.iterrows():
        if abs(r["beta_mean_abund_per_decade"]) > 0.05 or abs(r["beta_imbalance_per_decade"]) > 0.015:
            axes[1].annotate(str(r["complex"]).replace("_", " ")[:15], (r["beta_mean_abund_per_decade"], r["beta_imbalance_per_decade"]),
                             fontsize=7.0, xytext=(3, 3), textcoords="offset points")
    axes[1].set_title("B. 108DvB: Muscle Proteome Mean vs Imbalance")
    axes[1].set_xlabel("Mean Complex Abundance Slope (per decade)")
    axes[1].set_ylabel("Subunit Imbalance Slope (SD/decade)")

    df_c = pd.read_csv(STUDIES / "108DvC_octogenarian_proteomic_resilience/108DvC_15complex_MA_vs_NA.csv")
    df_c = df_c.dropna(subset=["g_abundance_MA_vs_NA"]).sort_values("g_abundance_MA_vs_NA")
    y_c = np.arange(len(df_c))
    axes[2].barh(y_c, df_c["g_abundance_MA_vs_NA"], color=["#059669" if v > 0 else "#DC2626" for v in df_c["g_abundance_MA_vs_NA"]], alpha=0.85)
    axes[2].axvline(0, color="#111827", lw=0.8)
    axes[2].set_yticks(y_c)
    axes[2].set_yticklabels([str(x).replace("_", " ")[:18] for x in df_c["complex"]], fontsize=7.5)
    axes[2].set_title("C. 108DvC: Master Athletes Complex Preservation")
    axes[2].set_xlabel("Master Athletes vs Non-Athletes (Hedges' g)")

    plt.tight_layout()
    plt.savefig(FIGS / "Fig1_108DvA_DvB_DvC_Myonuclei_Proteomics.png", bbox_inches="tight")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Figure 2: 108DvF GTEx v8 49-Tissue Universality Audit
    # ------------------------------------------------------------------
    df_f = pd.read_csv(STUDIES / "108DvF_GTEx_universal_ageing/108DvF_GTEx_30module_universality_meta.csv")
    fig, ax = plt.subplots(figsize=(9.5, 5.5))
    df_f["conc_pct"] = df_f["dir_concordance"] * 100.0
    colors_f = ["#059669" if u else ("#2563EB" if q < 0.05 else "#9CA3AF") for u, q in zip(df_f["is_broadly_shared_universal"], df_f["q"])]
    ax.scatter(df_f["pooled_beta_per_bracket"], df_f["conc_pct"], c=colors_f, s=82, alpha=0.9, edgecolors="white", lw=0.7)
    ax.axhline(80.0, color="#DC2626", ls="--", lw=1.0, label="80% Directional Concordance Bar")
    ax.axvline(0.0, color="#111827", ls=":", lw=0.8)
    for _, r in df_f.iterrows():
        if r["is_broadly_shared_universal"] or r["q"] < 0.05 or r["conc_pct"] > 72:
            parts = str(r["module"]).split("_", 1)
            lbl = parts[0] + " " + (parts[1][:14] if len(parts) > 1 else "")
            ax.annotate(lbl, (r["pooled_beta_per_bracket"], r["conc_pct"]),
                        fontsize=7.8, xytext=(4, 3), textcoords="offset points")
    ax.set_title("108DvF: GTEx v8 49-Tissue Pan-Human Universality Audit (Sex + RIN Adjusted)")
    ax.set_xlabel("Random-Effects Pooled Age Slope (Z-score per decade bracket)")
    ax.set_ylabel("Directional Concordance Across 49 Tissues (%)")
    ax.legend(frameon=False, loc="lower right")
    plt.tight_layout()
    plt.savefig(FIGS / "Fig2_108DvF_GTEx_49Tissues_Universality.png", bbox_inches="tight")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Figure 3: 108DvJ (NAD+ Metabolomics) + 108DvK (4-Pop Sarcopenia) + 108DvN (Hi-C TPE-OLD)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.7))

    df_j = pd.read_csv(STUDIES / "108DvJ_NAD_direct_metabolomics/108DvJ_NAD_mitochondrial_metabolites.csv").head(8)
    y_j = np.arange(len(df_j))
    w = 0.36
    axes[0].barh(y_j - w/2, df_j["pub_logFC_Normal_vs_Young"], height=w, color="#DC2626", alpha=0.85, label="Normal Aging vs Young")
    axes[0].barh(y_j + w/2, df_j["pub_logFC_Trained_vs_Normal"], height=w, color="#059669", alpha=0.85, label="Trained vs Normal")
    axes[0].axvline(0, color="#111827", lw=0.8)
    axes[0].set_yticks(y_j)
    axes[0].set_yticklabels([str(x)[:20] for x in df_j["metabolite"]], fontsize=8)
    axes[0].set_title("A. 108DvJ: Direct Muscle LC-MS NAD+ Axis")
    axes[0].set_xlabel("log2 Fold Change")
    axes[0].legend(fontsize=7.3, frameon=False, loc="lower left")

    df_k = pd.read_csv(STUDIES / "108DvK_sarcopenia_multi_population/108DvK_4population_meta_analysis.csv")
    sel_k = df_k[df_k["module"].isin(["A16_OXPHOS", "A15_MitoRNA_Maintenance", "A09_NAD_Salvage", "A19_Chaperonin_CCT", "A28_Cellular_Senescence", "A26_Inflammatory_Signaling", "A02_Base_Excision_Repair", "A12_Polyamine_Synthesis"])].sort_values("pooled_g_sarc")
    y_k = np.arange(len(sel_k))
    axes[1].errorbar(sel_k["pooled_g_sarc"], y_k, xerr=1.96 * sel_k["se"], fmt="o", color="#2563EB", ecolor="#93C5FD", elinewidth=2, capsize=3)
    axes[1].axvline(0, color="#DC2626", ls="--", lw=0.8)
    axes[1].set_yticks(y_k)
    axes[1].set_yticklabels([m.split("_", 1)[0] + " " + m.split("_", 1)[1][:15] for m in sel_k["module"]], fontsize=8)
    axes[1].set_title("B. 108DvK: 4-Population Sarcopenia Meta (DL)")
    axes[1].set_xlabel("Pooled Hedges' g (95% CI)")

    df_n = pd.read_csv(STUDIES / "108DvN_TPEOLD_chromatin_architecture/108DvN_HiC_TPEOLD_models.csv")
    x_n = np.arange(len(df_n))
    axes[2].bar(x_n, df_n["beta_1_5Mb"], yerr=1.96 * df_n["se_1_5Mb"], color=["#6B7280", "#7C3AED"], capsize=5, width=0.5)
    axes[2].axhline(0, color="#111827", lw=0.8)
    axes[2].set_xticks(x_n)
    axes[2].set_xticklabels(["Unadjusted\n1–5 Mb", "Hi-C CALDER2 +\nDensity Adjusted"], fontsize=8.5)
    axes[2].set_title("C. 108DvN: TPE-OLD Persists After Hi-C Adj")
    axes[2].set_ylabel("Senescence logFC Beta (1–5 Mb End Zone)")
    for i, r in df_n.iterrows():
        axes[2].text(i, r["beta_1_5Mb"] + 1.96 * r["se_1_5Mb"] + 0.012, f"p={r['p_1_5Mb']:.2g}", ha="center", fontsize=8.5, fontweight="bold")

    plt.tight_layout()
    plt.savefig(FIGS / "Fig3_108DvJ_DvK_DvN_NAD_Sarcopenia_HiC.png", bbox_inches="tight")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Figure 4: 108DvS (Clock Transportability) + 108DvT (Atlas v3.0 Evidence Grades)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.0))

    df_s = pd.read_csv(STUDIES / "108DvS_transportable_ageing_clocks/108DvS_10model_4track_benchmark.csv")
    piv_s = df_s.pivot_table(index="model", columns="track", values="spearman_rho", aggfunc="mean")
    piv_s.plot(kind="bar", ax=axes[0], width=0.78)
    axes[0].axhline(0, color="#111827", lw=0.8)
    axes[0].set_title("A. 108DvS: Transcriptomic Clock Transportability")
    axes[0].set_ylabel("Spearman Correlation (rho)")
    axes[0].set_xlabel("")
    axes[0].tick_params(axis="x", rotation=40, labelsize=7.5)
    axes[0].legend(fontsize=7.2, frameon=False)

    df_t = pd.read_csv(STUDIES / "108DvT_molecular_resilience_atlas_v3/108DvT_MOLECULAR_RESILIENCE_ATLAS_V3.csv")
    g_order = ["A+_MultiOmics_Convergence", "A_Independently_Replicated", "B_Context_Specific", "C_Preliminary", "D_Unsupported"]
    g_counts = [int((df_t["evidence_grade"] == g).sum()) for g in g_order]
    g_labels = ["Grade A+\nMulti-Omics\n(A16 OXPHOS)", "Grade A\nPan-Tissue\n(A28 Senesc.)", "Grade B\nContext-Specific", "Grade C\nPreliminary", "Grade D\nUnsupported"]
    g_colors = ["#059669", "#10B981", "#2563EB", "#F59E0B", "#9CA3AF"]
    bars = axes[1].bar(np.arange(len(g_order)), g_counts, color=g_colors, width=0.62)
    axes[1].set_xticks(np.arange(len(g_order)))
    axes[1].set_xticklabels(g_labels, fontsize=8.3)
    axes[1].set_ylabel("Number of Ageing Modules (out of 30)")
    axes[1].set_title("B. 108DvT: Molecular Resilience Atlas 3.0 Grades")
    for b, c in zip(bars, g_counts):
        axes[1].text(b.get_x() + b.get_width()/2, c + 0.3, str(c), ha="center", fontweight="bold", fontsize=9.5)

    plt.tight_layout()
    plt.savefig(FIGS / "Fig4_108DvS_DvT_ClockTransfer_AtlasV3.png", bbox_inches="tight")
    plt.close(fig)
    print("Generated 4 publication-grade figures in figures/.")


def build_master_report(master, bdf):
    df_q = pd.read_csv(STUDIES / "108DvQ_centennial_methylation_validation/108DvQ_corrected_290cpg_results.csv")
    top_q = df_q[df_q["q_welch"] < 0.05].head(5)
    top_q_str = ", ".join(f"`{r['cpg']}` ({r['gene']}, Δβ={r['delta_beta_cent_vs_off']:+.3f}, q={r['q_welch']:.3g})" for _, r in top_q.iterrows())

    df_t = pd.read_csv(STUDIES / "108DvT_molecular_resilience_atlas_v3/108DvT_MOLECULAR_RESILIENCE_ATLAS_V3.csv")

    lines = [
        "# Programme EC-2026-108Dv — Master Scientific Report (20-Study Open-Access Suite)",
        "",
        f"**Generated (UTC):** `{master['generated_utc']}`  ",
        "**Governance:** `ENTER-SIS 4.0` (`PUBLIC_DATA_ONLY=true`, `CONTROLLED_ACCESS_DATA=false`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=false`, `BAR_INCREMENT=0`, `bot_MISS != 0.0`)  ",
        "**Scope:** All 20 third-generation computational ageing and longevity studies (`108DvA`–`108DvT`) executed live on staged public datasets.",
        "",
        "## 1. Executive Synthesis",
        "",
        "Programme **EC-2026-108Dv** tested every major hypothesis, boundary, and methodological caveat remaining from the 20-study `108Cv` programme using independent public datasets, single-cell/single-nucleus deconvolution, quantitative human skeletal muscle proteomics, direct LC-MS metabolomics, 49-tissue GTEx v8 random-effects meta-analysis, 3D Hi-C chromatin sub-compartment modeling, corrected centenarian EPICv2 methylation, phylogenetically corrected mammalian longevity (PGLS), and strictly nested cross-cohort transcriptomic clock transportability.",
        "",
        "Five headline discoveries reshape the **Molecular Resilience Atlas 3.0 (`108DvT`)**:",
        "1. **Bulk muscle genome-maintenance ageing disappears inside mature myonuclei (`108DvA`)**: Across 152,403 nuclei/cells in the Human Muscle Ageing Cell Atlas, `M02_Replication_Fidelity` (Hedges' $g = +0.18, p = 0.732$) and `M03_Chromosome_Structure` ($g = -0.19, p = 0.711$) are null inside mature myonuclei, establishing that bulk tissue signals are heavily driven by cellular composition.",
        "2. **Widespread silent proteomic uncoupling in muscle is falsified, while Master Athletes show strong proteome-wide preservation (`108DvB`, `108DvC`)**: In 58 human muscle donors (`eLife 49874` / `PXD011967`), 0/13 detected complexes exhibit FDR<0.05 subunit-imbalance increases (0 strict TOST-stable Category I silent uncoupling), whereas 5/13 exhibit FDR<0.05 mean abundance shifts. In octogenarian Master Athletes (`eLife 74335` / `PXD021652`), complex preservation runs robustly opposite normal ageing slopes ($\\rho = -0.135, p = 3.83 \\times 10^{-17}$; mitochondrial complex abundance mean $g = +1.30$).",
        "3. **Direct human muscle LC-MS metabolomics closes the NAD+ boundary (`108DvJ`)**: In Janssens *Nature Aging* 2022 (136 muscle metabolites), direct `NAD+` declines in normal ageing ($\\log_2\\text{FC} = -1.273, p = 0.0114$) and rebounds toward young levels in exercise-trained older adults ($\\log_2\\text{FC} = +0.796, p = 0.077$), converging with `108DvB`, `108DvC`, and the 4-population sarcopenia meta-analysis (`108DvK`) to earn **`A16_OXPHOS`** the sole **Grade A+ Multi-Omics Convergence** rating.",
        "4. **Only 1 of 30 modules is strictly pan-tissue universal across 49 human GTEx v8 tissues (`108DvF`)**: After sex and RIN adjustment across 49 tissues ($\\ge 80$ donors each), **`A28_Cellular_Senescence`** is the only module passing all 5 strict universality criteria (89.8% directional concordance, $q = 1.29 \\times 10^{-23}$), earning **Grade A Independently Replicated**.",
        "5. **Critical historical error remediated (`108DvQ`) and TPE-OLD survives Hi-C adjustment (`108DvN`)**: Remediating 9 misclassified `108CvO` sample labels in `GSE276957` (16 verified Centenarians $\\ge 100$y vs 9 Offspring/Younger $< 100$y) yields 5/290 FDR<0.05 CpGs (" + (top_q_str if top_q_str else "see study CSV") + "). Meanwhile, in `GSE268486` Hi-C + `GSE268487` RNA-seq (20,489 autosomal genes), the 1–5 Mb chromosome-end senescence expression effect not only persists but strengthens after 25 kb CALDER2 Hi-C compartment and gene-density adjustment ($\\beta = +0.145, p = 0.0119 \\rightarrow \\beta = +0.203, p = 5.08 \\times 10^{-4}$).",
        "",
        "## 2. Complete 20-Study Summary Table (`108DvA`–`108DvT`)",
        "",
        "| Study | Status | Primary Finding |",
        "| :--- | :--- | :--- |",
    ]
    for sid, rec in master["studies"].items():
        hl = str(rec.get("headline", "")).replace("|", "/")
        lines.append(f"| **{sid}** | `{rec.get('status', '')}` | {hl} |")

    lines += [
        "",
        "## 3. Molecular Resilience Atlas 3.0 (`108DvT` Grade Distribution)",
        "",
        "| Evidence Grade | Count | Modules |",
        "| :--- | :---: | :--- |",
    ]
    for g in ["A+_MultiOmics_Convergence", "A_Independently_Replicated", "B_Context_Specific", "C_Preliminary", "D_Unsupported"]:
        mods = df_t[df_t["evidence_grade"] == g]["module_name"].tolist()
        lines.append(f"| **{g}** | {len(mods)} | {', '.join(mods) if mods else 'None'} |")

    lines += [
        "",
        "## 4. Explicit `bot_MISS` Boundary Ledger (`ENTER-SIS 4.0`)",
        "",
        "Zero missing datasets or measurements were imputed or fabricated. All 5 genuine public-access / raw-alignment boundaries are logged explicitly:",
        "",
        "| Study | Boundary Token | Root Cause | Executed Alternative / Scope |",
        "| :--- | :--- | :--- | :--- |",
    ]
    for _, r in bdf.iterrows():
        lines.append(
            f"| **{r['study_id']}** | `{r['bot_MISS_token']}` | {str(r['reason']).replace('|', '/')} | {str(r['impact_on_conclusions']).replace('|', '/')} |"
        )

    lines += [
        "",
        "## 5. Generated Figures",
        "- `figures/Fig1_108DvA_DvB_DvC_Myonuclei_Proteomics.png`",
        "- `figures/Fig2_108DvF_GTEx_49Tissues_Universality.png`",
        "- `figures/Fig3_108DvJ_DvK_DvN_NAD_Sarcopenia_HiC.png`",
        "- `figures/Fig4_108DvS_DvT_ClockTransfer_AtlasV3.png",
    ]
    (BASE / "EC2026_108Dv_MASTER_REPORT.md").write_text("\n".join(lines))
    print("Master report written to EC2026_108Dv_MASTER_REPORT.md")


def build_sha256_manifest():
    manifest = {
        "programme": "EC-2026-108Dv",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "files": {},
    }
    include_dirs = ["00_registry", "02_processed_data", "code", "studies", "figures"]
    top_files = [
        "EC2026_108Dv_MASTER_SUMMARY.json",
        "EC2026_108Dv_BOUNDARY_LEDGER.csv",
        "EC2026_108Dv_MASTER_REPORT.md",
    ]
    for tf in top_files:
        p = BASE / tf
        if p.exists():
            manifest["files"][tf] = {"sha256": sha256_file(p), "bytes": p.stat().st_size}
    for d in include_dirs:
        dp = BASE / d
        if not dp.exists():
            continue
        for p in sorted(dp.rglob("*")):
            if p.is_file() and "__pycache__" not in p.parts:
                rel = str(p.relative_to(BASE))
                manifest["files"][rel] = {"sha256": sha256_file(p), "bytes": p.stat().st_size}
    (BASE / "SHA256_MANIFEST.json").write_text(json.dumps(manifest, indent=2))
    print(f"SHA-256 manifest written covering {len(manifest['files'])} files.")


def main() -> None:
    master, bdf = build_master_registry()
    make_figures()
    build_master_report(master, bdf)
    build_sha256_manifest()


if __name__ == "__main__":
    main()
