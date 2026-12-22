"""Publication-quality 300-DPI figure generator for Programme EC-2026 — Suite 091K v2.0."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .config import get_results_dir

PALETTE = {
    "navy": "#1B365D",
    "teal": "#008080",
    "coral": "#D95F02",
    "slate": "#5B6770",
    "gold": "#E6AB02",
    "purple": "#7570B3",
    "green": "#1B9E77",
    "red": "#C0392B",
    "light": "#ECF0F1",
}


def _setup_style() -> None:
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


def _to_float_series(s: pd.Series) -> pd.Series:
    return pd.to_numeric(s, errors="coerce")


def _fig01_claims_classification(res: Path, fig_dir: Path) -> Path:
    df = pd.read_csv(res / "091K_48_CLAIMS.csv")
    counts = df["final_classification"].value_counts().sort_values(ascending=True)

    fig, ax = plt.subplots(figsize=(9.5, 5.6))
    colors = []
    for k in counts.index:
        if "SUPPORTED" in k or k == "EQUIVALENCE_SUPPORTED":
            colors.append(PALETTE["teal"])
        elif k == "bot_MISS":
            colors.append(PALETTE["slate"])
        elif k in ("NOT_SUPPORTED", "DIRECTIONAL_CONFLICT"):
            colors.append(PALETTE["red"])
        else:
            colors.append(PALETTE["coral"])

    bars = ax.barh(counts.index, counts.values, color=colors, edgecolor="white", height=0.72)
    for bar, v in zip(bars, counts.values):
        ax.text(v + 0.18, bar.get_y() + bar.get_height() / 2, str(int(v)), va="center", fontweight="bold", fontsize=9)
    ax.set_xlabel("Number of Preregistered Claims (Total N = 48: K01–K48)")
    ax.set_title("Suite 091K v2.0 — Final ENTER-SIS 4.4 Adjudication of 48 Preregistered Claims")
    ax.set_xlim(0, counts.max() + 2.2)
    ax.grid(axis="x", linestyle="--", alpha=0.3)
    out = fig_dir / "Fig01_091K_48Claims_Classification.png"
    fig.savefig(out)
    plt.close(fig)
    return out


def _fig02_gtex_receptor_gradients(res: Path, fig_dir: Path) -> Path:
    df = pd.read_csv(res / "091KvH" / "091KvH_gtex_v10_receptor_module_gradients.csv")
    df["rho_HTR2A"] = _to_float_series(df["rho_HTR2A_13brain"])
    df["rho_GRIN2A"] = _to_float_series(df["rho_GRIN2A_13brain"])
    df = df.dropna(subset=["rho_HTR2A", "rho_GRIN2A"]).sort_values("rho_GRIN2A", ascending=True)

    fig, ax = plt.subplots(figsize=(10.2, 8.2))
    y = np.arange(len(df))
    h = 0.38
    ax.barh(y - h / 2, df["rho_HTR2A"], height=h, label="HTR2A (5-HT2A)", color=PALETTE["coral"], alpha=0.9)
    ax.barh(y + h / 2, df["rho_GRIN2A"], height=h, label="GRIN2A (NMDA GluN2A)", color=PALETTE["navy"], alpha=0.9)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r['module_id']} ({r['family']})" for _, r in df.iterrows()], fontsize=7.8)
    ax.set_xlabel("Spearman ρ Across 13 GTEx v10 Human Brain Regions")
    ax.set_title("091KvH — GTEx v10 Receptor–Module Spatial Coupling (36 Modules)")
    ax.legend(frameon=False, loc="lower right")
    ax.grid(axis="x", linestyle="--", alpha=0.3)
    out = fig_dir / "Fig02_091K_GTEx_v10_Receptor_Gradients.png"
    fig.savefig(out)
    plt.close(fig)
    return out


def _fig03_candidate19_opentargets(res: Path, fig_dir: Path) -> Path:
    df = pd.read_csv(res / "091KvK" / "091KvK_candidate19_7trait_opentargets.csv")
    traits = ["SCZ", "MDD", "BIP", "OCD", "ANX", "PTSD", "OUD"]
    mat = df[traits].apply(pd.to_numeric, errors="coerce").fillna(0.0).to_numpy()

    fig, ax = plt.subplots(figsize=(8.6, 6.8))
    im = ax.imshow(mat, aspect="auto", cmap="YlGnBu", vmin=0.0, vmax=max(0.8, float(mat.max())))
    ax.set_xticks(range(len(traits)))
    ax.set_xticklabels(traits, fontweight="bold")
    ax.set_yticks(range(len(df)))
    ax.set_yticklabels(df["gene"], fontsize=8.8)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            if val > 0.005:
                txt_col = "white" if val > 0.45 else "black"
                ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=7.5, color=txt_col)
    cbar = fig.colorbar(im, ax=ax, shrink=0.82)
    cbar.set_label("Open Targets v4 Genetic Association Score")
    ax.set_title("091KvK — 19 Deduplicated Candidates × 7 Psychiatric Traits (Open Targets v4)")
    out = fig_dir / "Fig03_091K_Candidate19_OpenTargets_7Traits.png"
    fig.savefig(out)
    plt.close(fig)
    return out


def _fig04_pdb_11structure_audit(res: Path, fig_dir: Path) -> Path:
    df = pd.read_csv(res / "091KvN" / "091KvN_pdb_11structure_audit.csv")
    df["res_num"] = pd.to_numeric(df["resolution_A"], errors="coerce")
    df = df.sort_values("res_num", ascending=True)

    fig, ax = plt.subplots(figsize=(9.5, 5.4))
    colors = [PALETTE["teal"] if bool(v) else PALETTE["red"] for v in df["identity_verified"]]
    labels = [f"{r['pdb_id']} [{r['observed_ligands']}]" for _, r in df.iterrows()]
    bars = ax.barh(labels, df["res_num"], color=colors, edgecolor="white", height=0.68)
    for bar, (_, r) in zip(bars, df.iterrows()):
        val = r["res_num"]
        tag = "VERIFIED" if bool(r["identity_verified"]) else "MISMATCH"
        ax.text(val + 0.06, bar.get_y() + bar.get_height() / 2, f"{val:.2f} Å ({tag})", va="center", fontsize=8.2)
    ax.set_xlabel("Experimental Resolution (Å) — Lower Is Higher Resolution")
    ax.set_title("091KvN — 11-Structure RCSB PDB Ligand-Identity Audit (091J H19 Remediation)")
    ax.set_xlim(0, float(df["res_num"].max()) + 1.35)
    ax.grid(axis="x", linestyle="--", alpha=0.3)
    out = fig_dir / "Fig04_091K_PDB_11Structure_Audit.png"
    fig.savefig(out)
    plt.close(fig)
    return out


def _fig05_faers_clinicaltrials_safety(res: Path, fig_dir: Path) -> Path:
    faers = pd.read_csv(res / "091KvO" / "091KvO_faers_element_audit.csv").sort_values("total_faers_reports", ascending=True)
    ct = pd.read_csv(res / "091KvO" / "091KvO_clinicaltrials_v2_audit.csv").sort_values("total_registered", ascending=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.0))
    ax1.barh(faers["drug"], faers["total_faers_reports"], color=PALETTE["navy"], height=0.65)
    ax1.set_xscale("log")
    ax1.set_xlabel("Total OpenFDA FAERS Reports (Log Scale)")
    ax1.set_title("A. OpenFDA FAERS Safety Volume (9 Compounds)")
    ax1.grid(axis="x", linestyle="--", alpha=0.3)
    for i, v in enumerate(faers["total_faers_reports"]):
        ax1.text(v * 1.12, i, f"{int(v):,}", va="center", fontsize=8.2)

    y = np.arange(len(ct))
    h = 0.36
    ax2.barh(y - h / 2, ct["total_registered"], height=h, color=PALETTE["teal"], label="Total Registered")
    ax2.barh(y + h / 2, ct["completed_in_sample"], height=h, color=PALETTE["gold"], label="Completed (in 200-trial audit)")
    ax2.set_yticks(y)
    ax2.set_yticklabels(ct["intervention"].str.upper())
    ax2.set_xlabel("ClinicalTrials.gov v2 Trial Count")
    ax2.set_title("B. ClinicalTrials.gov v2 Registration & Completion")
    ax2.legend(frameon=False, loc="lower right", fontsize=8.2)
    ax2.grid(axis="x", linestyle="--", alpha=0.3)

    fig.suptitle("091KvO — Translational Pharmacovigilance & Clinical Trial Landscape", fontweight="bold", y=1.02)
    out = fig_dir / "Fig05_091K_FAERS_ClinicalTrials_Safety.png"
    fig.savefig(out)
    plt.close(fig)
    return out


def _fig06_ortholog_conservation(res: Path, fig_dir: Path) -> Path:
    df = pd.read_csv(res / "091KvS" / "091KvS_36module_ortholog_conservation.csv")
    num_cols = [c for c in df.columns if any(k in c.lower() for k in ("pct", "frac", "rate", "ortholog", "human", "mouse", "pig"))]
    plot_col = None
    for c in num_cols:
        vals = pd.to_numeric(df[c], errors="coerce")
        if vals.notna().sum() >= 10:
            plot_col = c
            df["_val"] = vals
            break
    if plot_col is None:
        df["_val"] = np.arange(len(df), dtype=float)
        plot_col = "index"

    df_plot = df.dropna(subset=["_val"]).sort_values("_val", ascending=True)
    fig, ax = plt.subplots(figsize=(9.8, 7.6))
    fam_colors = {
        "A_Plasticity": PALETTE["navy"],
        "B_Cytoskeletal_ECM": PALETTE["teal"],
        "C_Neuroimmune": PALETTE["coral"],
        "D_Bioenergetics": PALETTE["gold"],
        "K_CGR_Extension": PALETTE["purple"],
    }
    cols = [fam_colors.get(f, PALETTE["slate"]) for f in df_plot.get("family", ["Other"] * len(df_plot))]
    ax.barh(df_plot["module_id"], df_plot["_val"], color=cols, height=0.72)
    ax.set_xlabel(plot_col.replace("_", " ").title())
    ax.set_title("091KvS — Cross-Species Ortholog Conservation Across 36 Frozen Modules")
    ax.grid(axis="x", linestyle="--", alpha=0.3)
    out = fig_dir / "Fig06_091K_36Module_Ortholog_Conservation.png"
    fig.savefig(out)
    plt.close(fig)
    return out


def _fig07_pgc_ancestry_gwas(res: Path, fig_dir: Path) -> Path:
    df = pd.read_csv(res / "091KvV" / "091KvV_additional_pgc_ancestry_gwas.csv")
    fig, ax = plt.subplots(figsize=(9.2, 5.2))
    if "n_files" in df.columns:
        yvals = pd.to_numeric(df["n_files"], errors="coerce").fillna(0)
        ylabel = "Public Figshare Files Verified"
    else:
        num_c = [c for c in df.columns if pd.to_numeric(df[c], errors="coerce").notna().sum() > 0]
        yvals = pd.to_numeric(df[num_c[0]], errors="coerce").fillna(0) if num_c else pd.Series(np.ones(len(df)))
        ylabel = num_c[0] if num_c else "Verified"
    label_col = "trait" if "trait" in df.columns else df.columns[0]
    status_col = "status" if "status" in df.columns else None
    colors = [PALETTE["teal"] if (status_col is None or "VERIFIED" in str(s).upper() or "OK" in str(s).upper()) else PALETTE["coral"]
              for s in (df[status_col] if status_col else ["OK"] * len(df))]
    ax.barh(df[label_col].astype(str), yvals, color=colors, height=0.65)
    ax.set_xlabel(ylabel)
    ax.set_title("091KvV — Cross-Ancestry PGC GWAS Figshare Audit (Extended MHC-Excluded)")
    ax.grid(axis="x", linestyle="--", alpha=0.3)
    out = fig_dir / "Fig07_091K_PGC_Ancestry_GWAS_Audit.png"
    fig.savefig(out)
    plt.close(fig)
    return out


def _fig08_falsification_and_forensics(res: Path, fig_dir: Path) -> Path:
    vw = json.loads((res / "091KvW" / "091KvW_results.json").read_text(encoding="utf-8"))["summary"]
    tests = pd.read_csv(res / "091KvW" / "091KvW_8_falsification_tests.csv")
    audits = pd.read_csv(res / "091K_FORENSIC_AUDIT.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.8))
    # Panel A: 8 falsification tests outcome counts + W01/W02/W03 p-values
    t_counts = tests["outcome"].value_counts()
    c_map = {"PASS": PALETTE["teal"], "FLAGGED": PALETTE["gold"], "FAIL": PALETTE["red"], "INCONCLUSIVE": PALETTE["slate"]}
    ax1.bar(t_counts.index, t_counts.values, color=[c_map.get(k, PALETTE["navy"]) for k in t_counts.index], width=0.55)
    for i, v in enumerate(t_counts.values):
        ax1.text(i, v + 0.12, str(int(v)), ha="center", fontweight="bold")
    ax1.set_ylabel("Count (Total = 8 Tests: W01–W08)")
    ax1.set_title(f"A. 091KvW Falsification Battery (W01 p={vw.get('W01_p_value')}, W02 p={vw.get('W02_no19_candidates_p')})")
    ax1.set_ylim(0, t_counts.max() + 1.2)
    ax1.grid(axis="y", linestyle="--", alpha=0.3)

    # Panel B: 24 forensic audits (P01-P24)
    a_counts = audits["status"].value_counts()
    ac_map = {"PASS": PALETTE["navy"], "FLAGGED": PALETTE["coral"], "PARTIAL_BOT_MISS": PALETTE["slate"]}
    ax2.bar(a_counts.index, a_counts.values, color=[ac_map.get(k, PALETTE["teal"]) for k in a_counts.index], width=0.52)
    for i, v in enumerate(a_counts.values):
        ax2.text(i, v + 0.35, str(int(v)), ha="center", fontweight="bold")
    ax2.set_ylabel("Count (Total = 24 Forensic Audits: P01–P24)")
    ax2.set_title("B. 091KvP Forensic Audit Outcomes")
    ax2.set_ylim(0, a_counts.max() + 3.0)
    ax2.grid(axis="y", linestyle="--", alpha=0.3)

    fig.suptitle("Suite 091K v2.0 — Falsification Stress Tests & ENTER-SIS 4.4 Forensic Audit Summary", fontweight="bold", y=1.02)
    out = fig_dir / "Fig08_091K_Falsification_And_Forensics.png"
    fig.savefig(out)
    plt.close(fig)
    return out


def generate_all_figures() -> list[Path]:
    _setup_style()
    res = get_results_dir()
    fig_dir = res / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    return [
        _fig01_claims_classification(res, fig_dir),
        _fig02_gtex_receptor_gradients(res, fig_dir),
        _fig03_candidate19_opentargets(res, fig_dir),
        _fig04_pdb_11structure_audit(res, fig_dir),
        _fig05_faers_clinicaltrials_safety(res, fig_dir),
        _fig06_ortholog_conservation(res, fig_dir),
        _fig07_pgc_ancestry_gwas(res, fig_dir),
        _fig08_falsification_and_forensics(res, fig_dir),
    ]
