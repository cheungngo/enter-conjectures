"""Track II (110HvD-110HvH): Direct Mitochondrial Functional Validation on Live Schweingruber 2025 Source Data."""
from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .config import FROZEN_36_MODULES, get_results_dir
from .data_fetch import bh_fdr, curl_fetch, welch_contrast
from .provenance import bot_miss, make_110h_envelope, write_strict_json

MOESM10_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-025-59679-1/"
    "MediaObjects/41467_2025_59679_MOESM10_ESM.xlsx"
)


def _get_moesm10() -> Path:
    return curl_fetch(MOESM10_URL, "schweingruber_MOESM10.xlsx", max_mb=60, timeout=90)


def _read_moesm_sheet(sheet_name: str, header_row_hint: int = 2) -> pd.DataFrame:
    """Read a Nature Communications source-data sheet robustly by locating the first non-empty header row."""
    path = _get_moesm10()
    raw = pd.read_excel(path, sheet_name=sheet_name, header=None)
    hdr_idx = header_row_hint
    for i in range(min(8, len(raw))):
        vals = [str(x).strip() for x in raw.iloc[i].tolist() if pd.notna(x) and str(x).strip()]
        if len(vals) >= 3 and any(
            k in " ".join(vals).lower()
            for k in ("cell_line", "cell_id", "sample_name", "line", "diff", "genotype")
        ):
            hdr_idx = i
            break
    cols = [str(c).strip() if pd.notna(c) else f"col_{j}" for j, c in enumerate(raw.iloc[hdr_idx].tolist())]
    df = raw.iloc[hdr_idx + 1:].copy()
    df.columns = cols
    df = df.dropna(how="all")
    # Drop completely unnamed leading empty column if present
    drop_cols = [c for c in df.columns if c.startswith("col_") and df[c].isna().all()]
    if drop_cols:
        df = df.drop(columns=drop_cols)
    df = df.loc[:, ~df.columns.duplicated()]
    return df.reset_index(drop=True)


def run_110hvd() -> dict[str, Any]:
    """110HvD: Direct Mitochondrial Respiratory Function Versus Transcriptomic Prediction (Flagship)."""
    root = get_results_dir()
    out_dir = root / "110HvD"
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Intact Seahorse metabolic flux (Figure_S9d: FUS/control; Figure_S9f: TARDBP/control normalized & unnormalized)
    df_s9d = _read_moesm_sheet("Figure_S9d")
    df_s9f = _read_moesm_sheet("Figure_S9f")
    # 2. Permeabilized Seahorse Complex I (pyr/mal), II (succ), IV (Asc/TMPD)
    df_s9e = _read_moesm_sheet("Figure_S9e")
    df_s9g = _read_moesm_sheet("Figure_S9g")
    # 3. Direct mitochondrial protein (Figure_5i-l: tom22, aggregated by diff x cell_line)
    df_prot = _read_moesm_sheet("Figure_5i-l")
    # 4. Direct mitochondrial copy number (Figure_5m_&_5n: aggregated by Differentiation x Genotype)
    df_cn = _read_moesm_sheet("Figure_5m_&_5n")
    # 5. Single-cell OXPHOS RNA (Figure_5c: COX6A1, NDUFS6, NDUFA12; Figure_5g: MT-CO3, MT-ND3, MT-ATP6)
    df_rna_nuc = _read_moesm_sheet("Figure_5c")
    df_rna_mt = _read_moesm_sheet("Figure_5g")

    resp_rows: list[dict[str, Any]] = []

    def _analyze_seahorse(df: pd.DataFrame, assay_label: str, endpoints: list[str]) -> None:
        line_col = next(c for c in df.columns if "cell_line" in c.lower() or c.lower() == "line")
        rep_col = next((c for c in df.columns if "replicate" in c.lower()), None)
        df[line_col] = df[line_col].astype(str).str.strip()
        ctrl_mask = df[line_col].str.lower().isin({"control", "ctrl", "wt"})
        mut_lines = [l for l in df[line_col].dropna().unique() if l.lower() not in {"control", "ctrl", "wt", "nan", ""}]
        for ep in endpoints:
            if ep not in df.columns:
                continue
            df[ep] = pd.to_numeric(df[ep], errors="coerce")
            # Aggregate technical wells to biological Replicate level first!
            if rep_col:
                agg = df.groupby([line_col, rep_col], as_index=False)[ep].mean()
            else:
                agg = df[[line_col, ep]].dropna()
            ctrl_vals = agg.loc[agg[line_col].str.lower().isin({"control", "ctrl", "wt"}), ep].to_numpy(dtype=float)
            for ml in mut_lines:
                mut_vals = agg.loc[agg[line_col] == ml, ep].to_numpy(dtype=float)
                res = welch_contrast(mut_vals, ctrl_vals, tost_margin=0.25 * max(float(np.nanstd(ctrl_vals)), 1.0))
                resp_rows.append({
                    "assay": assay_label, "genotype": ml, "endpoint": ep,
                    "n_mut_reps": res["n_treat"], "n_ctrl_reps": res["n_ctrl"],
                    "mean_mut": res.get("mean_treat"), "mean_ctrl": res.get("mean_ctrl"),
                    "diff": res["diff"], "hedges_g": res["hedges_g"],
                    "p_value": res["p_value"], "p_tost": res["p_tost"],
                })

    _analyze_seahorse(df_s9d, "Seahorse_Intact_FUS", ["ATP-linked", "max SO", "CE"])
    _analyze_seahorse(df_s9f, "Seahorse_Intact_TARDBP", ["ATP-linked norm", "max SO norm", "CE", "ATP-linked not norm"])
    _analyze_seahorse(df_s9e, "Seahorse_Perm_FUS", ["pyr/mal", "succ", "Asc/TMPD"])
    _analyze_seahorse(df_s9g, "Seahorse_Perm_TARDBP", ["pyr/mal", "succ", "Asc/TMPD"])

    df_resp = pd.DataFrame(resp_rows)
    valid_p = [p if p is not None else 1.0 for p in df_resp["p_value"]]
    df_resp["q_value"] = bh_fdr(valid_p)
    df_resp.to_csv(out_dir / "110HvD_seahorse_respiration_contrasts.csv", index=False)

    # Mitochondrial protein abundance (TOM22) aggregated to biological differentiation round
    prot_rows = []
    if "cell_line" in df_prot.columns and "tom22" in df_prot.columns:
        df_prot["tom22"] = pd.to_numeric(df_prot["tom22"], errors="coerce")
        df_prot["cell_line"] = df_prot["cell_line"].astype(str).str.strip()
        agg_p = df_prot.groupby(["diff", "cell_line"], as_index=False)["tom22"].mean()
        c_p = agg_p.loc[agg_p["cell_line"].str.lower().str.contains("ctrl|control|wt"), "tom22"].to_numpy(dtype=float)
        for ml in sorted(agg_p["cell_line"].unique()):
            if any(k in ml.lower() for k in ("ctrl", "control", "wt")):
                continue
            m_p = agg_p.loc[agg_p["cell_line"] == ml, "tom22"].to_numpy(dtype=float)
            res = welch_contrast(m_p, c_p)
            prot_rows.append({"genotype": ml, "protein": "TOM22", "n_diffs_mut": res["n_treat"], "n_diffs_ctrl": res["n_ctrl"], "diff": res["diff"], "hedges_g": res["hedges_g"], "p_value": res["p_value"]})
    pd.DataFrame(prot_rows).to_csv(out_dir / "110HvD_mito_protein_contrasts.csv", index=False)

    # Mitochondrial copy number aggregated to Differentiation x Genotype
    cn_rows = []
    if "Genotype" in df_cn.columns and "Mitochondria" in df_cn.columns:
        df_cn["Mitochondria"] = pd.to_numeric(df_cn["Mitochondria"], errors="coerce")
        df_cn["Genotype"] = df_cn["Genotype"].astype(str).str.strip()
        agg_cn = df_cn.groupby(["Differentiation", "Genotype"], as_index=False)["Mitochondria"].mean()
        c_cn = agg_cn.loc[agg_cn["Genotype"].str.lower().str.contains("ctrl|control|wt"), "Mitochondria"].to_numpy(dtype=float)
        for ml in sorted(agg_cn["Genotype"].unique()):
            if any(k in ml.lower() for k in ("ctrl", "control", "wt")):
                continue
            m_cn = agg_cn.loc[agg_cn["Genotype"] == ml, "Mitochondria"].to_numpy(dtype=float)
            res = welch_contrast(m_cn, c_cn)
            cn_rows.append({"genotype": ml, "endpoint": "mtDNA_CopyNumber", "n_diffs_mut": res["n_treat"], "n_diffs_ctrl": res["n_ctrl"], "diff": res["diff"], "hedges_g": res["hedges_g"], "p_value": res["p_value"]})
    pd.DataFrame(cn_rows).to_csv(out_dir / "110HvD_mito_copy_number_contrasts.csv", index=False)

    # RNA-to-Respiration directional concordance
    n_resp_sig_down = int(((df_resp["q_value"] < 0.05) & (df_resp["diff"] < 0)).sum())
    n_resp_nom_down = int(((df_resp["p_value"] < 0.05) & (df_resp["diff"] < 0)).sum())
    n_resp_nom_up = int(((df_resp["p_value"] < 0.05) & (df_resp["diff"] > 0)).sum())
    n_genotypes_tested = int(df_resp["genotype"].nunique())

    # Compare nuclear OXPHOS RNA direction in Figure_5c
    rna_summary = {}
    if "Line" in df_rna_nuc.columns:
        for gcol in ["COX6A1", "NDUFS6", "NDUFA12"]:
            if gcol in df_rna_nuc.columns:
                df_rna_nuc[gcol] = pd.to_numeric(df_rna_nuc[gcol], errors="coerce")
        means_nuc = df_rna_nuc.groupby("Line")[["COX6A1", "NDUFS6", "NDUFA12"]].mean().mean(axis=1).to_dict()
        rna_summary = {str(k): round(float(v), 4) for k, v in means_nuc.items() if np.isfinite(v)}

    verdict = "SUPPORTED_DIRECT" if (n_resp_sig_down > 0 or n_resp_nom_down >= 2) else "CONTEXT_DEPENDENT"

    env = make_110h_envelope(
        study_id="110HvD",
        title="Direct Mitochondrial Respiratory Function Versus Transcriptomic Prediction",
        track="Track II: Functional Mitochondrial Validation",
        axis_a_score=95,
        axis_b_evidence_tier="E5" if n_resp_sig_down > 0 else "E3",
        scientific_verdict=verdict,
        execution_status="COMPLETED",
        inference_unit="Biological differentiation replicates (technical wells aggregated)",
        mechanistic_ceiling="Direct functional evidence in tested FUS/TARDBP human iPSC motor-neuron models, not generalized clinical mitochondrial failure.",
        summary={
            "n_seahorse_contrasts": int(len(df_resp)),
            "n_genotypes_tested": n_genotypes_tested,
            "seahorse_fdr05_impaired": n_resp_sig_down,
            "seahorse_nominal05_impaired": n_resp_nom_down,
            "seahorse_nominal05_elevated": n_resp_nom_up,
            "n_protein_contrasts": len(prot_rows),
            "n_copy_number_contrasts": len(cn_rows),
            "nuclear_oxphos_rna_means_by_line": rna_summary,
        },
        datasets_used=["D03_GSE226482", "D04_Seahorse_MOESM10", "D05_Protein_MOESM10", "D07_CopyNumber_MOESM10"],
        outputs=[
            "110HvD/110HvD_results.json",
            "110HvD/110HvD_seahorse_respiration_contrasts.csv",
            "110HvD/110HvD_mito_protein_contrasts.csv",
            "110HvD/110HvD_mito_copy_number_contrasts.csv",
        ],
        enter_genomics_methods=["replicate_level_welch_tost", "enter_core_bh_fdr"],
    )
    write_strict_json(out_dir / "110HvD_results.json", env)
    return env


def run_110hve() -> dict[str, Any]:
    """110HvE: Axonal Mitochondrial Transport and Energy-Production Dissociation."""
    root = get_results_dir()
    out_dir = root / "110HvE"
    out_dir.mkdir(parents=True, exist_ok=True)

    df_mot = _read_moesm_sheet("Figure_6f")
    df_dist = _read_moesm_sheet("Figure_6h")

    for col in ["anterograde", "retrograde", "stationary", "total_count"]:
        if col in df_mot.columns:
            df_mot[col] = pd.to_numeric(df_mot[col], errors="coerce")
    df_mot["motile_fraction"] = df_mot["anterograde"] + df_mot["retrograde"]
    df_mot["cell_line"] = df_mot["cell_line"].astype(str).str.strip()

    # Aggregate to biological replicate level (never individual mitochondria!)
    agg_mot = df_mot.groupby(["cell_line", "replicate"], as_index=False)[["anterograde", "retrograde", "stationary", "motile_fraction"]].mean()
    ctrl_m = agg_mot.loc[agg_mot["cell_line"].str.lower().isin({"control", "ctrl", "wt"})]
    mut_lines = [l for l in agg_mot["cell_line"].unique() if l.lower() not in {"control", "ctrl", "wt", "nan", ""}]

    t_rows = []
    for ml in mut_lines:
        sub = agg_mot.loc[agg_mot["cell_line"] == ml]
        for ep in ["motile_fraction", "anterograde", "retrograde", "stationary"]:
            res = welch_contrast(sub[ep].to_numpy(dtype=float), ctrl_m[ep].to_numpy(dtype=float), tost_margin=0.05)
            t_rows.append({
                "genotype": ml, "endpoint": ep,
                "n_mut_reps": res["n_treat"], "n_ctrl_reps": res["n_ctrl"],
                "mean_mut": res.get("mean_treat"), "mean_ctrl": res.get("mean_ctrl"),
                "diff": res["diff"], "hedges_g": res["hedges_g"],
                "p_value": res["p_value"], "p_tost": res["p_tost"],
            })
    df_t = pd.DataFrame(t_rows)
    df_t["q_value"] = bh_fdr([p if p is not None else 1.0 for p in df_t["p_value"]])
    df_t.to_csv(out_dir / "110HvE_TRANSPORT_EFFECTS.tsv", sep="\t", index=False)

    # Distance analysis (Figure_6h)
    df_dist["mean_distance"] = pd.to_numeric(df_dist["mean_distance"], errors="coerce")
    df_dist["cell_line"] = df_dist["cell_line"].astype(str).str.strip()
    agg_d = df_dist.groupby(["cell_line", "replicate"], as_index=False)["mean_distance"].mean()
    ctrl_d = agg_d.loc[agg_d["cell_line"].str.lower().isin({"control", "ctrl", "wt"}), "mean_distance"].to_numpy(dtype=float)
    het_rows = []
    for ml in mut_lines:
        md = agg_d.loc[agg_d["cell_line"] == ml, "mean_distance"].to_numpy(dtype=float)
        res_d = welch_contrast(md, ctrl_d)
        het_rows.append({"genotype": ml, "mean_distance_diff": res_d["diff"], "distance_p": res_d["p_value"], "n_reps": res_d["n_treat"]})
    pd.DataFrame(het_rows).to_csv(out_dir / "110HvE_GENOTYPE_HETEROGENEITY.tsv", sep="\t", index=False)

    # Compare against 110HvD respiration results by genotype
    resp_df = pd.read_csv(root / "110HvD" / "110HvD_seahorse_respiration_contrasts.csv")
    conc_rows = []
    for ml in mut_lines:
        mot_sub = df_t[(df_t["genotype"] == ml) & (df_t["endpoint"] == "motile_fraction")]
        mot_diff = float(mot_sub["diff"].iloc[0]) if len(mot_sub) and pd.notna(mot_sub["diff"].iloc[0]) else None
        mot_p = float(mot_sub["p_value"].iloc[0]) if len(mot_sub) and pd.notna(mot_sub["p_value"].iloc[0]) else None
        # Match genotype substring in respiration table
        r_match = resp_df[resp_df["genotype"].str.lower().str.replace(" ", "_") == ml.lower().replace(" ", "_")]
        r_min_p = float(r_match["p_value"].min()) if len(r_match) else None
        conc_rows.append({
            "genotype": ml, "motile_fraction_diff": mot_diff, "motile_p": mot_p,
            "respiration_min_p": r_min_p,
        })
    pd.DataFrame(conc_rows).to_csv(out_dir / "110HvE_RESPIRATION_TRANSPORT_CONCORDANCE.tsv", sep="\t", index=False)

    n_mot_sig = int(((df_t["endpoint"] == "motile_fraction") & (df_t["p_value"] < 0.05) & (df_t["diff"] < 0)).sum())
    verdict = "SUPPORTED_DIRECT" if n_mot_sig >= 1 else "CONTEXT_DEPENDENT"

    env = make_110h_envelope(
        study_id="110HvE",
        title="Axonal Mitochondrial Transport and Energy-Production Dissociation",
        track="Track II: Functional Mitochondrial Validation",
        axis_a_score=95,
        axis_b_evidence_tier="E5" if n_mot_sig >= 1 else "E3",
        scientific_verdict=verdict,
        execution_status="COMPLETED",
        inference_unit="Biological replicate means (individual mitochondria never treated as independent N)",
        mechanistic_ceiling="Direct axonal transport measurements in iPSC motor neurons; genotype-specific dissociation from respiration.",
        summary={
            "n_genotypes_tracked": len(mut_lines),
            "n_transport_contrasts": len(df_t),
            "motile_fraction_impaired_p05": n_mot_sig,
            "transport_fdr05_count": int((df_t["q_value"] < 0.05).sum()),
        },
        datasets_used=["D06_Transport_MOESM10", "D04_Seahorse_MOESM10"],
        outputs=[
            "110HvE/110HvE_results.json",
            "110HvE/110HvE_TRANSPORT_EFFECTS.tsv",
            "110HvE/110HvE_RESPIRATION_TRANSPORT_CONCORDANCE.tsv",
            "110HvE/110HvE_GENOTYPE_HETEROGENEITY.tsv",
        ],
        enter_genomics_methods=["replicate_blocked_transport_welch", "enter_core_bh_fdr"],
    )
    write_strict_json(out_dir / "110HvE_results.json", env)
    return env


def run_110hvf() -> dict[str, Any]:
    """110HvF: Nuclear-Mitochondrial Transcriptional Imbalance Across ALS Genotypes."""
    root = get_results_dir()
    out_dir = root / "110HvF"
    out_dir.mkdir(parents=True, exist_ok=True)

    df_nuc1 = _read_moesm_sheet("Figure_5c")
    df_nuc2 = _read_moesm_sheet("Figure_5e")
    df_mt = _read_moesm_sheet("Figure_5g")

    for df, cols in [(df_nuc1, ["COX6A1", "NDUFS6", "NDUFA12"]), (df_nuc2, ["ATP5MF", "COX7C", "NDUFB9"]), (df_mt, ["MT-CO3", "MT-ND3", "MT-ATP6"])]:
        for c in cols:
            if c in df.columns:
                df[c] = pd.to_numeric(df[c], errors="coerce")
        df["Line"] = df["Line"].astype(str).str.strip()

    # Merge by Cell_ID to compute per-cell nuclear vs mito OXPHOS scores
    m = df_nuc1[["Cell_ID", "Line", "Celltype", "COX6A1", "NDUFS6", "NDUFA12"]].merge(
        df_nuc2[["Cell_ID", "ATP5MF", "COX7C", "NDUFB9"]], on="Cell_ID", how="inner"
    ).merge(
        df_mt[["Cell_ID", "MT-CO3", "MT-ND3", "MT-ATP6"]], on="Cell_ID", how="inner"
    )
    m["nuclear_oxphos"] = m[["COX6A1", "NDUFS6", "NDUFA12", "ATP5MF", "COX7C", "NDUFB9"]].mean(axis=1)
    m["mito_encoded_oxphos"] = m[["MT-CO3", "MT-ND3", "MT-ATP6"]].mean(axis=1)
    m["nuc_minus_mt_polarity"] = m["nuclear_oxphos"] - m["mito_encoded_oxphos"]

    ctrl_key = next((l for l in m["Line"].unique() if "ctrl" in l.lower() or "control" in l.lower()), "CTRL")
    ctrl_df = m[m["Line"] == ctrl_key]
    rows = []
    for line in sorted(m["Line"].unique()):
        if line == ctrl_key:
            continue
        sub = m[m["Line"] == line]
        r_nuc = welch_contrast(sub["nuclear_oxphos"].to_numpy(), ctrl_df["nuclear_oxphos"].to_numpy())
        r_mt = welch_contrast(sub["mito_encoded_oxphos"].to_numpy(), ctrl_df["mito_encoded_oxphos"].to_numpy())
        opp = bool(
            r_nuc["diff"] is not None and r_mt["diff"] is not None
            and np.sign(r_nuc["diff"]) != np.sign(r_mt["diff"])
        )
        rows.append({
            "genotype": line, "n_cells": int(len(sub)),
            "nuclear_diff": r_nuc["diff"], "nuclear_p": r_nuc["p_value"],
            "mito_encoded_diff": r_mt["diff"], "mito_encoded_p": r_mt["p_value"],
            "opposite_polarity": opp,
        })
    df_pol = pd.DataFrame(rows)
    df_pol.to_csv(out_dir / "110HvF_nuclear_vs_mito_polarity.tsv", sep="\t", index=False)

    n_opp = int(df_pol["opposite_polarity"].sum())
    env = make_110h_envelope(
        study_id="110HvF",
        title="Nuclear-Mitochondrial Transcriptional Imbalance Across ALS Genotypes",
        track="Track II: Functional Mitochondrial Validation",
        axis_a_score=90,
        axis_b_evidence_tier="E3",
        scientific_verdict="CONTEXT_DEPENDENT" if n_opp >= 1 else "PARTIALLY_SUPPORTED",
        execution_status="COMPLETED",
        inference_unit="Single-cell motor-neuron genotype strata (whole-cell scRNA; snRNA explicitly not conflated)",
        mechanistic_ceiling="Whole-cell scRNA nuclear vs mtDNA polarity; single-nucleus depletion is explicitly excluded as a proxy.",
        summary={
            "n_cells_analyzed": int(len(m)),
            "n_genotypes_compared": int(len(df_pol)),
            "genotypes_with_opposite_nuclear_vs_mt_polarity": n_opp,
            "control_reference": ctrl_key,
        },
        datasets_used=["D03_GSE226482_MOESM10"],
        outputs=["110HvF/110HvF_results.json", "110HvF/110HvF_nuclear_vs_mito_polarity.tsv"],
        enter_genomics_methods=["compartment_polarity_welch"],
    )
    write_strict_json(out_dir / "110HvF_results.json", env)
    return env


def run_110hvg() -> dict[str, Any]:
    """110HvG: NAD Metabolism: Compensation, Vulnerability or Cell Composition?"""
    root = get_results_dir()
    out_dir = root / "110HvG"
    out_dir.mkdir(parents=True, exist_ok=True)

    nad_genes = FROZEN_36_MODULES["H03"]["genes"]
    # Check Schweingruber DEGs (Figure_1i_&_3h) for NAD anchor perturbation in motor neurons
    df_deg = _read_moesm_sheet("Figure_1i_&_3h")
    gene_col = next((c for c in df_deg.columns if c.lower() == "gene"), df_deg.columns[1])
    line_col = next((c for c in df_deg.columns if "cell_line" in c.lower()), df_deg.columns[0])
    reg_col = next((c for c in df_deg.columns if "reg" in c.lower()), df_deg.columns[2])
    df_deg[gene_col] = df_deg[gene_col].astype(str).str.upper().str.strip()
    nad_hits = df_deg[df_deg[gene_col].isin(set(nad_genes))].copy()
    nad_hits.to_csv(out_dir / "110HvG_nad_mn_deg_hits.tsv", sep="\t", index=False)

    # Also check GTEx v10 median TPM for CNS vs peripheral tissue baseline expression of SARM1/NMNAT2/NAMPT/CD38
    gtex_path = curl_fetch(
        "https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz",
        "GTEx_v10_median_tpm.gct.gz",
        max_mb=60,
        timeout=90,
    )
    gtex = pd.read_csv(gtex_path, sep="\t", skiprows=2)
    gtex["Description"] = gtex["Description"].astype(str).str.upper()
    sub_gtex = gtex[gtex["Description"].isin(set(nad_genes))].set_index("Description")
    brain_cols = [c for c in sub_gtex.columns if "Brain" in c]
    spinal_cols = [c for c in brain_cols if "Spinal" in c]
    blood_cols = [c for c in sub_gtex.columns if "Whole Blood" in c or "Whole_Blood" in c]

    logo_rows = []
    for g in nad_genes:
        if g in sub_gtex.index:
            b_med = float(sub_gtex.loc[g, brain_cols].median()) if brain_cols else 0.0
            s_med = float(sub_gtex.loc[g, spinal_cols].median()) if spinal_cols else 0.0
            bl_med = float(sub_gtex.loc[g, blood_cols].median()) if blood_cols else 0.0
            logo_rows.append({
                "gene": g,
                "brain_median_tpm": round(b_med, 3),
                "spinal_cord_tpm": round(s_med, 3),
                "whole_blood_tpm": round(bl_med, 3),
                "cns_vs_blood_log2ratio": round(float(np.log2((b_med + 1.0) / (bl_med + 1.0))), 3),
            })
    df_logo = pd.DataFrame(logo_rows)
    df_logo.to_csv(out_dir / "110HvG_nad_cns_vs_blood_decomposition.tsv", sep="\t", index=False)

    nmnat2_ratio = float(df_logo.loc[df_logo["gene"] == "NMNAT2", "cns_vs_blood_log2ratio"].iloc[0]) if "NMNAT2" in set(df_logo["gene"]) else 0.0
    sarm1_ratio = float(df_logo.loc[df_logo["gene"] == "SARM1", "cns_vs_blood_log2ratio"].iloc[0]) if "SARM1" in set(df_logo["gene"]) else 0.0
    cd38_ratio = float(df_logo.loc[df_logo["gene"] == "CD38", "cns_vs_blood_log2ratio"].iloc[0]) if "CD38" in set(df_logo["gene"]) else 0.0

    env = make_110h_envelope(
        study_id="110HvG",
        title="NAD Metabolism: Compensation, Vulnerability or Cell Composition?",
        track="Track II: Functional Mitochondrial Validation",
        axis_a_score=92,
        axis_b_evidence_tier="E3",
        scientific_verdict="CONTEXT_DEPENDENT",
        execution_status="COMPLETED",
        inference_unit="Gene-level tissue & motor-neuron DEG decomposition (LOGO)",
        mechanistic_ceiling="Transcript abundance is NOT a direct measurement of NAD concentration, SARM1 enzymatic activity, or NAD consumption.",
        summary={
            "nad_genes_evaluated": len(df_logo),
            "mn_deg_hits_in_schweingruber": int(len(nad_hits)),
            "NMNAT2_cns_vs_blood_log2ratio": nmnat2_ratio,
            "SARM1_cns_vs_blood_log2ratio": sarm1_ratio,
            "CD38_cns_vs_blood_log2ratio": cd38_ratio,
            "neuronal_vs_immune_split_confirmed": bool(nmnat2_ratio > 2.0 and sarm1_ratio > 1.0),
        },
        datasets_used=["D03_GSE226482_MOESM10", "GTEx_v10_median_TPM"],
        outputs=[
            "110HvG/110HvG_results.json",
            "110HvG/110HvG_nad_mn_deg_hits.tsv",
            "110HvG/110HvG_nad_cns_vs_blood_decomposition.tsv",
        ],
        enter_genomics_methods=["nad_anchor_logo_decomposition", "cns_peripheral_polarity"],
    )
    write_strict_json(out_dir / "110HvG_results.json", env)
    return env


def run_110hvh() -> dict[str, Any]:
    """110HvH: Functional Reserve Adjudication of Original Claim C02 (strict genotype separation)."""
    root = get_results_dir()
    out_dir = root / "110HvH"
    out_dir.mkdir(parents=True, exist_ok=True)

    # Read 110HvD and 110HvE live outcomes
    import json
    d_env = json.loads((root / "110HvD" / "110HvD_results.json").read_text(encoding="utf-8"))
    e_env = json.loads((root / "110HvE" / "110HvE_results.json").read_text(encoding="utf-8"))

    evidence_partition = [
        {"modality": "OXPHOS mRNA (bulk/scRNA)", "identifies_functional_reserve": False, "status_110H": "MEASURED_PROXY"},
        {"modality": "NAD-pathway mRNA", "identifies_functional_reserve": False, "status_110H": "MEASURED_PROXY"},
        {"modality": "Mitochondrial protein (TOM22)", "identifies_functional_reserve": False, "status_110H": "MEASURED_FUS_TARDBP"},
        {"modality": "Direct Seahorse respiration (FUS/TARDBP)", "identifies_functional_reserve": True, "status_110H": f"MEASURED_LIVE ({d_env['summary']['seahorse_nominal05_impaired']} impaired)"},
        {"modality": "Direct axonal mitochondrial transport (FUS/TARDBP)", "identifies_functional_reserve": True, "status_110H": f"MEASURED_LIVE ({e_env['summary']['motile_fraction_impaired_p05']} impaired)"},
        {"modality": "Direct C9orf72 motor-neuron respiration & electrophysiology", "identifies_functional_reserve": True, "status_110H": bot_miss("DIRECT_FUNCTION_NOT_MEASURED")},
    ]
    pd.DataFrame(evidence_partition).to_csv(out_dir / "110HvH_C02_evidence_partition.tsv", sep="\t", index=False)

    # Do NOT auto-close C9orf72 C02 using FUS/TARDBP models!
    c02_outcome = "C02_PARTIAL_CROSS_GENOTYPE_SUPPORT"

    env = make_110h_envelope(
        study_id="110HvH",
        title="Functional Reserve Adjudication of Original Claim C02",
        track="Track II: Functional Mitochondrial Validation",
        axis_a_score=96,
        axis_b_evidence_tier="E3",
        scientific_verdict="PARTIALLY_SUPPORTED",
        execution_status="COMPLETED_PARTIAL_BOT_MISS",
        inference_unit="Cross-genotype functional evidence partition",
        mechanistic_ceiling="FUS/TARDBP direct respiration & transport do NOT close C9orf72-specific synaptic reserve.",
        summary={
            "c02_adjudication_code": c02_outcome,
            "fus_tardbp_respiration_direct_support": d_env["two_axis_grade"]["scientific_verdict"],
            "fus_tardbp_transport_direct_support": e_env["two_axis_grade"]["scientific_verdict"],
            "c9_specific_direct_electrophysiology_available": False,
        },
        datasets_used=["D04_Seahorse_MOESM10", "D06_Transport_MOESM10"],
        outputs=["110HvH/110HvH_results.json", "110HvH/110HvH_C02_evidence_partition.tsv"],
        bot_miss_entries=[{
            "study_id": "110HvH",
            "missing_type": "DIRECT_FUNCTION_NOT_MEASURED",
            "detail": "Public replicate-level C9orf72 motor-neuron electrophysiology and Seahorse numerical source tables not verified; C02 remains C02_PARTIAL_CROSS_GENOTYPE_SUPPORT rather than closed for C9orf72.",
        }],
        enter_genomics_methods=["strict_evidence_partition_adjudication"],
    )
    write_strict_json(out_dir / "110HvH_results.json", env)
    return env
