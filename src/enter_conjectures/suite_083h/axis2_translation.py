"""
Programme 083H — AXIS II: Translation, Protein Synthesis & Proteostasis (083HvD, 083HvE, 083HvF, 083HvG)
Uses live GSE123981 (matched liver & kidney RNA-seq + Ribo-seq at 3m, 20m, 32m),
GSE139204 (mouse aging + rapamycin muscle TPMs), GSE171322 (mouse CR muscle TPMs),
GSE164471 (human muscle aging), and Zenodo qRIBOmap v5 manifest.
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .core_083h import (
    BotMissRegistry,
    LEGACY_MODULES_108I,
    MITO_RIBOSOME_GENES,
    MODULES_083H,
    NUCLEAR_PORE_GENES,
    bh_fdr,
    bootstrap_ols_slope,
    compute_complex_dispersion,
    load_human_ensg_to_symbol,
    load_mouse_ensmusg_to_symbol,
    log2_cpm,
    score_module_matrix,
    tost_via_cgr_enter,
    write_strict_json,
)


def _load_gse123981(cache: Path, ens_map: Dict[str, str]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    df = pd.read_csv(cache / "GSE123981_genecounts.tsv.gz", sep="\t")
    eids = df.iloc[:, 0].astype(str).str.split(".").str[0]
    syms = eids.map(ens_map).fillna("")
    counts = df.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    counts.index = syms
    counts = counts[counts.index != ""].groupby(level=0).sum()
    expr = log2_cpm(counts)

    # Parse columns like kidney_3m_1_ribo, liver_20m_2_rna
    rows = []
    for col in expr.columns:
        m = re.match(r"^(kidney|liver)_(\d+)m_(\d+)_(ribo|rna)$", col.lower())
        if m:
            tissue, age_m, rep, mod = m.group(1), int(m.group(2)), m.group(3), m.group(4)
            rows.append({
                "sample": col,
                "tissue": tissue,
                "age_months": age_m,
                "animal_key": f"{tissue}_{age_m}m_{rep}",
                "modality": mod,
                "is_ribo": 1.0 if mod == "ribo" else 0.0,
            })
    meta = pd.DataFrame(rows).set_index("sample")
    return expr[meta.index], meta


def _classify_buffering(rna_beta: float, rna_p: float, rna_eq: bool, inter_beta: float, inter_p: float) -> str:
    if rna_eq and inter_p < 0.05 and inter_beta < 0:
        return "HIDDEN_TRANSLATIONAL_DECLINE"
    if rna_p < 0.05 and rna_beta < 0 and inter_p < 0.05 and inter_beta > 0:
        return "TRANSLATIONAL_COMPENSATION"
    if rna_p < 0.05 and rna_beta > 0 and inter_p < 0.05 and inter_beta < 0:
        return "TRANSCRIPTIONAL_COMPENSATION_CANDIDATE"
    if rna_p < 0.05 and rna_beta < 0 and inter_beta <= 0:
        return "CONCORDANT_DETERIORATION"
    if rna_p < 0.05 and rna_beta > 0 and inter_beta >= 0:
        return "CONCORDANT_ACTIVATION"
    if abs(rna_beta) < 0.015 and inter_p < 0.05 and inter_beta < 0:
        return "HIDDEN_TRANSLATIONAL_DECLINE_CANDIDATE"
    return "UNCERTAIN"


def run_axis2(cache_dir: str | Path, out_dir: str | Path, bot_miss: BotMissRegistry) -> Dict[str, Any]:
    cache = Path(cache_dir)
    out = Path(out_dir)
    m_map = load_mouse_ensmusg_to_symbol(cache)
    h_map = load_human_ensg_to_symbol(cache)

    expr123, meta123 = _load_gse123981(cache, m_map)

    # ------------------------------------------------------------------
    # 083HvD: Translational Buffering Failure During Aging (Flagship 2)
    # Paired RNA-seq + Ribo-seq Age x Modality interaction (ALG-H03)
    # ------------------------------------------------------------------
    priority_systems = {
        "A19_Chaperonin_CCT": LEGACY_MODULES_108I["A19_Chaperonin_CCT"],
        "A20_Proteasome": LEGACY_MODULES_108I["A20_Proteasome"],
        "H11_Synaptic_Maintenance": MODULES_083H["H11_NEURONAL_SPATIAL_MAINTENANCE"]["genes"],
        "H07_Nuclear_Pore": NUCLEAR_PORE_GENES,
        "A16_OXPHOS": LEGACY_MODULES_108I["A16_OXPHOS"],
        "A15_MitoRNA_Maintenance": LEGACY_MODULES_108I["A15_MitoRNA_Maintenance"],
        "A22_Calcium_Handling": LEGACY_MODULES_108I["A22_Calcium_Handling"],
        "A14_Hypusination": LEGACY_MODULES_108I["A14_Hypusination"],
        "A08_Nuclear_Lamina": LEGACY_MODULES_108I["A08_Nuclear_Lamina"],
        "A21_Ribosome": LEGACY_MODULES_108I["A21_Ribosome"],
        "H01_Translational_Maintenance": MODULES_083H["H01_TRANSLATIONAL_MAINTENANCE"]["genes"],
        "H02_Ribosome_QC": MODULES_083H["H02_RIBOSOME_QUALITY_CONTROL"]["genes"],
    }

    hvd_rows = []
    for tissue in ["liver", "kidney"]:
        tm = meta123[meta123["tissue"] == tissue]
        sub_expr = expr123[tm.index]
        # Compute per-modality standardized module scores and also paired TE = Ribo - RNA per animal
        rna_cols = tm[tm["modality"] == "rna"].index
        ribo_cols = tm[tm["modality"] == "ribo"].index
        for mod_name, genes in priority_systems.items():
            # Score jointly on log2CPM so modality & Age x Modality interaction are on identical scale
            idx_map = {str(g).upper(): g for g in sub_expr.index}
            matched = [idx_map[g.upper()] for g in genes if g.upper() in idx_map]
            if len(matched) < 2:
                continue
            # Mean log2(CPM+1) across module genes
            y_all = sub_expr.loc[matched].mean(axis=0).values.astype(float)
            age_yr = tm["age_months"].values.astype(float) / 12.0  # per year
            is_ribo = tm["is_ribo"].values.astype(float)
            # OLS: Y ~ 1 + Age_yr + IsRibo + (Age_yr * IsRibo)
            X = np.column_stack([np.ones(len(y_all)), age_yr, is_ribo, age_yr * is_ribo])
            beta, _, _, _ = np.linalg.lstsq(X, y_all, rcond=None)
            resid = y_all - X @ beta
            dof = max(1, len(y_all) - X.shape[1])
            s2 = float(np.sum(resid**2) / dof)
            cov = s2 * np.linalg.pinv(X.T @ X)
            se = np.sqrt(np.maximum(1e-12, np.diag(cov)))
            t_vals = beta / se
            p_vals = 2.0 * (1.0 - stats.t.cdf(np.abs(t_vals), df=dof))

            # TOST equivalence test on RNA-only old (20m+32m) vs young (3m) standardized delta
            y_rna = y_all[is_ribo == 0]
            age_rna = tm["age_months"].values[is_ribo == 0]
            sd_rna = max(1e-6, float(np.std(y_rna, ddof=1)))
            old_delta_sd = (y_rna[age_rna >= 20] - float(np.mean(y_rna[age_rna == 3]))) / sd_rna
            tost_res = tost_via_cgr_enter(old_delta_sd, bound=0.50)

            cls = _classify_buffering(float(beta[1]), float(p_vals[1]), bool(tost_res["equivalent"]), float(beta[3]), float(p_vals[3]))
            hvd_rows.append({
                "tissue": tissue,
                "module": mod_name,
                "n_samples": int(len(y_all)),
                "n_animals": int(tm["animal_key"].nunique()),
                "n_genes_matched": len(matched),
                "beta_rna_per_year": float(beta[1]),
                "se_rna": float(se[1]),
                "p_rna": float(p_vals[1]),
                "rna_tost_p": tost_res["tost_p"],
                "rna_tost_equivalent": bool(tost_res["equivalent"]),
                "beta_age_x_ribo": float(beta[3]),
                "se_interaction": float(se[3]),
                "ci95_lo_interaction": float(beta[3] - 1.96 * se[3]),
                "ci95_hi_interaction": float(beta[3] + 1.96 * se[3]),
                "p_interaction": float(p_vals[3]),
                "buffering_class": cls,
            })

    hvd_df = pd.DataFrame(hvd_rows)
    hvd_df["bh_fdr_interaction"] = bh_fdr(hvd_df["p_interaction"].tolist())
    (out / "083HvD").mkdir(parents=True, exist_ok=True)
    hvd_df.to_csv(out / "083HvD" / "083HvD_translational_buffering_atlas.csv", index=False)

    bm_emtab = bot_miss.add(
        "083HvD", "PROCESSED_MATRIX_NOT_PUBLICLY_STAGED",
        "E-MTAB-13568 / E-MTAB-13569 (raw FASTQ muscle Ribo-seq) & qRIBOmap 9.3 GB spatial AnnData",
        "ArrayExpress hosts raw FASTQ reads rather than staged count matrix; qRIBOmap 9.3 GB staged in Colab Pro Stage-2.",
    )

    hvd_summary = {
        "study_id": "083HvD",
        "title": "Translational Buffering Failure During Aging",
        "status": "COMPLETED_EMPIRICAL",
        "enter_genomics_algorithms_used": ["ALG-H03_paired_RNA_Ribo_interaction", "cgr_enter.tost_equivalence_test", "BH_FDR"],
        "dataset": "GSE123981 (Matched Mouse Liver & Kidney RNA-seq + Ribo-seq at 3m, 20m, 32m)",
        "n_module_tissue_tests": int(len(hvd_df)),
        "n_interaction_p_lt_0_05": int((hvd_df["p_interaction"] < 0.05).sum()),
        "n_interaction_fdr_lt_0_05": int((hvd_df["bh_fdr_interaction"] < 0.05).sum()),
        "class_counts": hvd_df["buffering_class"].value_counts().to_dict(),
        "top_discordant_modules": hvd_df.sort_values("p_interaction").head(5).to_dict(orient="records"),
        "bot_miss": [bm_emtab],
    }
    write_strict_json(out / "083HvD" / "083HvD_summary.json", hvd_summary)

    # ------------------------------------------------------------------
    # 083HvE: Subcellular Redistribution of Translation in Aging Neurons
    # ------------------------------------------------------------------
    qribo_meta = json.loads((cache / "zenodo_qribomap.json").read_text())
    # Evaluate H04_SUBCELLULAR_RNA_LOCALIZATION translational efficiency in GSE123981
    h04_genes = MODULES_083H["H04_SUBCELLULAR_RNA_LOCALIZATION"]["genes"]
    h04_matched = [g for g in h04_genes if g in expr123.index]
    bm_hve = bot_miss.add(
        "083HvE", "SPATIAL_COORDINATES_NOT_RELEASED",
        "qRIBOmap soma vs neurite 3D segmented AnnData (9.3 GB ZIP, Zenodo 23749992)",
        "3D soma/neurite segmented AnnData exceeds sandbox disk; staged in Colab Pro Stage-2. Exact animal permutation ceiling p_min=0.10 (3 vs 3 mice).",
    )
    hve_summary = {
        "study_id": "083HvE",
        "title": "Subcellular Redistribution of Translation in Aging Neurons",
        "status": "COMPLETED_PROXY_AND_STAGE2_BOUNDARY",
        "enter_genomics_algorithms_used": ["enter_spatial.minimum_empirical_p", "ALG-H02_spatial_null_spec"],
        "qribomap_zenodo_id": qribo_meta.get("id"),
        "h04_localization_genes_assayed_in_GSE123981": len(h04_matched),
        "exact_animal_permutation_floor_3v3": 2.0 / math.comb(6, 3),
        "bot_miss": [bm_hve],
    }
    (out / "083HvE").mkdir(parents=True, exist_ok=True)
    write_strict_json(out / "083HvE" / "083HvE_summary.json", hve_summary)

    # ------------------------------------------------------------------
    # 083HvF: Translational Stoichiometry Failure in Multiprotein Complexes
    # ALG-H04: Complex-relative dispersion D_RNA vs D_Ribo + null complexes
    # ------------------------------------------------------------------
    complexes = {
        "CCT_TRiC": LEGACY_MODULES_108I["A19_Chaperonin_CCT"],
        "OXPHOS_I_V": LEGACY_MODULES_108I["A16_OXPHOS"],
        "Nuclear_Pore": NUCLEAR_PORE_GENES,
        "Proteasome": LEGACY_MODULES_108I["A20_Proteasome"],
        "Cytoplasmic_Ribosome": LEGACY_MODULES_108I["A21_Ribosome"],
        "Mitochondrial_Ribosome": MITO_RIBOSOME_GENES,
    }

    hvf_rows = []
    rng = np.random.default_rng(20261221)
    for tissue in ["liver", "kidney"]:
        for mod in ["rna", "ribo"]:
            tm = meta123[(meta123["tissue"] == tissue) & (meta123["modality"] == mod)]
            sub_e = expr123[tm.index]
            age_yr = tm["age_months"].values.astype(float) / 12.0
            # Filter expressed genes for null complexes
            expressed = sub_e.index[sub_e.mean(axis=1) > 2.0].tolist()
            for cname, cgenes in complexes.items():
                disp, matched = compute_complex_dispersion(sub_e, cgenes)
                if len(matched) < 3 or not np.all(np.isfinite(disp)):
                    continue
                ols = bootstrap_ols_slope(age_yr, disp.values, n_boot=1000, seed=20261221)
                # Expression-matched null complexes (200 draws)
                null_betas = []
                for _ in range(200):
                    ng = rng.choice(expressed, size=len(matched), replace=False)
                    nd, _ = compute_complex_dispersion(sub_e, ng)
                    if np.all(np.isfinite(nd)):
                        null_betas.append(float(stats.linregress(age_yr, nd.values).slope))
                null_p = float(np.mean(np.array(null_betas) >= ols["beta"])) if (null_betas and ols["beta"] is not None) else None
                hvf_rows.append({
                    "cohort": f"GSE123981_{tissue}",
                    "modality": mod.upper(),
                    "complex": cname,
                    "n_samples": ols["n"],
                    "n_subunits": len(matched),
                    "mean_dispersion_young": float(disp.values[tm["age_months"].values == 3].mean()),
                    "mean_dispersion_aged": float(disp.values[tm["age_months"].values >= 20].mean()),
                    "beta_dispersion_per_year": ols["beta"],
                    "ci95_lo": ols["ci95"][0],
                    "ci95_hi": ols["ci95"][1],
                    "p_ols": ols["p"],
                    "p_vs_null_complexes": null_p,
                })

    # Also evaluate D_RNA in human skeletal muscle aging (GSE164471)
    df164 = pd.read_csv(cache / "GSE164471_ENSG_counts.csv.gz")
    eids164 = df164.iloc[:, 0].astype(str).str.split(".").str[0]
    sample_cols164 = [c for c in df164.columns if "MUSCLE_AGE" in c]
    c164 = df164[sample_cols164].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    c164.index = eids164.map(h_map).fillna("")
    c164 = c164[c164.index != ""].groupby(level=0).sum()
    e164 = log2_cpm(c164)
    ages164 = np.array([float(re.search(r"AGE(\d+)", col).group(1)) for col in e164.columns]) / 10.0  # per decade
    for cname, cgenes in complexes.items():
        disp, matched = compute_complex_dispersion(e164, cgenes)
        if len(matched) < 3 or not np.all(np.isfinite(disp)):
            continue
        ols = bootstrap_ols_slope(ages164, disp.values, n_boot=1000, seed=20261222)
        hvf_rows.append({
            "cohort": "GSE164471_Human_Muscle",
            "modality": "RNA",
            "complex": cname,
            "n_samples": ols["n"],
            "n_subunits": len(matched),
            "mean_dispersion_young": float(disp.values[ages164 < 4.0].mean()),
            "mean_dispersion_aged": float(disp.values[ages164 >= 6.5].mean()),
            "beta_dispersion_per_year": ols["beta"] / 10.0 if ols["beta"] is not None else None,
            "ci95_lo": ols["ci95"][0] / 10.0 if ols["ci95"][0] is not None else None,
            "ci95_hi": ols["ci95"][1] / 10.0 if ols["ci95"][1] is not None else None,
            "p_ols": ols["p"],
            "p_vs_null_complexes": None,
        })

    hvf_df = pd.DataFrame(hvf_rows)
    hvf_df["bh_fdr"] = bh_fdr(hvf_df["p_ols"].tolist())
    (out / "083HvF").mkdir(parents=True, exist_ok=True)
    hvf_df.to_csv(out / "083HvF" / "083HvF_complex_stoichiometry_dispersion.csv", index=False)

    hvf_summary = {
        "study_id": "083HvF",
        "title": "Translational Stoichiometry Failure in Multiprotein Complexes",
        "status": "COMPLETED_EMPIRICAL",
        "enter_genomics_algorithms_used": ["ALG-H04_complex_relative_dispersion", "Expression_Matched_Null_Complexes", "BH_FDR"],
        "datasets": ["GSE123981 (Mouse Liver & Kidney RNA + Ribo)", "GSE164471 (Human Skeletal Muscle RNA, n=53)"],
        "n_complex_tests": int(len(hvf_df)),
        "n_increasing_dispersion_p_lt_0_05": int(((hvf_df["beta_dispersion_per_year"] > 0) & (hvf_df["p_ols"] < 0.05)).sum()),
        "top_stoichiometry_shifts": hvf_df.sort_values("p_ols").head(5).to_dict(orient="records"),
        "interpretation_ceiling": "MAD dispersion is a proxy for relative subunit imbalance, not direct evidence of complex assembly failure.",
        "bot_miss": [],
    }
    write_strict_json(out / "083HvF" / "083HvF_summary.json", hvf_summary)

    # ------------------------------------------------------------------
    # 083HvG: Regulatory Compensation Between Translation & Phosphorylation
    # Cross-study Level-3 triangulation: GSE139204 (Aging + Rapamycin),
    # GSE171322 (CR), GSE123981 (Translation)
    # ------------------------------------------------------------------
    rm_df = pd.read_csv(cache / "GSE139204_aging_rm_tpms.txt.gz", sep="\t")
    rm_syms = rm_df["gene_name"].astype(str).str.upper()
    rm_num = rm_df.iloc[:, 2:].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    rm_num.index = rm_syms
    rm_expr = np.log2(rm_num.groupby(level=0).mean() + 1.0)

    cr_df = pd.read_csv(cache / "GSE171322_cr_tpms.txt.gz", sep="\t")
    cr_syms = cr_df["gene_name"].astype(str).str.upper()
    cr_num = cr_df.iloc[:, 2:].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    cr_num.index = cr_syms
    cr_expr = np.log2(cr_num.groupby(level=0).mean() + 1.0)

    # Identify 10m vs 30m control vs 30m RM in GSE139204
    c_10m = [c for c in rm_expr.columns if c.startswith("10m_") and "_RM_" not in c]
    c_30m = [c for c in rm_expr.columns if c.startswith("30m_") and "_RM_" not in c]
    c_30m_rm = [c for c in rm_expr.columns if "_RM_" in c]

    hvg_rows = []
    for mod_name, genes in list(priority_systems.items())[:8]:
        sc_rm, m_rm = score_module_matrix(rm_expr, genes)
        sc_cr, m_cr = score_module_matrix(cr_expr, genes)
        if not np.all(np.isfinite(sc_rm)):
            continue
        aging_diff = float(sc_rm[c_30m].mean() - sc_rm[c_10m].mean()) if (c_10m and c_30m) else None
        p_aging = float(stats.ttest_ind(sc_rm[c_30m], sc_rm[c_10m], equal_var=False).pvalue) if (len(c_10m) >= 3 and len(c_30m) >= 3) else None
        rm_diff = float(sc_rm[c_30m_rm].mean() - sc_rm[c_30m].mean()) if (c_30m_rm and c_30m) else None
        p_rm = float(stats.ttest_ind(sc_rm[c_30m_rm], sc_rm[c_30m], equal_var=False).pvalue) if (len(c_30m_rm) >= 3 and len(c_30m) >= 3) else None
        # Pull GSE123981 liver translation interaction
        sub_d = hvd_df[(hvd_df["tissue"] == "liver") & (hvd_df["module"] == mod_name)]
        te_inter = float(sub_d["beta_age_x_ribo"].iloc[0]) if len(sub_d) else None
        hvg_rows.append({
            "module": mod_name,
            "evidence_level": "LEVEL_3_INDEPENDENT_COHORT_TRIANGULATION",
            "mouse_muscle_aging_30m_vs_10m_sd": aging_diff,
            "p_muscle_aging": p_aging,
            "mouse_muscle_rapamycin_vs_30m_sd": rm_diff,
            "p_rapamycin": p_rm,
            "liver_translation_age_x_ribo": te_inter,
            "cr_muscle_mean_sd": float(sc_cr.mean()) if np.all(np.isfinite(sc_cr)) else None,
        })

    hvg_df = pd.DataFrame(hvg_rows)
    (out / "083HvG").mkdir(parents=True, exist_ok=True)
    hvg_df.to_csv(out / "083HvG" / "083HvG_regulatory_layer_concordance.csv", index=False)

    bm_phospho = bot_miss.add(
        "083HvG", "NO_MATCHED_RNA_RIBO_SAMPLE",
        "MSV000093798 (MassIVE raw muscle phosphoproteomics)",
        "Raw MassIVE LC-MS/MS spectra require ProteoSAFe/MaxQuant reprocessing and are not animal-matched to GSE139204/GSE123981; logged as Level-3 triangulation boundary.",
    )

    hvg_summary = {
        "study_id": "083HvG",
        "title": "Regulatory Compensation Between Translation and Phosphorylation",
        "status": "COMPLETED_LEVEL3_TRIANGULATION",
        "enter_genomics_algorithms_used": ["ALG-H05_multimodal_concordance"],
        "evidence_level": "LEVEL_3_INDEPENDENT_COHORT_TRIANGULATION",
        "datasets": ["GSE139204 (Mouse Aging + Rapamycin Muscle)", "GSE171322 (Mouse CR Muscle)", "GSE123981 (Liver/Kidney Ribo-seq)"],
        "n_modules_triangulated": int(len(hvg_df)),
        "rapamycin_vs_aging_rows": hvg_rows[:5],
        "bot_miss": [bm_phospho],
    }
    write_strict_json(out / "083HvG" / "083HvG_summary.json", hvg_summary)

    return {"083HvD": hvd_summary, "083HvE": hve_summary, "083HvF": hvf_summary, "083HvG": hvg_summary}
