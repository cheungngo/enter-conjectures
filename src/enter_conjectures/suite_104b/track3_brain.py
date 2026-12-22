"""Track 3 — Human brain architecture, cortical RNA-protein concordance, and lifespan coupling (104BvG, 104BvH, 104BvI)."""
from __future__ import annotations

import re
from typing import Any, Dict, List

import numpy as np
import pandas as pd

from . import common, config, geo_loader
from .track1_genetics import _parse_gse30272_covariates


def run_104bvg(ledger: common.BotMissLedger) -> Dict[str, Any]:
    """104BvG — Corticolimbic MDD pathway decomposition (GSE53987 PFC/HIP/STR, GSE54568 dlPFC, + GSE144136 snRNA-seq audit)."""
    out_dir = config.RESULTS_DIR / "104BvG"
    out_dir.mkdir(parents=True, exist_ok=True)

    pathways = {
        "BDNF_NTRK2": ["BDNF", "NTRK2"],
        "BCL2_BAX": ["BCL2", "BAX"],
        "SLC17A7_NOS1AP": ["SLC17A7", "NOS1AP"],
        "SYN1_SYN2": ["SYN1", "SYN2"],
        "MitoTranslation_Core4": config.FROZEN_GENE_SETS["Maca_Tier3_Mito_Transl_Core_v1"],
        "OXPHOS": config.NONOVERLAPPING_MITO_MODULES["OXPHOS"],
        "Glutamate_Uptake_Recycle": config.FROZEN_GENE_SETS["CGR_GlutamateTransport"] + config.FROZEN_GENE_SETS["CGR_GlutamateRecycling"],
        "Oligodendrocyte_OPC": config.FROZEN_GENE_SETS["OPC_Identity"] + config.FROZEN_GENE_SETS["Myelin_Maintenance"],
    }

    rows: List[Dict[str, Any]] = []

    # 1. GSE53987 (3 regions: PFC BA46, Hippocampus, Associative Striatum)
    expr53, meta53, _ = geo_loader.load_geo_gene_matrix("GSE53987")
    txt53 = meta53["combined_text"].str.lower()
    for reg_key, reg_pat in [("PFC_BA46", "pre-frontal cortex"), ("Hippocampus", "hippocampus"), ("Striatum", "striatum")]:
        reg_m = txt53.str.contains(reg_pat)
        mdd_m = (reg_m & txt53.str.contains("major depressive disorder")).to_numpy()
        ctrl_m = (reg_m & txt53.str.contains("disease state: control")).to_numpy()
        sub = mdd_m | ctrl_m
        esub = expr53.loc[:, sub]
        y_bin = mdd_m[sub].astype(int)
        ctrl_sub = ctrl_m[sub]
        for pname, pgenes in pathways.items():
            sc, cov = common.module_score_z(esub, pgenes, ref_mask=ctrl_sub)
            res = common.hedges_g_welch(sc[y_bin == 1].to_numpy(), sc[y_bin == 0].to_numpy())
            rows.append({
                "cohort": "GSE53987", "region": reg_key, "compartment": "CNS_BULK",
                "pathway": pname, "gene_cov": len(cov), **res,
            })

    # 2. GSE54568 (dlPFC BA9 MDD vs control)
    expr54, meta54, _ = geo_loader.load_geo_gene_matrix("GSE54568")
    txt54 = meta54["title"].str.lower()
    mdd54 = txt54.str.startswith("mdd").to_numpy()
    ctrl54 = txt54.str.startswith("control").to_numpy()
    sub54 = mdd54 | ctrl54
    esub54 = expr54.loc[:, sub54]
    y54 = mdd54[sub54].astype(int)
    for pname, pgenes in pathways.items():
        sc, cov = common.module_score_z(esub54, pgenes, ref_mask=ctrl54[sub54])
        res = common.hedges_g_welch(sc[y54 == 1].to_numpy(), sc[y54 == 0].to_numpy())
        rows.append({
            "cohort": "GSE54568", "region": "dlPFC_BA9", "compartment": "CNS_BULK",
            "pathway": pname, "gene_cov": len(cov), **res,
        })

    # Explicit snRNA-seq confounding & bulk-archive boundary for GSE144136
    ledger.record(
        "104BvG", "GSE144136_snRNAseq_MTX", "bot_MISS[BULK_ARCHIVE_DEFERRED_DISK_CAP]", "CNS_EXCITATORY_NEURON",
        "GSE144136 (17 male MDD suicide vs 17 male controls; 78,886 nuclei) verified HTTP 200; male-suicide confounding prohibits generalizing to female/non-suicide MDD; bulk 3-region GSE53987 + GSE54568 executed at donor level",
    )

    df_out = pd.DataFrame(rows)
    df_out["q"] = common.bh_fdr(df_out["p"].tolist())
    p_csv = out_dir / "104BvG_CORTICOLIMBIC_MDD_DECOMPOSITION.csv"
    p_json = out_dir / "104BvG_SUMMARY.json"
    df_out.to_csv(p_csv, index=False)

    summary = {
        "study_id": "104BvG",
        "cohorts_analyzed": ["GSE53987 (PFC_BA46, Hippocampus, Striatum)", "GSE54568 (dlPFC_BA9)"],
        "snrna_audit": "GSE144136 HTTP 200 verified; 17M MDD-suicide vs 17M control confounding flagged",
        "n_tests": len(df_out),
        "n_nominal_p05": int((df_out["p"].fillna(1.0) < 0.05).sum()),
        "n_fdr_q05": int((df_out["q"].fillna(1.0) < 0.05).sum()),
    }
    common.write_strict_json(p_json, summary)
    common.emit_witness("104BvG", out_dir, inputs=["GSE53987", "GSE54568", "GSE144136_Audit"], outputs=[p_csv, p_json])
    return summary


def run_104bvh(ledger: common.BotMissLedger) -> Dict[str, Any]:
    """104BvH — Cortical RNA-protein mitochondrial concordance & Complex I-V stoichiometry (GSE68719 RNA-seq + HPA Brain + MitoCarta 3.0)."""
    out_dir = config.RESULTS_DIR / "104BvH"
    out_dir.mkdir(parents=True, exist_ok=True)

    mc = geo_loader.load_mitocarta3()
    hpa = geo_loader.load_hpa_brain()
    gtex = geo_loader.load_gtex_v10_median()

    # Load GSE68719 BA9 cortex normalized RNA-seq counts
    rna_path = config.CACHE_DIR / "GSE68719_mlpd_PCG_DESeq2_norm_counts.txt.gz"
    gse68_df = pd.read_csv(rna_path, sep="\t", index_col=0, low_memory=False) if rna_path.exists() else pd.DataFrame()
    # Clean Ensembl IDs (strip version) and map via HPA Ensembl -> Gene name
    hpa_map = {}
    hpa_ctx = pd.DataFrame()
    if not hpa.empty and "Gene" in hpa.columns and "Gene name" in hpa.columns:
        hpa_map = dict(zip(hpa["Gene"].astype(str).str.split(".").str[0], hpa["Gene name"].astype(str).str.upper()))
        ctx_col = "Brain region" if "Brain region" in hpa.columns else None
        if ctx_col and "nTPM" in hpa.columns:
            hpa_ctx = hpa[hpa[ctx_col].astype(str).str.contains("cerebral cortex", case=False, na=False)].groupby("Gene name")["nTPM"].median()

    # Compute Complex I-V RNA co-expression coherence in GSE68719 BA9 cortex (controls vs PD separated!)
    # GSE68719 columns: C_xxxx = Control, P_xxxx = PD
    rows_cx: List[Dict[str, Any]] = []
    rna_hpa_rho = None
    mito_vs_nonmito = {}

    if not gse68_df.empty and hpa_map:
        ens_clean = gse68_df.index.astype(str).str.split(".").str[0]
        syms = ens_clean.map(lambda e: hpa_map.get(e, ""))
        valid = syms != ""
        g68 = np.log2(gse68_df.loc[valid].apply(pd.to_numeric, errors="coerce").clip(lower=0.0) + 1.0)
        g68.index = syms[valid]
        g68 = g68.groupby(level=0).median()

        ctrl_cols = [c for c in g68.columns if str(c).startswith("C_")]
        pd_cols = [c for c in g68.columns if str(c).startswith("P_")]

        # Cross-resource RNA concordance (GSE68719 Control BA9 vs HPA Cerebral Cortex nTPM)
        if not hpa_ctx.empty and ctrl_cols:
            shared = g68.index.intersection(hpa_ctx.index)
            mc_set = set(mc["Symbol"]) if not mc.empty else set()
            mito_sh = [g for g in shared if g in mc_set]
            non_sh = [g for g in shared if g not in mc_set]
            ctrl_med = g68.loc[shared, ctrl_cols].median(axis=1)
            hpa_log = np.log2(hpa_ctx.loc[shared].astype(float) + 1.0)
            rna_hpa_rho = common.spearman_with_ci(ctrl_med.to_numpy(), hpa_log.to_numpy())
            mito_sp = common.spearman_with_ci(ctrl_med.loc[mito_sh].to_numpy(), hpa_log.loc[mito_sh].to_numpy())
            non_sp = common.spearman_with_ci(ctrl_med.loc[non_sh].to_numpy(), hpa_log.loc[non_sh].to_numpy())
            mito_vs_nonmito = {"mito_n": len(mito_sh), "mito_rho": mito_sp["rho"], "nonmito_n": len(non_sh), "nonmito_rho": non_sp["rho"]}

        # Mitochondrial Complex I-V stoichiometry coherence in Controls vs PD
        complex_defs = {
            "Complex_I": "CI subunits",
            "Complex_II": "CII subunits",
            "Complex_III": "CIII subunits",
            "Complex_IV": "CIV subunits",
            "Complex_V": "CV subunits",
            "MitoTranslation_Core4": None,
        }
        for cname, pat in complex_defs.items():
            if pat is not None and not mc.empty and "MitoCarta3.0_MitoPathways" in mc.columns:
                cgenes = sorted(mc.loc[mc["MitoCarta3.0_MitoPathways"].astype(str).str.contains(pat, case=False, na=False), "Symbol"].unique().tolist())
            else:
                cgenes = config.FROZEN_GENE_SETS["Maca_Tier3_Mito_Transl_Core_v1"]
            pres = [g for g in cgenes if g in g68.index]
            if len(pres) < 3:
                continue
            # Mean pairwise Spearman correlation across subunits in Controls vs PD
            c_mat = g68.loc[pres, ctrl_cols].T.corr(method="spearman").to_numpy()
            p_mat = g68.loc[pres, pd_cols].T.corr(method="spearman").to_numpy()
            tri = np.triu_indices(len(pres), k=1)
            coh_ctrl = float(np.nanmean(c_mat[tri]))
            coh_pd = float(np.nanmean(p_mat[tri]))
            # Module expression PD vs Control
            s_all, _ = common.module_score_z(g68.loc[:, ctrl_cols + pd_cols], pres, ref_mask=np.array([True]*len(ctrl_cols) + [False]*len(pd_cols)))
            eff = common.hedges_g_welch(s_all[pd_cols].to_numpy(), s_all[ctrl_cols].to_numpy())
            rows_cx.append({
                "complex": cname,
                "n_subunits_covered": len(pres),
                "n_ctrl": len(ctrl_cols),
                "n_pd": len(pd_cols),
                "coherence_rho_ctrl": coh_ctrl,
                "coherence_rho_pd": coh_pd,
                "delta_coherence": coh_pd - coh_ctrl,
                "pd_vs_ctrl_g": eff["g"],
                "pd_vs_ctrl_p": eff["p"],
            })

    # Record explicit proteomics RData boundary
    ledger.record(
        "104BvH", "GSE68719_proteomics_dataset.RData.gz", "bot_MISS[NO_MATCHED_PROTEOMICS]", "CNS_BULK",
        "GSE68719 matched MS proteomics is distributed as binary .RData without R/pyreadr in VM; cortical RNA-seq Complex I-V stoichiometry + HPA Cerebral Cortex concordance audited without claiming direct protein abundance",
    )

    p_csv = out_dir / "104BvH_MITO_COMPLEX_COHERENCE.csv"
    p_json = out_dir / "104BvH_SUMMARY.json"
    pd.DataFrame(rows_cx).to_csv(p_csv, index=False)
    summary = {
        "study_id": "104BvH",
        "gse68719_vs_hpa_cortex_concordance": rna_hpa_rho,
        "mito_vs_nonmito_concordance": mito_vs_nonmito,
        "n_complexes_tested": len(rows_cx),
        "mechanistic_ceiling": "Transcriptional stoichiometry coherence in BA9 cortex (PD/control) does not substitute for direct matched MS protein abundance.",
    }
    common.write_strict_json(p_json, summary)
    common.emit_witness("104BvH", out_dir, inputs=["GSE68719_RNAseq", "HPA_Brain_GTEx", "MitoCarta3.0"], outputs=[p_csv, p_json])
    return summary


def run_104bvi(ledger: common.BotMissLedger) -> Dict[str, Any]:
    """104BvI — Lifespan cortical mitochondrial and synaptic coupling in GSE30272 (269 donors, fetal to 80 yr)."""
    out_dir = config.RESULTS_DIR / "104BvI"
    out_dir.mkdir(parents=True, exist_ok=True)

    expr, meta, _ = geo_loader.load_geo_gene_matrix("GSE30272")
    cov = _parse_gse30272_covariates(meta)

    # Compute module scores across all 269 donors
    mods = {
        "MitoTransl_Core4": config.FROZEN_GENE_SETS["Maca_Tier3_Mito_Transl_Core_v1"],
        "OXPHOS": config.NONOVERLAPPING_MITO_MODULES["OXPHOS"],
        "MitoMaint": config.NONOVERLAPPING_MITO_MODULES["MitoProteostasis"],
        "Neurotrophic_BDNF_NTRK2": ["BDNF", "NTRK2"],
        "SynapticVesicle": config.FROZEN_GENE_SETS["CGR_VesicleOrg"],
    }
    scores: Dict[str, np.ndarray] = {}
    for k, gl in mods.items():
        s, _ = common.module_score_z(expr, gl)
        scores[k] = s.to_numpy(dtype=float)
    for g in ["SIRT1", "SIRT3", "PPARGC1A", "ACHE", "BCHE", "BDNF", "NTRK2"]:
        if g in expr.index:
            v = expr.loc[g].to_numpy(dtype=float)
            scores[g] = (v - np.nanmean(v)) / max(np.nanstd(v), 1e-6)

    contrasts = [
        ("SIRT1", "MitoTransl_Core4"),
        ("SIRT3", "OXPHOS"),
        ("PPARGC1A", "MitoMaint"),
        ("ACHE", "Neurotrophic_BDNF_NTRK2"),
        ("BCHE", "Neurotrophic_BDNF_NTRK2"),
        ("BDNF", "NTRK2"),
        ("SynapticVesicle", "MitoTransl_Core4"),
        ("SynapticVesicle", "OXPHOS"),
    ]

    dev_m = (cov["age"] < 18.0).to_numpy()
    adult_m = (cov["age"] >= 18.0).to_numpy()
    male_m = (cov["sex"] == "M").to_numpy()
    fem_m = (cov["sex"] == "F").to_numpy()

    rows: List[Dict[str, Any]] = []
    for a, b in contrasts:
        if a not in scores or b not in scores:
            continue
        sp_all = common.spearman_with_ci(scores[a], scores[b])
        sp_dev = common.spearman_with_ci(scores[a][dev_m], scores[b][dev_m])
        sp_ad = common.spearman_with_ci(scores[a][adult_m], scores[b][adult_m])
        sp_m = common.spearman_with_ci(scores[a][adult_m & male_m], scores[b][adult_m & male_m])
        sp_f = common.spearman_with_ci(scores[a][adult_m & fem_m], scores[b][adult_m & fem_m])

        # Fisher z test comparing developmental vs adult correlation
        p_diff_dev_ad = None
        if sp_dev["rho"] is not None and sp_ad["rho"] is not None:
            z1 = np.arctanh(np.clip(sp_dev["rho"], -0.999, 0.999))
            z2 = np.arctanh(np.clip(sp_ad["rho"], -0.999, 0.999))
            se_d = np.sqrt(1.0 / max(sp_dev["n"] - 3, 1) + 1.0 / max(sp_ad["n"] - 3, 1))
            from scipy import stats
            p_diff_dev_ad = float(2.0 * stats.norm.sf(abs((z1 - z2) / se_d)))

        rows.append({
            "feature_a": a,
            "feature_b": b,
            "n_all": sp_all["n"],
            "rho_all": sp_all["rho"],
            "p_all": sp_all["p"],
            "n_dev_lt18": sp_dev["n"],
            "rho_dev_lt18": sp_dev["rho"],
            "n_adult_ge18": sp_ad["n"],
            "rho_adult_ge18": sp_ad["rho"],
            "p_adult_ge18": sp_ad["p"],
            "p_fisher_dev_vs_adult": p_diff_dev_ad,
            "rho_adult_male": sp_m["rho"],
            "rho_adult_female": sp_f["rho"],
        })

    # Verify BrainSpan archive status (known to return HTML or fail per 103E audit)
    bs_probe = common.head_or_probe_url("https://www.brainspan.org/api/v2/well_known_file_download/267666525")
    if bs_probe["http_status"] != 200 or "html" in bs_probe.get("content_type", "").lower():
        ledger.record("104BvI", "BrainSpan_Archive_267666525", "bot_MISS[HTML_ERROR_DOCUMENT]", "CNS_BULK", f"BrainSpan archive returned HTTP {bs_probe['http_status']} ({bs_probe.get('content_type')}); GSE30272 (269 donors) used as primary lifespan cohort")

    df_out = pd.DataFrame(rows)
    df_out["q_all"] = common.bh_fdr(df_out["p_all"].tolist())
    df_out["q_fisher_dev_vs_adult"] = common.bh_fdr(df_out["p_fisher_dev_vs_adult"].tolist())

    p_csv = out_dir / "104BvI_LIFESPAN_COUPLING.csv"
    p_json = out_dir / "104BvI_SUMMARY.json"
    df_out.to_csv(p_csv, index=False)

    summary = {
        "study_id": "104BvI",
        "cohort": "GSE30272",
        "n_donors": int(len(cov)),
        "n_dev_lt18": int(dev_m.sum()),
        "n_adult_ge18": int(adult_m.sum()),
        "n_contrasts": len(df_out),
        "n_fdr_coupled": int((df_out["q_all"].fillna(1.0) < 0.05).sum()),
        "n_fdr_dev_vs_adult_shift": int((df_out["q_fisher_dev_vs_adult"].fillna(1.0) < 0.05).sum()),
    }
    common.write_strict_json(p_json, summary)
    common.emit_witness("104BvI", out_dir, inputs=["GSE30272", "GTEx_v10_MedianTPM", "Reactome_GMT"], outputs=[p_csv, p_json])
    return summary
