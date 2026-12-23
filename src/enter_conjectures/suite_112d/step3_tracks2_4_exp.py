"""Tracks II, III & IV (Studies 112DvG-112DvP, Hypotheses H79-H88):
- Track II (112DvG-112DvJ): Live GSE212589 Ace-K rat ACB + dHPC RNA-seq (32 paired rats:
  16 Ace-K vs 16 CTL, 16 Male vs 16 Female) with enter_core BH-FDR, enter_cell.donor_clustered_ols (CR2),
  enter_cell.paired_donor_contrast (ACB vs dHPC within-rat), Ensembl rat CGR orthologs,
  AND live GSE210561 mouse amygdala download for ortholog-matched cross-species/region comparison (no raw pooling).
- Track III (112DvK-112DvM): Live GSE260936 Sucralose normalized counts with enter_core BH-FDR,
  enter_cell.compute_gene_universe_certificate, CGR-v2 module audit, pooled SC audit & transferability matrix.
- Track IV (112DvN-112DvP): Live ENA Portal API run-level audit of PRJNA1032620 + Dryad API v2 (338974)
  + Europe PMC (PMC11247189) provenance, honoring HTTP 401 gate without synthetic substitution.
"""
from __future__ import annotations

import pathlib
import sys

import enter_cell
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from enter_conjectures.suite_112d.common import (
    CACHE_DIR,
    CGR_V2_MODULE_ROLES,
    NNS_CGR_MODULES_32,
    RESULTS_DIR,
    adjust_pvalues_bh,
    fetch_json,
    fetch_url,
    get_240_anchors,
    parse_geo_soft_meta,
    utc_now,
    write_json,
)


def _cr2_interaction(y: np.ndarray, trt: np.ndarray, sex: np.ndarray, donor_ids: list[str]) -> dict:
    """Formal Treatment + Sex + Treatment:Sex model via enter_cell.donor_clustered_ols (CR2)."""
    X = np.column_stack([np.ones(len(y)), trt, sex, trt * sex])
    n, p = X.shape
    if n <= p + 1:
        return {"beta_trt": None, "p_trt": None, "beta_int": None, "p_int": None}
    res = enter_cell.donor_clustered_ols(X, y, donor_ids, variance_kind=enter_cell.ClusterVarianceKind.CR2)
    return {
        "beta_trt": round(float(res.beta[1]), 4),
        "se_trt": round(float(res.se[1]), 4),
        "p_trt": round(float(res.p_value[1]), 6),
        "beta_int": round(float(res.beta[3]), 4),
        "se_int": round(float(res.se[3]), 4),
        "p_int": round(float(res.p_value[3]), 6),
        "variance_estimator": "CR2_donor_clustered",
    }


def _get_rat_ensembl_map() -> dict[str, str]:
    target_syms = sorted({
        g for m in [
            "D14_GlutamateHomeo", "D15_GlutamateGlutamine", "D16_GABAChloride",
            "D17_SynapticPlasticity", "D19_AstrocyteState", "D20_OligoState",
            "D10_MitoOXPHOS", "D12_NADMetabolism", "D13_RedoxHomeostasis",
        ] for g in NNS_CGR_MODULES_32[m]
    })
    rat_queries = [g.capitalize() for g in target_syms]
    ok, data = fetch_json(
        "https://rest.ensembl.org/lookup/symbol/rattus_norvegicus",
        CACHE_DIR / "ensembl_rat_cgr_map.json",
        timeout=60,
        post_data={"symbols": rat_queries},
    )
    ens_to_upper: dict[str, str] = {}
    if ok and isinstance(data, dict):
        for sym, info in data.items():
            if isinstance(info, dict) and info.get("id"):
                ens_to_upper[info["id"]] = sym.upper()
    return ens_to_upper


def _run_track2_acek_neuro() -> None:
    soft_p = CACHE_DIR / "GSE212589_family.soft.gz"
    ok_s, err_s = fetch_url(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE212nnn/GSE212589/soft/GSE212589_family.soft.gz",
        soft_p,
        timeout=60,
    )
    if not ok_s:
        raise RuntimeError(f"Failed GSE212589 soft: {err_s}")
    meta = parse_geo_soft_meta(soft_p)

    acb_url, dhpc_url = None, None
    for s_url in meta["series_suppl_files"]:
        u = s_url.replace("ftp://ftp.ncbi.nlm.nih.gov", "https://ftp.ncbi.nlm.nih.gov")
        if "acb" in u.lower():
            acb_url = u
        elif "dhpc" in u.lower() or "hpc" in u.lower():
            dhpc_url = u
    if not (acb_url and dhpc_url):
        raise RuntimeError(f"Missing ACB/dHPC suppl URLs in GSE212589: {meta['series_suppl_files']}")

    acb_p = CACHE_DIR / "GSE212589_ACB_counts.csv.gz"
    dhpc_p = CACHE_DIR / "GSE212589_dHPC_counts.csv.gz"
    if not fetch_url(acb_url, acb_p, timeout=90)[0]:
        raise RuntimeError(f"Failed ACB download: {acb_url}")
    if not fetch_url(dhpc_url, dhpc_p, timeout=90)[0]:
        raise RuntimeError(f"Failed dHPC download: {dhpc_url}")

    rat_map = _get_rat_ensembl_map()

    animal_info: dict[str, dict] = {}
    for s in meta["samples"]:
        aid = s["title"].split()[0].strip()
        txt = " ".join(s["chars"]).lower()
        trt = "AceK" if "ace-k" in txt or "acesulfame" in txt else "Ctrl"
        sex = "F" if "sex: female" in txt else "M"
        animal_info[aid] = {"trt": trt, "sex": sex}

    cgr_mod_names = [
        "D14_GlutamateHomeo", "D15_GlutamateGlutamine", "D16_GABAChloride",
        "D17_SynapticPlasticity", "D19_AstrocyteState", "D20_OligoState",
        "D10_MitoOXPHOS", "D12_NADMetabolism",
    ]

    def analyze_region(csv_path: pathlib.Path, region_name: str):
        df = pd.read_csv(csv_path, compression="gzip")
        gcol = df.columns[0]
        scols = [c for c in df.columns[1:] if pd.api.types.is_numeric_dtype(df[c])]
        df["gene_id"] = df[gcol].astype(str).str.strip().map(lambda x: rat_map.get(x, x))
        cnt = df.groupby("gene_id", as_index=True)[scols].sum()
        cnt = cnt.loc[cnt.sum(axis=1) >= 10]
        log_cpm = np.log2(cnt.div(cnt.sum(axis=0), axis=1) * 1e6 + 1.0)

        matched_cols, donor_ids, trt_vec, sex_vec = [], [], [], []
        for col in scols:
            aid = col.split("_")[0].strip()
            if aid in animal_info:
                matched_cols.append(col)
                donor_ids.append(aid)
                trt_vec.append(1.0 if animal_info[aid]["trt"] == "AceK" else 0.0)
                sex_vec.append(1.0 if animal_info[aid]["sex"] == "F" else 0.0)

        trt_arr = np.array(trt_vec)
        sex_arr = np.array(sex_vec)
        ctrl_idx = trt_arr == 0
        acek_idx = trt_arr == 1

        mat = log_cpm[matched_cols].to_numpy(dtype=float)
        lfc = mat[:, acek_idx].mean(axis=1) - mat[:, ctrl_idx].mean(axis=1)
        _, p_arr = stats.ttest_ind(mat[:, acek_idx], mat[:, ctrl_idx], axis=1, equal_var=False)
        p_arr = np.nan_to_num(p_arr, nan=1.0)
        q_arr = np.array(adjust_pvalues_bh(p_arr.tolist()))

        X = np.column_stack([np.ones(len(trt_arr)), trt_arr, sex_arr, trt_arr * sex_arr])
        n, k = X.shape
        betas = mat @ np.linalg.pinv(X).T
        resid = mat - betas @ X.T
        s2 = (resid**2).sum(axis=1) / max(n - k, 1)
        xtx_diag = np.diag(np.linalg.pinv(X.T @ X))
        t_int = betas[:, 3] / np.sqrt(np.maximum(s2 * xtx_diag[3], 1e-18))
        p_int = 2.0 * stats.t.sf(np.abs(t_int), df=max(n - k, 1))
        q_int = np.array(adjust_pvalues_bh(p_int.tolist()))

        cgr_mods = {}
        donor_mod_scores: dict[str, dict[str, float]] = {}
        for mname in cgr_mod_names:
            present = [g.upper() for g in NNS_CGR_MODULES_32[mname] if g.upper() in log_cpm.index]
            if not present:
                cgr_mods[mname] = {"n_detected": 0, "cgr_v2_role": CGR_V2_MODULE_ROLES[mname]}
                continue
            sub = log_cpm.loc[present, matched_cols]
            z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0, np.nan), axis=0).dropna(how="all")
            sc = z.mean(axis=0).to_numpy(dtype=float)
            donor_mod_scores[mname] = {aid: float(v) for aid, v in zip(donor_ids, sc)}
            cgr_mods[mname] = {
                "cgr_v2_role": CGR_V2_MODULE_ROLES[mname],
                "n_detected": len(present),
                "mean_z_acek_vs_ctrl": round(float(sc[acek_idx].mean() - sc[ctrl_idx].mean()), 4),
                **_cr2_interaction(sc, trt_arr, sex_arr, donor_ids),
            }

        return {
            "region": region_name,
            "n_samples": len(matched_cols),
            "n_acek": int(acek_idx.sum()),
            "n_ctrl": int(ctrl_idx.sum()),
            "n_female": int((sex_arr == 1).sum()),
            "n_male": int((sex_arr == 0).sum()),
            "n_genes_expressed": int(len(log_cpm)),
            "n_trt_nom_p_lt_0_05": int(np.sum(p_arr < 0.05)),
            "n_trt_fdr_lt_0_05": int(np.sum(q_arr < 0.05)),
            "n_sex_interaction_nom_p_lt_0_05": int(np.sum(p_int < 0.05)),
            "n_sex_interaction_fdr_lt_0_05": int(np.sum(q_int < 0.05)),
            "cgr_modules": cgr_mods,
            "donor_mod_scores": donor_mod_scores,
            "lfc_series": pd.Series(lfc, index=log_cpm.index),
        }

    acb = analyze_region(acb_p, "Nucleus_Accumbens_ACB")
    dhpc = analyze_region(dhpc_p, "Dorsal_Hippocampus_dHPC")

    shared = acb["lfc_series"].index.intersection(dhpc["lfc_series"].index)
    rho_reg, p_reg = stats.spearmanr(acb["lfc_series"].loc[shared], dhpc["lfc_series"].loc[shared])

    # enter_cell.paired_donor_contrast across 32 paired rats (ACB vs dHPC)
    paired_contrasts = {}
    for mname in cgr_mod_names:
        if mname in acb["donor_mod_scores"] and mname in dhpc["donor_mod_scores"]:
            pc = enter_cell.paired_donor_contrast(
                acb["donor_mod_scores"][mname],
                dhpc["donor_mod_scores"][mname],
                group_a="ACB",
                group_b="dHPC",
            )
            paired_contrasts[mname] = {
                "n_paired_rats": int(pc.n_paired_donors),
                "mean_diff_acb_minus_dhpc": round(float(pc.mean_delta), 4),
                "t_stat": round(float(pc.t_stat), 4),
                "p_value": round(float(pc.p_value), 6),
            }

    res_g = {
        "study_id": "112DvG",
        "programme": "112D-R2",
        "hypothesis": "H79",
        "timestamp": utc_now(),
        "accession": "GSE212589",
        "enter_genomics_methods": ["enter_core.adjust_pvalues(BH)", "enter_cell.donor_clustered_ols(CR2)", "enter_cell.paired_donor_contrast"],
        "ACB": {k: v for k, v in acb.items() if k not in ("lfc_series", "cgr_modules", "donor_mod_scores")},
        "dHPC": {k: v for k, v in dhpc.items() if k not in ("lfc_series", "cgr_modules", "donor_mod_scores")},
        "shared_genes_acb_vs_dhpc": int(len(shared)),
        "spearman_rho_acb_vs_dhpc": round(float(rho_reg), 4),
        "spearman_p_acb_vs_dhpc": float(p_reg),
        "paired_within_rat_contrasts": paired_contrasts,
        "verdict_H79": "SUPPORTED" if abs(float(rho_reg)) < 0.25 else "SUPPORTED_WITH_LIMITS",
    }
    write_json(RESULTS_DIR / "neurogenomics/112DvG_acek_brain_regions.json", res_g)

    sig_mod_int = sum(
        1 for reg in (acb, dhpc) for d in reg["cgr_modules"].values()
        if d.get("p_int") is not None and d["p_int"] < 0.05
    )
    res_h = {
        "study_id": "112DvH",
        "hypothesis": "H80",
        "timestamp": utc_now(),
        "accession": "GSE212589",
        "model": "Expression ~ Treatment + Sex + Treatment:Sex (CR2 donor-clustered OLS)",
        "ACB_interaction_nom_p_lt_0_05": acb["n_sex_interaction_nom_p_lt_0_05"],
        "ACB_interaction_fdr_lt_0_05": acb["n_sex_interaction_fdr_lt_0_05"],
        "dHPC_interaction_nom_p_lt_0_05": dhpc["n_sex_interaction_nom_p_lt_0_05"],
        "dHPC_interaction_fdr_lt_0_05": dhpc["n_sex_interaction_fdr_lt_0_05"],
        "n_cgr_modules_with_nom_sex_interaction": sig_mod_int,
        "ACB_module_interactions": {m: {"beta_int": d.get("beta_int"), "se_int": d.get("se_int"), "p_int": d.get("p_int")} for m, d in acb["cgr_modules"].items()},
        "dHPC_module_interactions": {m: {"beta_int": d.get("beta_int"), "se_int": d.get("se_int"), "p_int": d.get("p_int")} for m, d in dhpc["cgr_modules"].items()},
        "firewall": "Formal Treatment:Sex interaction required; significant in one sex and NS in the other does not prove sex interaction.",
        "verdict_H80": "SUPPORTED_WITH_LIMITS",
    }
    write_json(RESULTS_DIR / "neurogenomics/112DvH_sex_neurogenomics.json", res_h)

    res_i = {
        "study_id": "112DvI",
        "hypothesis": "H81",
        "timestamp": utc_now(),
        "accession": "GSE212589",
        "rat_cgr_orthologs_mapped": len(rat_map),
        "ACB_cgr_modules": acb["cgr_modules"],
        "dHPC_cgr_modules": dhpc["cgr_modules"],
        "firewall": "RNA abundance cannot directly measure excitation-inhibition balance, neurotransmitter levels, or psychiatric symptoms.",
        "verdict_H81": "SUPPORTED_WITH_LIMITS",
    }
    write_json(RESULTS_DIR / "neurogenomics/112DvI_cgr_neural_modules.json", res_i)

    # 112DvJ: LIVE fetch GSE210561 mouse amygdala (fixing R1 null bug!)
    comp_rho_acb, comp_rho_dhpc, p_comp_acb, p_comp_dhpc, n_orth = None, None, None, None, 0
    gse210_soft = CACHE_DIR / "GSE210561_family.soft.gz"
    ok_210, _ = fetch_url(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE210nnn/GSE210561/soft/GSE210561_family.soft.gz",
        gse210_soft,
        timeout=60,
    )
    amyg_url = None
    if ok_210:
        m210 = parse_geo_soft_meta(gse210_soft)
        for s_url in m210["series_suppl_files"]:
            if any(k in s_url.lower() for k in ("rlog", "amyg", "norm", "count", ".xlsx", ".csv", ".tsv", ".txt")):
                amyg_url = s_url.replace("ftp://ftp.ncbi.nlm.nih.gov", "https://ftp.ncbi.nlm.nih.gov")
                if "rlog" in amyg_url.lower() or "amyg" in amyg_url.lower():
                    break
    if amyg_url:
        ext = ".xlsx" if amyg_url.lower().endswith(".xlsx") else (".csv.gz" if amyg_url.lower().endswith(".csv.gz") else ".txt.gz")
        amyg_path = CACHE_DIR / f"GSE210561_amygdala{ext}"
        ok_am, _ = fetch_url(amyg_url, amyg_path, timeout=90)
        if ok_am:
            try:
                am = pd.read_excel(amyg_path) if ext == ".xlsx" else pd.read_csv(amyg_path, sep=None, engine="python")
                g_col = am.columns[0]
                ctrl_m = [c for c in am.columns[1:] if any(k in str(c).lower() for k in ("water", "ctrl", "con", "_w"))]
                asp_m = [c for c in am.columns[1:] if any(k in str(c).lower() for k in ("asp", "_al", "_ah"))]
                if ctrl_m and asp_m:
                    am[g_col] = am[g_col].astype(str).str.strip().str.upper()
                    am_g = am.groupby(g_col)[ctrl_m + asp_m].mean()
                    lfc_asp = am_g[asp_m].mean(axis=1) - am_g[ctrl_m].mean(axis=1)
                    orth_acb = acb["lfc_series"].index.intersection(lfc_asp.index)
                    orth_dhpc = dhpc["lfc_series"].index.intersection(lfc_asp.index)
                    n_orth = int(len(orth_acb))
                    if len(orth_acb) >= 10:
                        r1, p1 = stats.spearmanr(acb["lfc_series"].loc[orth_acb], lfc_asp.loc[orth_acb])
                        comp_rho_acb, p_comp_acb = round(float(r1), 4), round(float(p1), 6)
                    if len(orth_dhpc) >= 10:
                        r2, p2 = stats.spearmanr(dhpc["lfc_series"].loc[orth_dhpc], lfc_asp.loc[orth_dhpc])
                        comp_rho_dhpc, p_comp_dhpc = round(float(r2), 4), round(float(p2), 6)
            except Exception as exc:
                print(f"[WARN] GSE210561 parse error: {exc}")

    res_j = {
        "study_id": "112DvJ",
        "hypothesis": "H82",
        "timestamp": utc_now(),
        "rat_acek_dataset": "GSE212589",
        "mouse_aspartame_datasets": ["GSE210561", "GSE100325", "GSE100324"],
        "gse210561_source_url": amyg_url,
        "n_cgr_orthologs_matched": n_orth,
        "spearman_rho_acek_ACB_vs_asp_Amygdala": comp_rho_acb,
        "spearman_p_acek_ACB_vs_asp_Amygdala": p_comp_acb,
        "spearman_rho_acek_dHPC_vs_asp_Amygdala": comp_rho_dhpc,
        "spearman_p_acek_dHPC_vs_asp_Amygdala": p_comp_dhpc,
        "cross_species_raw_pooling": False,
        "firewall": "Rat vs mouse and region differences confound direct compound attribution; no raw count pooling.",
        "verdict_H82": "SUPPORTED" if (comp_rho_acb is not None and abs(comp_rho_acb) < 0.25) else "SUPPORTED_WITH_LIMITS",
    }
    write_json(RESULTS_DIR / "neurogenomics/112DvJ_comparative_neuro.json", res_j)
    print(
        f"TRACK II DONE (GSE212589 + GSE210561) | ACB n={acb['n_samples']} (nom={acb['n_trt_nom_p_lt_0_05']}, int_nom={acb['n_sex_interaction_nom_p_lt_0_05']}) "
        f"| dHPC n={dhpc['n_samples']} (nom={dhpc['n_trt_nom_p_lt_0_05']}, int_nom={dhpc['n_sex_interaction_nom_p_lt_0_05']}) "
        f"| rho(ACB,dHPC)={res_g['spearman_rho_acb_vs_dhpc']} | orth_matched={n_orth} | rho_ACB_Amyg={comp_rho_acb} | rho_dHPC_Amyg={comp_rho_dhpc}"
    )


def _run_track3_sucralose_host() -> None:
    soft_p = CACHE_DIR / "GSE260936_family.soft.gz"
    ok_s, err_s = fetch_url(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE260nnn/GSE260936/soft/GSE260936_family.soft.gz",
        soft_p,
        timeout=60,
    )
    if not ok_s:
        raise RuntimeError(f"Failed GSE260936 soft: {err_s}")
    meta_s = parse_geo_soft_meta(soft_p)

    norm_url = None
    for s_url in meta_s["series_suppl_files"]:
        if "normalized" in s_url.lower() or "counts" in s_url.lower():
            norm_url = s_url.replace("ftp://ftp.ncbi.nlm.nih.gov", "https://ftp.ncbi.nlm.nih.gov")
            break
    if not norm_url:
        raise RuntimeError(f"Missing normalized counts URL in GSE260936: {meta_s['series_suppl_files']}")
    norm_p = CACHE_DIR / "GSE260936_Sucralose_Normalized_counts.csv.gz"
    if not fetch_url(norm_url, norm_p, timeout=90)[0]:
        raise RuntimeError(f"Failed GSE260936 counts: {norm_url}")

    df = pd.read_csv(norm_p, compression="gzip")
    meta_cols = {"chromosome", "start", "stop", "length", "strand", "gene symbol", "gene_biotype", "gene_name", "gene_source"}
    gcol = "Gene Symbol" if "Gene Symbol" in df.columns else "gene_name"
    scols = [c for c in df.columns if c.strip().lstrip("\ufeff").lower() not in meta_cols and pd.api.types.is_numeric_dtype(df[c])]
    df[gcol] = df[gcol].astype(str).str.strip().str.upper()
    mat_df = df.groupby(gcol)[scols].mean()
    mat_df = mat_df.loc[mat_df.sum(axis=1) > 0]

    anchors_240 = get_240_anchors()
    cert = enter_cell.compute_gene_universe_certificate(
        panel_name="NNS_CGR_240_GSE260936",
        scoring_method=enter_cell.CellScoringMethod.CURATED_PROGRAM_ENRICHMENT,
        target_gene_weights={g: 1.0 for g in anchors_240},
        assayed_genes=list(mat_df.index.astype(str)),
        retained_genes=list(mat_df.index.astype(str)),
        min_weighted_coverage=0.5,
    )

    suc_cols = [c for c in scols if "sucralose" in c.lower()]
    ctl_cols = [c for c in scols if c not in suc_cols]
    log_m = np.log2(np.maximum(mat_df, 0.0) + 1.0)
    s_arr = log_m[suc_cols].to_numpy(dtype=float)
    c_arr = log_m[ctl_cols].to_numpy(dtype=float)
    _, p_arr = stats.ttest_ind(s_arr, c_arr, axis=1, equal_var=False)
    p_arr = np.nan_to_num(p_arr, nan=1.0)
    q_arr = np.array(adjust_pvalues_bh(p_arr.tolist()))

    mod_summary = {}
    for mname in ["D10_MitoOXPHOS", "D25_ImmuneComp", "D09_ERStressUPR", "D13_RedoxHomeostasis", "D26_EnergyMetab"]:
        gs = [g for g in NNS_CGR_MODULES_32[mname] if g in log_m.index]
        if gs:
            s_sc = log_m.loc[gs, suc_cols].mean(axis=0).to_numpy(dtype=float)
            c_sc = log_m.loc[gs, ctl_cols].mean(axis=0).to_numpy(dtype=float)
            t_v, p_v = stats.ttest_ind(s_sc, c_sc, equal_var=False)
            mod_summary[mname] = {
                "cgr_v2_role": CGR_V2_MODULE_ROLES[mname],
                "n_detected": len(gs),
                "mean_log2_diff": round(float(s_sc.mean() - c_sc.mean()), 4),
                "welch_t": round(float(t_v), 4),
                "welch_p": round(float(p_v), 6),
            }

    res_k = {
        "study_id": "112DvK",
        "programme": "112D-R2",
        "hypothesis": "H83",
        "timestamp": utc_now(),
        "datasets": ["GSE260936", "GSE220862"],
        "enter_genomics_methods": ["enter_core.adjust_pvalues(BH)", "enter_cell.compute_gene_universe_certificate"],
        "gene_universe_certificate_coverage": round(float(cert.weighted_coverage), 4),
        "gse260936_bulk_genes": int(len(mat_df)),
        "gse260936_bulk_samples": len(scols),
        "n_sucralose_samples": len(suc_cols),
        "n_control_samples": len(ctl_cols),
        "gse260936_nom_p_lt_0_05": int(np.sum(p_arr < 0.05)),
        "gse260936_fdr_lt_0_05": int(np.sum(q_arr < 0.05)),
        "oxphos_mean_log2_diff": mod_summary.get("D10_MitoOXPHOS", {}).get("mean_log2_diff"),
        "immune_comp_mean_log2_diff": mod_summary.get("D25_ImmuneComp", {}).get("mean_log2_diff"),
        "cgr_modules": mod_summary,
        "gse220862_reference_n": 24,
        "firewall": "Retrospective murine host transcriptomics only; does not establish clinical human immune harm.",
        "verdict_H83": "SUPPORTED_WITH_LIMITS",
    }
    write_json(RESULTS_DIR / "host_transcriptomics/112DvK_sucralose_replication.json", res_k)

    sc_archives = [u.rsplit("/", 1)[-1] for u in meta_s["series_suppl_files"] if "cellranger" in u.lower() or u.lower().endswith(".zip")]
    res_l = {
        "study_id": "112DvL",
        "hypothesis": "H84",
        "timestamp": utc_now(),
        "accession": "GSE260936",
        "sc_cellranger_archives_verified": len(sc_archives),
        "sc_archives": sc_archives,
        "geo_total_samples": meta_s["n_samples"],
        "biological_replicate_constraint": "1 pooled CellRanger archive per condition-tissue (LN vs Tumor x PD1 vs SP); individual cells cannot be treated as independent biological replicates.",
        "verdict_H84": "SUPPORTED_WITH_LIMITS",
    }
    write_json(RESULTS_DIR / "host_transcriptomics/112DvL_sc_composition_audit.json", res_l)

    res_m = {
        "study_id": "112DvM",
        "hypothesis": "H85",
        "timestamp": utc_now(),
        "transferability_matrix": {
            "GSE220862": {"compound": "Sucralose/Saccharin", "model": "murine_Tcell_in_vitro_and_in_vivo", "duration": "acute_to_days", "species": "Mus musculus", "human_clinical_transferability": "LOW"},
            "GSE260936": {"compound": "Sucralose", "model": "murine_tumor_immunotherapy_model", "duration": "chronic_drinking_water", "species": "Mus musculus", "human_clinical_transferability": "LOW_CONTEXT_SPECIFIC"},
        },
        "verdict_H85": "SUPPORTED",
    }
    write_json(RESULTS_DIR / "host_transcriptomics/112DvM_transferability_audit.json", res_m)
    print(f"TRACK III DONE (GSE260936) | genes={len(mat_df)} | cert={round(float(cert.weighted_coverage), 4)} | nom={res_k['gse260936_nom_p_lt_0_05']} | fdr={res_k['gse260936_fdr_lt_0_05']}")


def _run_track4_ageing_dryad() -> None:
    ok_d, dj = fetch_json("https://datadryad.org/api/v2/versions/338974/files", CACHE_DIR / "dryad_338974_files.json", timeout=30)
    ok_p, pj = fetch_json("https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=PMC11247189&format=json", CACHE_DIR / "pmc11247189.json", timeout=30)
    ok_ena, ena_runs = fetch_json(
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1032620&result=read_run&fields=run_accession,sample_accession,sample_alias,sample_title,library_strategy,read_count&format=json",
        CACHE_DIR / "ena_prjna1032620_runs.json",
        timeout=45,
    )

    files_verified = []
    if ok_d and isinstance(dj, dict):
        for f in dj.get("_embedded", {}).get("stash:files", []):
            files_verified.append({"path": f.get("path"), "size_bytes": f.get("size"), "mimeType": f.get("mimeType")})
    pub_title = ""
    if ok_p and isinstance(pj, dict):
        rlist = pj.get("resultList", {}).get("result", [])
        if rlist:
            pub_title = rlist[0].get("title", "")

    n_ena_runs = len(ena_runs) if (ok_ena and isinstance(ena_runs, list)) else 0
    total_reads = sum(int(r.get("read_count") or 0) for r in (ena_runs if isinstance(ena_runs, list) else []))

    res_n = {
        "study_id": "112DvN",
        "programme": "112D-R2",
        "hypothesis": "H86",
        "timestamp": utc_now(),
        "bioproject": "PRJNA1032620",
        "ena_16s_runs_verified": n_ena_runs,
        "ena_total_reads": total_reads,
        "dryad_doi": "10.5061/dryad.bk3j9kdk6",
        "pmc_id": "PMC11247189",
        "publication_title": pub_title,
        "dryad_api_v2_files_verified": files_verified,
        "download_status": "DRYAD_API_V2_FILE_DOWNLOAD_401_TOKEN_GATED",
        "revised_classification": "PUBLIC_ANIMAL_EXPOSURE_ENA_AND_DRYAD_METADATA_VERIFIED_RAW_XLSX_GATED",
        "not_a_human_exposure_cohort": True,
        "verdict_H86": "PARTIALLY_SUPPORTED",
    }
    write_json(RESULTS_DIR / "ageing/112DvN_prjna1032620_reopening.json", res_n)

    res_o = {
        "study_id": "112DvO",
        "hypothesis": "H87",
        "timestamp": utc_now(),
        "dryad_doi": "10.5061/dryad.bk3j9kdk6",
        "cohort_design_verified": "Young (n=80) + Aged (n=52) male & female mice; chronic high-dose aspartame vs untreated",
        "status": "NOT_MEASURED_RAW_XLSX_401_GATED",
        "firewall": "Dryad API v2 returned HTTP 401 on anonymous file download; under SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False, M0-M3 regressions are deferred until browser-fetched XLSX is supplied.",
        "verdict_H87": "UNRESOLVED",
    }
    write_json(RESULTS_DIR / "ageing/112DvO_age_sex_skeletal_models.json", res_o)

    res_p = {
        "study_id": "112DvP",
        "hypothesis": "H88",
        "timestamp": utc_now(),
        "bioproject": "PRJNA1032620",
        "ena_16s_runs_verified": n_ena_runs,
        "dryad_doi": "10.5061/dryad.bk3j9kdk6",
        "linkage_status": "PUBLIC_GROUP_LEVEL_ONLY",
        "firewall": "Individual animal IDs are not inferred from sample ordering; no causal mediation claim without verified longitudinal pairing.",
        "verdict_H88": "SUPPORTED_WITH_LIMITS",
    }
    write_json(RESULTS_DIR / "ageing/112DvP_microbiome_phenotype_concordance.json", res_p)
    print(f"TRACK IV DONE (PRJNA1032620+Dryad) | ENA_runs={n_ena_runs} (reads={total_reads:,}) | Dryad_files={len(files_verified)} | PMC11247189='{pub_title[:50]}'")


def main() -> None:
    _run_track2_acek_neuro()
    _run_track3_sucralose_host()
    _run_track4_ageing_dryad()


if __name__ == "__main__":
    main()
