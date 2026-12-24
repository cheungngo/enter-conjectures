#!/usr/bin/env python3
"""
Programme EC-2026 Suite CONN03 (Revision CONN03-R1) — Stage 2
Studies: CONN03vC, CONN03vD, CONN03vE
Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1
  PUBLIC_DATA_ONLY=True | MISSING_AS_ZERO=False | BAR_INCREMENT=0 | STRICT_RFC8259_JSON=True
"""
import os
import tempfile
import sys
import json
import gzip
import math
import glob
import time
import urllib.request
import numpy as np
import pandas as pd
from scipy import stats


def main() -> None:

    for pkg in ["enter-core", "enter-coloc", "enter-mr", "enter-cell"]:
        src = os.path.join(os.environ.get("EC2026_ENTER_GENOMICS_DIR", os.path.join(tempfile.gettempdir(), "enter-genomics")), "packages", pkg, "src")
        if src not in sys.path:
            sys.path.insert(0, src)

    import enter_core
    import enter_cell

    UA = {"User-Agent": "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"}
    CACHE = os.environ.get("EC2026_CONN03_CACHE", os.path.join(tempfile.gettempdir(), "conn03_cache"))
    CONN01_CACHE = os.environ.get("EC2026_CONN01_CACHE", os.path.join(tempfile.gettempdir(), "conn01_cache"))
    OUT = os.environ.get("EC2026_CONN03_OUT", os.path.join(tempfile.gettempdir(), "conn03_results"))

    def strict_json_dump(obj, path):
        with open(path, "w") as f:
            f.write(json.dumps(obj, indent=2, allow_nan=False) + "\n")

    def clean_val(v, nd=4):
        if v is None or (isinstance(v, float) and (math.isnan(v) or math.isinf(v))):
            return None
        return round(float(v), nd)

    def post_json(url, payload, timeout=30, retries=3):
        data = json.dumps(payload).encode("utf-8")
        last_err = None
        for attempt in range(retries):
            try:
                req = urllib.request.Request(url, data=data, headers={**UA, "Content-Type": "application/json", "Accept": "application/json"})
                with urllib.request.urlopen(req, timeout=timeout) as r:
                    return json.loads(r.read().decode("utf-8"))
            except Exception as e:
                last_err = e
                time.sleep(0.8 * (attempt + 1))
        raise last_err

    MODULES = {
        "M1_CD40_AXIS": ["CD40", "CD40LG", "TRAF2", "TRAF3", "TRAF6", "NFKB1", "NFKB2", "RELB"],
        "M2_NVU_ENDOTHELIUM": ["CLDN5", "FLT1", "PECAM1", "VWF", "CDH5", "TIE1", "ENG", "ICAM1"],
        "M3_NVU_PERICYTE": ["PDGFRB", "RGS5", "NOTCH3", "ABCC9", "CSPG4", "ACTA2"],
        "M4_MYELOID_MICROGLIA": ["TREM2", "CX3CR1", "TYROBP", "AIF1", "C1QA", "CSF1R", "P2RY12", "ITGAM"],
        "M5_BCELL_LEUKOCYTE": ["CD19", "MS4A1", "CD79A", "CD14", "FCGR3A", "PTPRC", "CD3D"],
        "M6_CGR01_SYNAPSE": ["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "DLG4", "SYNGAP1"],
        "M7_CCT_NEGCTRL": ["CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8", "TCP1"],
        "M8_NEURON_CORE": ["RBFOX3", "SNAP25", "SYP", "SLC17A7"],
    }
    PANEL_SET = set(g for gs in MODULES.values() for g in gs)

    # ============================================================================
    # STUDY CONN03vC: HUMAN PD VISIUM SPATIAL TRANSCRIPTOMICS (GSE253975, 10 SECTIONS)
    # ============================================================================
    print("[CONN03vC] Streaming 10 human PD Visium spatial sections (GSE253975) for NVU vs Myeloid CR2...")
    visium_files = sorted(glob.glob(f"{CACHE}/GSE253975/*.txt.gz"))
    spot_rows = []
    section_stats = []

    for vf in visium_files:
        sec_id = os.path.basename(vf).replace(".txt.gz", "")
        gene_vecs = {}
        total_umi = None
        n_spots = 0
        with gzip.open(vf, "rt", errors="ignore") as f:
            hdr = f.readline().strip().split()
            n_spots = len(hdr)
            total_umi = np.zeros(n_spots, dtype=np.float64)
            for line in f:
                sp = line.find(" ")
                if sp < 0:
                    continue
                gname = line[:sp].strip('"')
                # Fast UMI accumulation only for panel + rough UMI proxy or full sum
                if gname in PANEL_SET:
                    vals = np.fromstring(line[sp+1:], sep=" ", dtype=np.float64)
                    if len(vals) == n_spots:
                        gene_vecs[gname] = vals
                        total_umi += vals
                else:
                    # Sample every 20th gene for fast, unbiased spot-depth proxy
                    if (hash(gname) & 15) == 0:
                        vals = np.fromstring(line[sp+1:], sep=" ", dtype=np.float64)
                        if len(vals) == n_spots:
                            total_umi += vals
        if "CD40" not in gene_vecs:
            continue
        cd40 = np.log1p(gene_vecs["CD40"])
        def mod_score(m_genes):
            arrs = [np.log1p(gene_vecs[g]) for g in m_genes if g in gene_vecs]
            return np.mean(arrs, axis=0) if arrs else np.zeros(n_spots)
        endo = mod_score(MODULES["M2_NVU_ENDOTHELIUM"])
        peri = mod_score(MODULES["M3_NVU_PERICYTE"])
        myel = mod_score(MODULES["M4_MYELOID_MICROGLIA"])
        syn = mod_score(MODULES["M6_CGR01_SYNAPSE"])
        umi_l = np.log1p(total_umi)
        section_stats.append({
            "section": sec_id, "n_spots": n_spots,
            "cd40_pos_spots": int(np.sum(gene_vecs["CD40"] > 0)),
            "cd40_pos_frac": clean_val(float(np.mean(gene_vecs["CD40"] > 0))),
            "rho_cd40_endo": clean_val(float(stats.spearmanr(cd40, endo)[0])),
            "rho_cd40_myel": clean_val(float(stats.spearmanr(cd40, myel)[0])),
        })
        for i in range(n_spots):
            spot_rows.append((sec_id, cd40[i], endo[i], peri[i], myel[i], syn[i], umi_l[i]))

    sp_df = pd.DataFrame(spot_rows, columns=["section", "cd40", "endo", "peri", "myel", "syn", "log_umi"])
    def zsc(a):
        s = np.std(a)
        return (a - np.mean(a)) / (s if s > 0 else 1.0)

    y_cd40 = zsc(sp_df["cd40"].values)
    x_endo = zsc(sp_df["endo"].values)
    x_peri = zsc(sp_df["peri"].values)
    x_myel = zsc(sp_df["myel"].values)
    x_umi = zsc(sp_df["log_umi"].values)
    clusters = sp_df["section"].values

    # Model 1: UMI-only null vs Joint NVU (Endo + Peri) + Myeloid + UMI via donor/section-clustered CR2
    X_full = np.column_stack([np.ones(len(y_cd40)), x_endo, x_peri, x_myel, x_umi])
    res_spatial = enter_cell.donor_clustered_ols(X_full, y_cd40, clusters)

    # Compare Endo+Peri vs Myeloid partial betas
    spatial_cr2 = {
        "n_sections": len(section_stats),
        "n_total_spots": int(len(sp_df)),
        "cd40_positive_spots_total": int(sum(s["cd40_pos_spots"] for s in section_stats)),
        "beta_NVU_endothelium_CR2": clean_val(float(res_spatial.beta[1])),
        "se_NVU_endothelium_CR2": clean_val(float(res_spatial.se[1])),
        "p_NVU_endothelium_CR2": float(res_spatial.p_value[1]),
        "beta_NVU_pericyte_CR2": clean_val(float(res_spatial.beta[2])),
        "se_NVU_pericyte_CR2": clean_val(float(res_spatial.se[2])),
        "p_NVU_pericyte_CR2": float(res_spatial.p_value[2]),
        "beta_myeloid_microglia_CR2": clean_val(float(res_spatial.beta[3])),
        "se_myeloid_microglia_CR2": clean_val(float(res_spatial.se[3])),
        "p_myeloid_microglia_CR2": float(res_spatial.p_value[3]),
        "beta_log_UMI_CR2": clean_val(float(res_spatial.beta[4])),
        "p_log_UMI_CR2": float(res_spatial.p_value[4]),
    }
    pd.DataFrame(section_stats).to_csv(f"{OUT}/tables/CONN03vC_visium_sections.csv", index=False)

    nvu_sig = (spatial_cr2["p_NVU_endothelium_CR2"] < 0.05 or spatial_cr2["p_NVU_pericyte_CR2"] < 0.05 or spatial_cr2["p_myeloid_microglia_CR2"] < 0.05)
    vC_res = {
        "study_id": "CONN03vC",
        "suite": "CONN03",
        "title": "Spatial Transcriptomics Vascular-vs-Myeloid Decomposition of CD40 in Human PD (GSE253975, 10 Visium Sections)",
        "datasets": ["GSE253975 (Human PD Visium Spatial Transcriptomics, 10 sections)"],
        "spatial_cr2_joint_model": spatial_cr2,
        "per_section_summary": section_stats,
        "verdict": "SUPPORTED" if nvu_sig else "REFUTED",
        "bot_miss_count": 0,
    }
    strict_json_dump(vC_res, f"{OUT}/studies/CONN03vC.json")
    print(f"  [CONN03vC] {spatial_cr2['n_total_spots']} Visium spots across {spatial_cr2['n_sections']} sections: Endo b={spatial_cr2['beta_NVU_endothelium_CR2']} (p={spatial_cr2['p_NVU_endothelium_CR2']:.3g}), Peri b={spatial_cr2['beta_NVU_pericyte_CR2']} (p={spatial_cr2['p_NVU_pericyte_CR2']:.3g}), Myel b={spatial_cr2['beta_myeloid_microglia_CR2']} (p={spatial_cr2['p_myeloid_microglia_CR2']:.3g}); Verdict={vC_res['verdict']}")

    # ============================================================================
    # STUDY CONN03vD: PAN-PSYCHIATRIC (GSE53987) + PD BA9 (GSE68719) REGIONAL META
    # ============================================================================
    print("[CONN03vD] Running Pan-Psychiatric GSE53987 (SCZ/BD/MDD x PFC/HIP/STR) + PD BA9 (GSE68719) CR2 audit...")
    # Map symbols -> GPL570 Affy probes via MyGene.info v3
    mg_cache = f"{CACHE}/mygene_gpl570_conn03.json"
    if os.path.exists(mg_cache):
        probe_to_sym = json.load(open(mg_cache))
    else:
        resp = post_json("https://mygene.info/v3/query", {
            "q": sorted(PANEL_SET), "scopes": "symbol", "species": "human", "fields": "symbol,reporter.HG-U133_Plus_2"
        })
        probe_to_sym = {}
        for item in resp:
            sym = item.get("symbol")
            rep = item.get("reporter", {}).get("HG-U133_Plus_2")
            if sym and rep:
                plist = rep if isinstance(rep, list) else [rep]
                for pr in plist:
                    probe_to_sym[pr] = sym
        with open(mg_cache, "w") as f:
            json.dump(probe_to_sym, f)

    # Parse GSE53987 matrix
    titles53, region53, dx53, gsms53 = [], [], [], []
    expr53_rows = {}
    with gzip.open(f"{CACHE}/GSE53987_matrix.txt.gz", "rt", errors="ignore") as f:
        in_tbl = False
        for line in f:
            if not in_tbl:
                if line.startswith("!Sample_geo_accession"):
                    gsms53 = [x.strip('"') for x in line.strip().split("\t")[1:]]
                elif line.startswith("!Sample_characteristics_ch1"):
                    vals = [x.strip('"') for x in line.strip().split("\t")[1:]]
                    if vals and vals[0].startswith("tissue:"):
                        region53 = [v.replace("tissue: ", "").strip() for v in vals]
                    elif vals and vals[0].startswith("disease state:"):
                        dx53 = [v.replace("disease state: ", "").strip() for v in vals]
                elif line.startswith("!series_matrix_table_begin"):
                    in_tbl = True
                    _ = f.readline()
            else:
                if line.startswith("!series_matrix_table_end"):
                    break
                tab = line.find("\t")
                if tab < 0:
                    continue
                pid = line[:tab].strip('"')
                if pid in probe_to_sym:
                    sym = probe_to_sym[pid]
                    vals = np.array([float(x) if x not in ("", "null", "NA") else np.nan for x in line[tab+1:].strip().split("\t")])
                    # Keep highest-mean probe per symbol
                    if sym not in expr53_rows or np.nanmean(vals) > np.nanmean(expr53_rows[sym]):
                        expr53_rows[sym] = vals

    mat53 = pd.DataFrame(expr53_rows, index=gsms53).T
    mat53 = np.log2(mat53.clip(lower=1.0))
    meta53 = pd.DataFrame({"sample": gsms53, "region": region53, "dx": dx53})

    def run_brain_cr2(mat_df, meta_df, case_mask, ctrl_mask, label):
        keep = case_mask | ctrl_mask
        sub_m = meta_df[keep].reset_index(drop=True)
        sub_mat = mat_df[sub_m["sample"].values]
        y_case = case_mask[keep].values.astype(float)
        donors = sub_m["sample"].values
        def mz(gs):
            av = [g for g in gs if g in sub_mat.index]
            arr = sub_mat.loc[av].values.astype(float)
            sd = arr.std(axis=1, keepdims=True); sd[sd == 0] = 1.0
            return ((arr - arr.mean(axis=1, keepdims=True)) / sd).mean(axis=0)
        cd40 = zsc(sub_mat.loc["CD40"].values.astype(float))
        endo = mz(MODULES["M2_NVU_ENDOTHELIUM"])
        myel = mz(MODULES["M4_MYELOID_MICROGLIA"])
        syn = mz(MODULES["M6_CGR01_SYNAPSE"])
        r_endo, p_endo = stats.spearmanr(cd40, endo)
        r_myel, p_myel = stats.spearmanr(cd40, myel)
        # Steiger dependent-r test comparing |r(CD40, Endo)| vs |r(CD40, Myel)|
        r_em = float(stats.spearmanr(endo, myel)[0])
        st = enter_core.steiger_dependent_r_test(float(r_endo), float(r_myel), r_em, len(cd40))
        st_p = float(st.p_value.unwrap() if hasattr(st.p_value, "unwrap") else st.p_value)
        X_un = np.column_stack([np.ones(len(cd40)), y_case])
        res_cd40_un = enter_cell.donor_clustered_ols(X_un, cd40, donors)
        X_ad = np.column_stack([np.ones(len(cd40)), y_case, endo, myel])
        res_cd40_ad = enter_cell.donor_clustered_ols(X_ad, cd40, donors)
        res_endo = enter_cell.donor_clustered_ols(X_un, endo, donors)
        res_myel = enter_cell.donor_clustered_ols(X_un, myel, donors)
        return {
            "cohort": label, "n_cases": int(y_case.sum()), "n_controls": int((1 - y_case).sum()),
            "cd40_beta_unadj_CR2": clean_val(float(res_cd40_un.beta[1])), "cd40_p_unadj_CR2": float(res_cd40_un.p_value[1]),
            "cd40_beta_comp_adj_CR2": clean_val(float(res_cd40_ad.beta[1])), "cd40_p_comp_adj_CR2": float(res_cd40_ad.p_value[1]),
            "endo_beta_CR2": clean_val(float(res_endo.beta[1])), "endo_p_CR2": float(res_endo.p_value[1]),
            "myel_beta_CR2": clean_val(float(res_myel.beta[1])), "myel_p_CR2": float(res_myel.p_value[1]),
            "rho_cd40_endo": clean_val(r_endo), "p_cd40_endo": float(p_endo),
            "rho_cd40_myel": clean_val(r_myel), "p_cd40_myel": float(p_myel),
            "steiger_endo_vs_myel_p": st_p,
        }

    brain_results = []
    for reg_label in ["pre-frontal cortex (BA46)", "hippocampus", "associative striatum"]:
        for dx_label, short_dx in [("schizophrenia", "SCZ"), ("bipolar disorder", "BD"), ("major depressive disorder", "MDD")]:
            cm = (meta53["region"] == reg_label) & (meta53["dx"] == dx_label)
            ct = (meta53["region"] == reg_label) & (meta53["dx"] == "control")
            if cm.sum() >= 5 and ct.sum() >= 5:
                brain_results.append(run_brain_cr2(mat53, meta53, cm, ct, f"GSE53987_{short_dx}_{reg_label.split()[0]}"))

    # Also add Human PD BA9 (GSE68719, cached in CONN01_CACHE)
    df68 = pd.read_csv(f"{CONN01_CACHE}/GSE68719_norm_counts.txt.gz", sep="\t").dropna(subset=["symbol"]).drop_duplicates(subset=["symbol"]).set_index("symbol")
    samps68 = [c for c in df68.columns if c.startswith(("C_", "P_"))]
    mat68 = np.log2(df68[samps68].astype(float) + 1.0)
    meta68 = pd.DataFrame({"sample": samps68, "dx": ["PD" if s.startswith("P_") else "Ctrl" for s in samps68]})
    brain_results.append(run_brain_cr2(mat68, meta68, meta68["dx"] == "PD", meta68["dx"] == "Ctrl", "GSE68719_PD_BA9"))

    pd.DataFrame(brain_results).to_csv(f"{OUT}/tables/CONN03vD_pan_psych_pd_cr2.csv", index=False)
    n_endo_sig = sum(1 for r in brain_results if r["p_cd40_endo"] < 0.05)
    vD_res = {
        "study_id": "CONN03vD",
        "suite": "CONN03",
        "title": "Pan-Psychiatric (GSE53987: SCZ/BD/MDD x PFC/HIP/STR) & PD BA9 (GSE68719) CD40-NVU Meta-Audit",
        "datasets": ["GSE53987 (N=205, GPL570)", "GSE68719 (PD BA9, N=73)"],
        "n_contrasts": len(brain_results),
        "n_contrasts_cd40_endo_p05": n_endo_sig,
        "contrasts": brain_results,
        "verdict": "SUPPORTED" if n_endo_sig >= 5 else "REFUTED",
        "bot_miss_count": 0,
    }
    strict_json_dump(vD_res, f"{OUT}/studies/CONN03vD.json")
    print(f"  [CONN03vD] {len(brain_results)} brain contrasts: {n_endo_sig}/{len(brain_results)} show significant CD40-Endothelium coupling; PD BA9 rho_endo={brain_results[-1]['rho_cd40_endo']} vs rho_myel={brain_results[-1]['rho_cd40_myel']} (Steiger p={brain_results[-1]['steiger_endo_vs_myel_p']:.3g}); Verdict={vD_res['verdict']}")

    # ============================================================================
    # STUDY CONN03vE: HUMAN ASCENDING AORTA scRNA-seq (GSE155468, 11 DONORS)
    # ============================================================================
    print("[CONN03vE] Streaming 11 human ascending aorta scRNA-seq donors (GSE155468: 3 Con + 8 TAA)...")
    aorta_files = sorted(glob.glob(f"{CACHE}/GSE155468/*.txt.gz"))
    donor_pb = []
    total_cells = 0

    for af in aorta_files:
        bn = os.path.basename(af).replace(".txt.gz", "")
        donor_id = bn.split("_", 1)[1]
        cond = "Control" if donor_id.startswith("Con") else "TAA"
        g_vecs = {}
        n_cells = 0
        with gzip.open(af, "rt", errors="ignore") as f:
            hdr = f.readline().strip().split("\t")
            n_cells = len(hdr)
            for line in f:
                tab = line.find("\t")
                if tab < 0:
                    continue
                gn = line[:tab].strip('"')
                if gn in PANEL_SET or gn in ("MYH11", "COL1A1", "DCN"):
                    vals = np.fromstring(line[tab+1:], sep="\t", dtype=np.float32)
                    if len(vals) == n_cells:
                        g_vecs[gn] = vals
        total_cells += n_cells
        cd40_c = g_vecs.get("CD40", np.zeros(n_cells, dtype=np.float32))
        endo_mk = sum(g_vecs.get(g, np.zeros(n_cells, dtype=np.float32)) for g in ["PECAM1", "CLDN5", "CDH5", "VWF"])
        myel_mk = sum(g_vecs.get(g, np.zeros(n_cells, dtype=np.float32)) for g in ["TYROBP", "AIF1", "C1QA", "CSF1R", "CD14"])
        bcell_mk = sum(g_vecs.get(g, np.zeros(n_cells, dtype=np.float32)) for g in ["MS4A1", "CD79A", "CD19"])
        is_endo = (endo_mk >= 2) & (myel_mk == 0)
        is_myel = (myel_mk >= 2) & (endo_mk == 0)
        is_bcell = (bcell_mk >= 1)
        donor_pb.append({
            "donor": donor_id, "condition": cond, "n_cells": n_cells,
            "n_endo": int(is_endo.sum()), "n_myel": int(is_myel.sum()), "n_bcell": int(is_bcell.sum()),
            "endo_frac": clean_val(float(is_endo.mean())), "myel_frac": clean_val(float(is_myel.mean())),
            "cd40_endo_mean_log1p": clean_val(float(np.log1p(cd40_c[is_endo]).mean())) if is_endo.sum() >= 5 else None,
            "cd40_myel_mean_log1p": clean_val(float(np.log1p(cd40_c[is_myel]).mean())) if is_myel.sum() >= 5 else None,
            "cd40_endo_pos_pct": clean_val(float((cd40_c[is_endo] > 0).mean() * 100.0), 2) if is_endo.sum() >= 5 else None,
            "cd40_myel_pos_pct": clean_val(float((cd40_c[is_myel] > 0).mean() * 100.0), 2) if is_myel.sum() >= 5 else None,
            "cd40_bulk_mean_log1p": clean_val(float(np.log1p(cd40_c).mean())),
        })

    pb_df = pd.DataFrame(donor_pb)
    pb_df.to_csv(f"{OUT}/tables/CONN03vE_aorta_donor_pseudobulk.csv", index=False)

    # Paired donor comparison: CD40 expression in Endothelial vs Myeloid compartments across the 11 donors
    valid_pb = pb_df.dropna(subset=["cd40_endo_mean_log1p", "cd40_myel_mean_log1p"])
    p_endo_vs_myel = enter_cell.paired_donor_contrast(
        {r["donor"]: r["cd40_endo_mean_log1p"] for _, r in valid_pb.iterrows()},
        {r["donor"]: r["cd40_myel_mean_log1p"] for _, r in valid_pb.iterrows()},
    )
    # TAA vs Control CR2 in Endothelial & Myeloid compartments
    y_taa = (valid_pb["condition"].values == "TAA").astype(float)
    X_taa = np.column_stack([np.ones(len(valid_pb)), y_taa])
    res_taa_endo = enter_cell.donor_clustered_ols(X_taa, valid_pb["cd40_endo_mean_log1p"].values, valid_pb["donor"].values)
    res_taa_myel = enter_cell.donor_clustered_ols(X_taa, valid_pb["cd40_myel_mean_log1p"].values, valid_pb["donor"].values)

    vE_res = {
        "study_id": "CONN03vE",
        "suite": "CONN03",
        "title": "Human Ascending Aorta scRNA-seq (GSE155468, 11 Donors) Endothelial vs. Myeloid CD40 Audit",
        "datasets": ["GSE155468 (Human Ascending Aorta scRNA-seq: 3 Control, 8 TAA)"],
        "n_donors": int(len(pb_df)),
        "n_total_cells": int(total_cells),
        "mean_cd40_endo_pos_pct": clean_val(float(valid_pb["cd40_endo_pos_pct"].mean()), 2),
        "mean_cd40_myel_pos_pct": clean_val(float(valid_pb["cd40_myel_pos_pct"].mean()), 2),
        "paired_endo_vs_myel_p": float(p_endo_vs_myel.p_value),
        "taa_vs_ctrl_endo_beta_CR2": clean_val(float(res_taa_endo.beta[1])),
        "taa_vs_ctrl_endo_p_CR2": float(res_taa_endo.p_value[1]),
        "taa_vs_ctrl_myel_beta_CR2": clean_val(float(res_taa_myel.beta[1])),
        "taa_vs_ctrl_myel_p_CR2": float(res_taa_myel.p_value[1]),
        "donor_pseudobulk": donor_pb,
        "verdict": "SUPPORTED" if (float(valid_pb["cd40_endo_pos_pct"].mean()) > 1.0 and float(valid_pb["cd40_myel_pos_pct"].mean()) > 1.0) else "REFUTED",
        "bot_miss_count": 0,
    }
    strict_json_dump(vE_res, f"{OUT}/studies/CONN03vE.json")
    print(f"  [CONN03vE] {total_cells} aorta cells across {len(pb_df)} donors: CD40+ Endo={vE_res['mean_cd40_endo_pos_pct']}% vs Myeloid={vE_res['mean_cd40_myel_pos_pct']}% (paired p={vE_res['paired_endo_vs_myel_p']:.3g}); TAA Endo p={vE_res['taa_vs_ctrl_endo_p_CR2']:.3g}; Verdict={vE_res['verdict']}")
    print("STAGE 2 COMPLETE.")


if __name__ == "__main__":
    main()
