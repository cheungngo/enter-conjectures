#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 108F Phase 1 Execution Engine
Studies: 108FvA, 108FvB, 108FvC, 108FvE, 108FvF, 108FvG, 108FvP, 108FvQ
Governance: ENTER-SIS 4.1 | PUBLIC_DATA_ONLY=True | DONOR_IS_BIOLOGICAL_REPLICATE=True | MISSING_IS_ZERO=False
"""
from __future__ import annotations

import gzip
import json
import re
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

from core_108f import (
    DATA, RES, MODULES_30, MITO_COMPLEXES_108F, NUCLEAR_PANELS_108F,
    SR_CALCIUM_PANELS_108F, REPLICATION_PANEL_9,
    resolve_genes, bh_fdr, hedges_g, paired_dz, ols_fit, log2_cpm,
    score_module_z, complex_imbalance_shared_ref, load_uniprot_map,
    parse_series_meta, save_json,
)

UNIPROT_MAP = load_uniprot_map()

# ==============================================================================
# LOADERS FOR PROTEOMICS & GEO COHORTS
# ==============================================================================
def load_pxd011967() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load PXD011967 (Ubaida-Mohien 2019 eLife 49874, n=58 donors ages 20-87)."""
    p = DATA / "PXD011967_elife49874_fig1_data3.xlsx"
    meta_raw = pd.read_excel(p, sheet_name="Sample-Labeling_Details", skiprows=1)
    meta_raw.columns = [str(c).strip() for c in meta_raw.columns]
    meta = meta_raw.dropna(subset=["Donors"]).copy()
    meta["TMT"] = meta["TMT Experiments"].astype(str).str.strip().str.replace(" ", "")
    meta["Channel"] = meta["TMT Channel"].astype(str).str.strip().str.replace(".0", "", regex=False)
    meta["sample_key"] = meta["TMT"] + "_" + meta["Channel"]
    meta["Age"] = pd.to_numeric(meta["Age"], errors="coerce")
    meta["Sex_M"] = (meta["Gender"].astype(str).str.strip().str.lower() == "male").astype(float)
    meta = meta.dropna(subset=["Age"]).drop_duplicates(subset=["sample_key"]).set_index("sample_key")

    wb = openpyxl.load_workbook(p, read_only=True, data_only=True)
    ws = wb["All-Proteins-5891-Quantified"]
    rows = list(ws.iter_rows(values_only=True))
    wb.close()
    tmts = [str(x).strip().replace(" ", "") if x is not None else "" for x in rows[2]]
    chans = [str(x).strip().replace(".0", "") if x is not None else "" for x in rows[3]]
    col_keys = [f"{t}_{c}" if i >= 2 else f"meta_{i}" for i, (t, c) in enumerate(zip(tmts, chans))]

    records = []
    genes = []
    for r in rows[4:]:
        if r is None or len(r) < 3 or r[1] is None:
            continue
        pid = str(r[1]).strip()
        sym = UNIPROT_MAP.get(pid)
        if not sym:
            continue
        vals = [float(x) if isinstance(x, (int, float)) else np.nan for x in r[2:len(col_keys)]]
        genes.append(sym)
        records.append(vals)

    df = pd.DataFrame(records, index=genes, columns=col_keys[2:])
    common = [c for c in df.columns if c in meta.index]
    df = df[common].groupby(level=0).mean()
    meta = meta.loc[common]
    return df, meta

def load_pxd021652() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load PXD021652 (Ubaida-Mohien 2022 eLife 74335, 15 octogenarian MA vs 14 NA)."""
    p = DATA / "PXD021652_elife-74335-supp1-v2.xlsx"
    batch_dfs = []
    meta_rows = []
    for b_idx, sh in enumerate(["MA-NA_BatchNormalizedTMT_1", "MA-NA_BatchNormalizedTMT_2", "MA-NA_BatchNormalizedTMT_3"], start=1):
        wb = openpyxl.load_workbook(p, read_only=True, data_only=True)
        ws = wb[sh]
        rows = list(ws.iter_rows(values_only=True))
        wb.close()
        # Find header row containing MasterAlthlete / MasterAthlete / NonAthlete / Control
        hdr_idx = 1
        for i in range(min(5, len(rows))):
            joined = " ".join(str(x) for x in rows[i] if x is not None)
            if "Master" in joined or "NonAthlete" in joined:
                hdr_idx = i
                break
        hdr = [str(x).strip() if x is not None else "" for x in rows[hdr_idx]]
        # Check if next row is sub-header (e.g. Batch3 has 'Group' then 'Protein Name')
        data_start = hdr_idx + 1
        if data_start < len(rows) and str(rows[data_start][0]).strip().lower().startswith("protein"):
            data_start += 1
        sample_cols = []
        for ci in range(1, len(hdr)):
            grp_raw = hdr[ci]
            if not grp_raw:
                continue
            grp = "MA" if "master" in grp_raw.lower() else ("NA" if ("non" in grp_raw.lower() or "control" in grp_raw.lower()) else None)
            if grp is None:
                continue
            sid = f"B{b_idx}_{grp}_{ci}"
            sample_cols.append((ci, sid))
            meta_rows.append({"sample_id": sid, "batch": b_idx, "group": grp, "is_MA": 1.0 if grp == "MA" else 0.0})

        recs, gnames = [], []
        for r in rows[data_start:]:
            if not r or r[0] is None:
                continue
            pid = str(r[0]).strip()
            sym = UNIPROT_MAP.get(pid)
            if not sym:
                continue
            vals = []
            for ci, _ in sample_cols:
                v = r[ci] if ci < len(r) else None
                try:
                    vals.append(float(v) if v is not None and str(v).strip() not in ("", "NaN", "NA") else np.nan)
                except Exception:
                    vals.append(np.nan)
            gnames.append(sym)
            recs.append(vals)
        bdf = pd.DataFrame(recs, index=gnames, columns=[s for _, s in sample_cols]).groupby(level=0).mean()
        batch_dfs.append(bdf)

    df = pd.concat(batch_dfs, axis=1)
    meta = pd.DataFrame(meta_rows).set_index("sample_id").loc[df.columns]
    return df, meta

def load_pxd006182() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load PXD006182 (Murgia 2017 Cell Reports single-fiber proteomics, donor-level aggregation)."""
    p = DATA / "PXD006182_Murgia2017_mmc4.xlsx"
    df_raw = pd.read_excel(p, sheet_name="Single fiber proteomes", skiprows=1)
    lfq_cols = [c for c in df_raw.columns if str(c).startswith("LFQ intensity ")]
    gene_col = "Gene names"
    df_raw["sym"] = df_raw[gene_col].astype(str).str.split(";").str[0].str.strip()
    df_raw = df_raw[df_raw["sym"].notna() & (df_raw["sym"] != "") & (df_raw["sym"] != "nan")]
    mat = df_raw.set_index("sym")[lfq_cols].apply(pd.to_numeric, errors="coerce")
    mat = mat.groupby(level=0).mean()

    # Parse donor ID & age group from fiber column names (Murgia 2017: Y*=Young 22-27y, O*/C*=Old 65-75y)
    # Verify fiber type (Slow vs Fast) directly from MYH7 vs MYH2/MYH1 protein intensity
    myh7 = mat.loc["MYH7"] if "MYH7" in mat.index else pd.Series(np.nan, index=mat.columns)
    myh2 = mat.loc["MYH2"] if "MYH2" in mat.index else pd.Series(np.nan, index=mat.columns)
    myh1 = mat.loc["MYH1"] if "MYH1" in mat.index else pd.Series(np.nan, index=mat.columns)
    fast_max = pd.concat([myh2, myh1], axis=1).max(axis=1)

    fiber_meta = []
    for c in lfq_cols:
        tag = c.replace("LFQ intensity ", "").strip()
        # Extract donor code: e.g. HuF_YE17 -> YE, HuF_O12 -> O, HuF_C36 -> C, HuF_YA1 -> YA
        m = re.search(r"HuF_([A-Za-z]+)", tag)
        dcode = m.group(1) if m else tag[:6]
        # In Murgia 2017 Table S4: Y* prefixes (YA, YB, YC, YD, YE) are Young donors; O/C/OA/OB/OC/OD are Old donors
        if dcode.upper().startswith("Y"):
            age_grp = "Young"
        else:
            age_grp = "Old"
        s_val = float(myh7.get(c, np.nan))
        f_val = float(fast_max.get(c, np.nan))
        if np.isfinite(s_val) and np.isfinite(f_val):
            ftype = "Slow" if s_val > f_val else "Fast"
        elif np.isfinite(s_val):
            ftype = "Slow"
        elif np.isfinite(f_val):
            ftype = "Fast"
        else:
            ftype = "Unknown"
        fiber_meta.append({"fiber_id": c, "donor_code": dcode, "age_group": age_grp, "fiber_type": ftype})
    fmeta = pd.DataFrame(fiber_meta).set_index("fiber_id")

    # CRITICAL ENTER-SIS 4.1 INVARIANT: DONOR_IS_BIOLOGICAL_REPLICATE = True
    # Aggregate single fibers to donor × fiber_type pseudobulk mean!
    agg_cols = {}
    agg_meta = []
    for (dcode, age_grp, ftype), sub in fmeta[fmeta["fiber_type"].isin(["Slow", "Fast"])].groupby(["donor_code", "age_group", "fiber_type"]):
        key = f"{dcode}_{age_grp}_{ftype}"
        agg_cols[key] = mat[sub.index].mean(axis=1, skipna=True)
        agg_meta.append({"donor_fiber_id": key, "donor_code": dcode, "age_group": age_grp, "fiber_type": ftype, "n_fibers": len(sub)})
    donor_mat = pd.DataFrame(agg_cols)
    donor_meta = pd.DataFrame(agg_meta).set_index("donor_fiber_id")
    return donor_mat, donor_meta

def load_gse157585() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE157585 (MASTERS RCT: Metformin vs Placebo + 14wk Resistance Training)."""
    df = pd.read_csv(DATA / "GSE157585_MASTERS_raw_counts.txt.gz", sep="\t", index_col=0)
    df.index = [str(i).split("_", 1)[1] if "_" in str(i) else str(i) for i in df.index]
    df = df.groupby(level=0).sum()
    expr = log2_cpm(df)
    rows = []
    for c in expr.columns:
        parts = str(c).strip('"').split("_")
        if len(parts) >= 3:
            arm = "Metformin" if parts[0] == "M" else ("Placebo" if parts[0] == "P" else "Unknown")
            donor = f"{parts[0]}_{parts[1]}"
            tp = "Pre" if parts[2] == "1" else ("Post" if parts[2] == "3" else f"T{parts[2]}")
            rows.append({"sample": c, "arm": arm, "donor": donor, "timepoint": tp})
    meta = pd.DataFrame(rows).set_index("sample")
    return expr[meta.index], meta

def load_gse107894() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE107894 (MILES crossover RCT: Metformin vs Placebo in Muscle & Adipose)."""
    df = pd.read_csv(DATA / "GSE107894_MILES_counts.txt.gz", sep="\t", index_col=0)
    sym_col = df.columns[0]
    syms = df[sym_col].astype(str).str.strip()
    counts = df.iloc[:, 1:].apply(pd.to_numeric, errors="coerce")
    counts.index = syms
    counts = counts[counts.index.notna() & (counts.index != "nan") & (counts.index != "")].groupby(level=0).sum()
    expr = log2_cpm(counts)
    rows = []
    for c in expr.columns:
        # e.g. 1.1-V2-Pla-Mus or 10-V1-Met-Adi
        parts = str(c).split("-")
        if len(parts) >= 4:
            donor_raw = parts[0].split(".")[0]
            visit = parts[1]
            trt = "Metformin" if "met" in parts[2].lower() else ("Placebo" if "pla" in parts[2].lower() else parts[2])
            tiss = "Muscle" if "mus" in parts[3].lower() else ("Adipose" if ("adi" in parts[3].lower() or "fat" in parts[3].lower()) else parts[3])
            rows.append({"sample": c, "donor": f"D{donor_raw}", "visit": visit, "treatment": trt, "tissue": tiss})
    meta = pd.DataFrame(rows).set_index("sample")
    return expr[meta.index], meta

def load_gpl_map(path: Path) -> Dict[str, str]:
    mp = {}
    with gzip.open(path, "rt", errors="replace") as f:
        hdr = None
        for line in f:
            if line.startswith("#") or line.startswith("^") or line.startswith("!"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if hdr is None:
                hdr = parts
                id_i = 0
                sym_i = next((i for i, h in enumerate(hdr) if "gene symbol" in h.lower()), 2)
                continue
            if len(parts) > sym_i:
                pid = parts[id_i].strip()
                sym = parts[sym_i].split("///")[0].strip()
                if pid and sym and sym != "---":
                    mp[pid] = sym
    return mp

def load_series_expr(matrix_path: Path, gpl_map: Dict[str, str]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    meta = parse_series_meta(matrix_path)
    lines = []
    in_tbl = False
    with gzip.open(matrix_path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_tbl:
                lines.append(line.rstrip("\r\n").split("\t"))
    hdr = [x.strip('"') for x in lines[0]]
    df = pd.DataFrame(lines[1:], columns=hdr)
    df["ID_REF"] = df["ID_REF"].str.strip('"')
    df["sym"] = df["ID_REF"].map(gpl_map)
    df = df.dropna(subset=["sym"])
    val_cols = hdr[1:]
    mat = df[val_cols].apply(pd.to_numeric, errors="coerce")
    mat.index = df["sym"]
    mat = mat.groupby(level=0).mean()
    # Log2 transform if raw intensity scale > 50
    if float(np.nanmedian(mat.values)) > 50:
        mat = np.log2(mat.clip(lower=1.0))
    if "geo_accession" in meta.columns:
        meta = meta.set_index("geo_accession")
        common = [c for c in mat.columns if c in meta.index]
        mat, meta = mat[common], meta.loc[common]
    return mat, meta

def load_gse164471_gene() -> Tuple[pd.DataFrame, pd.DataFrame]:
    # Build ENSG -> Symbol map from GSE157585
    ensg_map = {}
    with gzip.open(DATA / "GSE157585_MASTERS_raw_counts.txt.gz", "rt") as f:
        next(f)
        for line in f:
            tok = line.split("\t", 1)[0].strip('"')
            if "_" in tok:
                e, s = tok.split("_", 1)
                ensg_map[e.split(".")[0]] = s
    df = pd.read_csv(DATA / "GSE164471_ENSG_counts.csv.gz", index_col=0)
    count_cols = [c for c in df.columns if str(c).startswith("MUSCLE_")]
    df = df[count_cols].apply(pd.to_numeric, errors="coerce")
    df.index = [ensg_map.get(str(i).split(".")[0], "") for i in df.index]
    df = df[df.index != ""].groupby(level=0).sum()
    expr = log2_cpm(df)
    rows = []
    for c in expr.columns:
        m = re.search(r"AGE(\d+)_([MF])_", str(c))
        if m:
            rows.append({"sample": c, "age": float(m.group(1)), "sex_M": 1.0 if m.group(2) == "M" else 0.0})
    meta = pd.DataFrame(rows).set_index("sample")
    return expr[meta.index], meta

# ==============================================================================
# STUDY RUNNERS
# ==============================================================================
def run_108FvA(pxd1967, meta1967, pxd21652, meta21652, pxd006182, meta006182):
    """108FvA: ATP synthase & 8 mitochondrial complexes protein stoichiometry in human muscle ageing."""
    out_dir = RES / "108FvA_atp_synthase_proteomics"
    out_dir.mkdir(parents=True, exist_ok=True)

    # Overall mitochondrial protein abundance proxy (all subunits across the 8 mito complexes)
    all_mito_genes = sorted({g for gl in MITO_COMPLEXES_108F.values() for g in gl})
    mito_tot_1967, _ = score_module_z(pxd1967, all_mito_genes)
    rows = []
    for cname, genes in MITO_COMPLEXES_108F.items():
        abund, imb, found = complex_imbalance_shared_ref(pxd1967, genes, min_subunits=3)
        if len(found) < 3:
            rows.append({"cohort": "PXD011967_AgeingMuscle", "complex": cname, "n_subunits": len(found),
                         "status": "bot_MISS[INSUFFICIENT_COMPLEX_COVERAGE]"})
            continue
        age = meta1967["Age"].values
        sex = meta1967["Sex_M"].values
        # Unadjusted Spearman with age
        ok_a = np.isfinite(abund.values) & np.isfinite(age)
        r_ab, p_ab = stats.spearmanr(age[ok_a], abund.values[ok_a])
        ok_i = np.isfinite(imb.values) & np.isfinite(age)
        r_im, p_im = stats.spearmanr(age[ok_i], imb.values[ok_i])
        # Primary endpoint: imbalance ~ age + sex + total_mito_protein
        X = np.column_stack([np.ones(len(age)), age / 10.0, sex, mito_tot_1967.values])
        fit_im = ols_fit(imb.values, X, ["intercept", "age_10y", "sex_M", "mito_total"])
        fit_ab = ols_fit(abund.values, X, ["intercept", "age_10y", "sex_M", "mito_total"])
        rows.append({
            "cohort": "PXD011967_AgeingMuscle", "complex": cname, "n_subunits": len(found),
            "effect_metric": "spearman_r", "abund_effect": float(r_ab), "abund_spearman_p": float(p_ab),
            "imb_effect": float(r_im), "imb_spearman_p": float(p_im),
            "imb_adj_beta_10y": fit_im["params"]["age_10y"]["beta"],
            "imb_adj_p": fit_im["params"]["age_10y"]["p"],
            "abund_adj_beta_10y": fit_ab["params"]["age_10y"]["beta"],
            "abund_adj_p": fit_ab["params"]["age_10y"]["p"],
            "n_donors": fit_im["n"], "status": "OK",
        })

    # Replicate in PXD021652 (MA vs NA octogenarians)
    mito_tot_21652, _ = score_module_z(pxd21652, all_mito_genes)
    na_cols = meta21652.index[meta21652["group"] == "NA"]
    ma_cols = meta21652.index[meta21652["group"] == "MA"]
    for cname, genes in MITO_COMPLEXES_108F.items():
        abund, imb, found = complex_imbalance_shared_ref(pxd21652, genes, ref_cols=na_cols, min_subunits=3)
        if len(found) < 3:
            continue
        g_ab = hedges_g(abund.loc[ma_cols], abund.loc[na_cols])
        g_im = hedges_g(imb.loc[ma_cols], imb.loc[na_cols])
        X = np.column_stack([np.ones(len(meta21652)), meta21652["is_MA"].values, mito_tot_21652.values])
        fit_im = ols_fit(imb.values, X, ["intercept", "is_MA", "mito_total"])
        rows.append({
            "cohort": "PXD021652_Octogenarian_MAvsNA", "complex": cname, "n_subunits": len(found),
            "effect_metric": "hedges_g", "abund_effect": g_ab["g"], "abund_spearman_p": g_ab["p"],
            "imb_effect": g_im["g"], "imb_spearman_p": g_im["p"],
            "imb_adj_beta_10y": fit_im["params"]["is_MA"]["beta"],
            "imb_adj_p": fit_im["params"]["is_MA"]["p"],
            "abund_adj_beta_10y": np.nan, "abund_adj_p": np.nan,
            "n_donors": fit_im["n"], "status": "OK",
        })

    df_res = pd.DataFrame(rows)
    df_res["abund_fdr"] = bh_fdr(df_res["abund_spearman_p"].fillna(np.nan))
    df_res["imb_fdr"] = bh_fdr(df_res["imb_spearman_p"].fillna(np.nan))
    df_res["imb_adj_fdr"] = bh_fdr(df_res["imb_adj_p"].fillna(np.nan))
    df_res.to_csv(out_dir / "108FvA_mito_complex_proteomics.csv", index=False)

    # Individual ATP synthase subunit age slopes in PXD011967
    atp_found = resolve_genes(pxd1967.index, MITO_COMPLEXES_108F["ATP_Synthase"])
    sub_rows = []
    age = meta1967["Age"].values
    for g in atp_found:
        v = pxd1967.loc[g].values
        ok = np.isfinite(v) & np.isfinite(age)
        r, p = stats.spearmanr(age[ok], v[ok])
        sub_rows.append({"subunit": g, "n_donors": int(ok.sum()), "age_spearman_r": float(r), "age_p": float(p)})
    df_sub = pd.DataFrame(sub_rows)
    df_sub["age_fdr"] = bh_fdr(df_sub["age_p"])
    df_sub.to_csv(out_dir / "108FvA_ATP_synthase_subunits_PXD011967.csv", index=False)

    atp_1967 = df_res[(df_res["cohort"] == "PXD011967_AgeingMuscle") & (df_res["complex"] == "ATP_Synthase")].to_dict("records")
    atp_21652 = df_res[(df_res["cohort"] == "PXD021652_Octogenarian_MAvsNA") & (df_res["complex"] == "ATP_Synthase")].to_dict("records")
    summary = {
        "study_id": "108FvA",
        "n_donors_PXD011967": int(len(meta1967)),
        "n_donors_PXD021652": int(len(meta21652)),
        "ATP_Synthase_PXD011967": atp_1967[0] if atp_1967 else {},
        "ATP_Synthase_PXD021652": atp_21652[0] if atp_21652 else {},
        "n_complexes_abund_fdr05": int((df_res["abund_fdr"] < 0.05).sum()),
        "n_complexes_imb_adj_fdr05": int((df_res["imb_adj_fdr"] < 0.05).sum()),
        "mechanistic_ceiling": "Protein abundance ratios do not establish physical supercomplex assembly, ATP synthesis rate, membrane potential, or cardiolipin integrity.",
    }
    save_json(summary, out_dir / "108FvA_summary.json")
    return summary

def run_108FvB(pxd21652, meta21652):
    """108FvB: Mitochondrial & frozen 108C module preservation in exceptionally fit octogenarians."""
    out_dir = RES / "108FvB_octogenarian_mito_preservation"
    out_dir.mkdir(parents=True, exist_ok=True)
    na_cols = meta21652.index[meta21652["group"] == "NA"]
    ma_cols = meta21652.index[meta21652["group"] == "MA"]
    all_mito_genes = sorted({g for gl in MITO_COMPLEXES_108F.values() for g in gl})
    mito_tot, _ = score_module_z(pxd21652, all_mito_genes, ref_cols=na_cols)

    rows = []
    for mname, genes in REPLICATION_PANEL_9.items():
        abund, imb, found = complex_imbalance_shared_ref(pxd21652, genes, ref_cols=na_cols, min_subunits=2)
        if len(found) < 2:
            rows.append({"module": mname, "n_proteins": len(found), "status": "bot_MISS[PROTEIN_NOT_QUANTIFIED]"})
            continue
        ga = hedges_g(abund.loc[ma_cols], abund.loc[na_cols])
        gi = hedges_g(imb.loc[ma_cols], imb.loc[na_cols])
        # Mito-adjusted check (critical for MitoRNA_Maintenance)
        X = np.column_stack([np.ones(len(meta21652)), meta21652["is_MA"].values, mito_tot.values])
        fit_adj = ols_fit(abund.values, X, ["intercept", "is_MA", "mito_total"])
        rows.append({
            "module": mname, "n_proteins": len(found),
            "MA_vs_NA_abund_g": ga["g"], "MA_vs_NA_abund_p": ga["p"],
            "MA_vs_NA_imb_g": gi["g"], "MA_vs_NA_imb_p": gi["p"],
            "MA_vs_NA_mito_adj_beta": fit_adj["params"]["is_MA"]["beta"],
            "MA_vs_NA_mito_adj_p": fit_adj["params"]["is_MA"]["p"],
            "status": "OK",
        })
    df = pd.DataFrame(rows)
    df["abund_fdr"] = bh_fdr(df["MA_vs_NA_abund_p"])
    df["imb_fdr"] = bh_fdr(df["MA_vs_NA_imb_p"])
    df.to_csv(out_dir / "108FvB_octogenarian_modules.csv", index=False)
    summary = {
        "study_id": "108FvB",
        "n_MA": int(len(ma_cols)), "n_NA": int(len(na_cols)),
        "n_modules_abund_fdr05": int((df["abund_fdr"] < 0.05).sum()),
        "top_preserved_modules": df.sort_values("MA_vs_NA_abund_p").head(5).to_dict("records"),
        "caveat": "Cross-sectional masters-athlete comparison; does not prove exercise causality.",
    }
    save_json(summary, out_dir / "108FvB_summary.json")
    return summary

def run_108FvC(pxd006182, meta006182):
    """108FvC: Fiber-type-specific mitochondrial ageing (Murgia 2017, donor-level biological replicates)."""
    out_dir = RES / "108FvC_fiber_specific_mito_ageing"
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    panels = {**MITO_COMPLEXES_108F, "SR_Calcium": MODULES_30["A22_Calcium_Handling"]}
    for cname, genes in panels.items():
        abund, imb, found = complex_imbalance_shared_ref(pxd006182, genes, min_subunits=3)
        if len(found) < 3:
            continue
        sub = meta006182.copy()
        sub["abund"] = abund
        sub["imb"] = imb
        slow_o = sub[(sub["fiber_type"] == "Slow") & (sub["age_group"] == "Old")]["abund"]
        slow_y = sub[(sub["fiber_type"] == "Slow") & (sub["age_group"] == "Young")]["abund"]
        fast_o = sub[(sub["fiber_type"] == "Fast") & (sub["age_group"] == "Old")]["abund"]
        fast_y = sub[(sub["fiber_type"] == "Fast") & (sub["age_group"] == "Young")]["abund"]
        gs = hedges_g(slow_o, slow_y)
        gf = hedges_g(fast_o, fast_y)
        # Donor-level Age x FiberType interaction
        is_old = (sub["age_group"] == "Old").astype(float).values
        is_fast = (sub["fiber_type"] == "Fast").astype(float).values
        X = np.column_stack([np.ones(len(sub)), is_old, is_fast, is_old * is_fast])
        fit_ab = ols_fit(sub["abund"].values, X, ["intercept", "Old", "Fast", "Old_x_Fast"])
        fit_im = ols_fit(sub["imb"].values, X, ["intercept", "Old", "Fast", "Old_x_Fast"])
        rows.append({
            "complex": cname, "n_proteins": len(found),
            "slow_Old_vs_Young_g": gs["g"], "slow_p": gs["p"], "n_slow_old": gs["n1"], "n_slow_young": gs["n0"],
            "fast_Old_vs_Young_g": gf["g"], "fast_p": gf["p"], "n_fast_old": gf["n1"], "n_fast_young": gf["n0"],
            "interaction_abund_beta": fit_ab["params"]["Old_x_Fast"]["beta"],
            "interaction_abund_p": fit_ab["params"]["Old_x_Fast"]["p"],
            "interaction_imb_beta": fit_im["params"]["Old_x_Fast"]["beta"],
            "interaction_imb_p": fit_im["params"]["Old_x_Fast"]["p"],
        })
    df = pd.DataFrame(rows)
    df["slow_fdr"] = bh_fdr(df["slow_p"])
    df["fast_fdr"] = bh_fdr(df["fast_p"])
    df["interaction_abund_fdr"] = bh_fdr(df["interaction_abund_p"])
    df.to_csv(out_dir / "108FvC_fiber_specific_donor_level.csv", index=False)
    summary = {
        "study_id": "108FvC",
        "donor_level_replicates": int(meta006182["donor_code"].nunique()),
        "donor_fiber_profiles": int(len(meta006182)),
        "total_single_fibers_aggregated": int(meta006182["n_fibers"].sum()),
        "results": df.to_dict("records"),
    }
    save_json(summary, out_dir / "108FvC_summary.json")
    return summary

def run_108FvE(expr157, meta157):
    """108FvE: Metformin vs Placebo resistance-training interaction (MASTERS RCT GSE157585)."""
    out_dir = RES / "108FvE_metformin_exercise_interaction"
    out_dir.mkdir(parents=True, exist_ok=True)
    # Identify paired donors (both Pre and Post)
    piv = meta157.reset_index().pivot_table(index=["donor", "arm"], columns="timepoint", values="sample", aggfunc="first").dropna(subset=["Pre", "Post"])
    pre_cols = piv["Pre"].tolist()
    rows = []
    for mname, genes in REPLICATION_PANEL_9.items():
        z, found = score_module_z(expr157, genes, ref_cols=pre_cols)
        if len(found) < 2:
            continue
        deltas_met, deltas_pla = [], []
        pre_met, post_met, pre_pla, post_pla = [], [], [], []
        for (donor, arm), r in piv.iterrows():
            v_pre, v_post = float(z.loc[r["Pre"]]), float(z.loc[r["Post"]])
            if arm == "Metformin":
                pre_met.append(v_pre); post_met.append(v_post); deltas_met.append(v_post - v_pre)
            elif arm == "Placebo":
                pre_pla.append(v_pre); post_pla.append(v_post); deltas_pla.append(v_post - v_pre)
        d_pla = paired_dz(post_pla, pre_pla)
        d_met = paired_dz(post_met, pre_met)
        inter = hedges_g(deltas_met, deltas_pla)
        # Classification
        if np.isfinite(inter["p"]) and inter["p"] < 0.05:
            if np.sign(d_met["mean_diff"]) != np.sign(d_pla["mean_diff"]) and d_pla["p"] < 0.1:
                cls = "Opposite_Response"
            elif abs(d_met["mean_diff"]) < abs(d_pla["mean_diff"]):
                cls = "Attenuation"
            else:
                cls = "Concordant_Enhancement"
        else:
            cls = "No_Supported_Interaction"
        rows.append({
            "module": mname, "n_genes": len(found),
            "n_pairs_placebo": d_pla["n"], "placebo_ex_dz": d_pla["dz"], "placebo_ex_p": d_pla["p"],
            "n_pairs_metformin": d_met["n"], "metformin_ex_dz": d_met["dz"], "metformin_ex_p": d_met["p"],
            "interaction_Met_minus_Pla_g": inter["g"], "interaction_diff": inter["diff"], "interaction_p": inter["p"],
            "classification": cls,
        })
    df = pd.DataFrame(rows)
    df["placebo_ex_fdr"] = bh_fdr(df["placebo_ex_p"])
    df["metformin_ex_fdr"] = bh_fdr(df["metformin_ex_p"])
    df["interaction_fdr"] = bh_fdr(df["interaction_p"])
    df.to_csv(out_dir / "108FvE_MASTERS_metformin_exercise_interaction.csv", index=False)
    summary = {
        "study_id": "108FvE",
        "n_paired_placebo": int((piv.index.get_level_values("arm") == "Placebo").sum()),
        "n_paired_metformin": int((piv.index.get_level_values("arm") == "Metformin").sum()),
        "n_interaction_nom05": int((df["interaction_p"] < 0.05).sum()),
        "n_interaction_fdr05": int((df["interaction_fdr"] < 0.05).sum()),
        "results": df.to_dict("records"),
    }
    save_json(summary, out_dir / "108FvE_summary.json")
    return summary

def run_108FvF(expr107, meta107):
    """108FvF: Tissue-specific metformin pharmacogenomics (MILES crossover RCT GSE107894)."""
    out_dir = RES / "108FvF_metformin_tissue_specificity"
    out_dir.mkdir(parents=True, exist_ok=True)
    # Average technical replicates per (donor, tissue, treatment) so DONOR_IS_BIOLOGICAL_REPLICATE=True
    grp_cols, grp_meta = {}, []
    for (donor, tissue, trt), sub in meta107.groupby(["donor", "tissue", "treatment"]):
        key = f"{donor}_{tissue}_{trt}"
        grp_cols[key] = expr107[sub.index].mean(axis=1)
        grp_meta.append({"key": key, "donor": donor, "tissue": tissue, "treatment": trt})
    d_expr = pd.DataFrame(grp_cols)
    d_meta = pd.DataFrame(grp_meta).set_index("key")

    rows = []
    for mname, genes in REPLICATION_PANEL_9.items():
        z, found = score_module_z(d_expr, genes)
        if len(found) < 2:
            continue
        res_t = {}
        deltas = {}
        for tiss in ["Muscle", "Adipose"]:
            sub = d_meta[d_meta["tissue"] == tiss]
            piv = sub.reset_index().pivot(index="donor", columns="treatment", values="key").dropna(subset=["Metformin", "Placebo"])
            m_vals = z.loc[piv["Metformin"]].values
            p_vals = z.loc[piv["Placebo"]].values
            res_t[tiss] = paired_dz(m_vals, p_vals)
            deltas[tiss] = pd.Series(m_vals - p_vals, index=piv.index)
        common_donors = deltas["Muscle"].index.intersection(deltas["Adipose"].index)
        inter = paired_dz(deltas["Muscle"].loc[common_donors], deltas["Adipose"].loc[common_donors]) if len(common_donors) >= 3 else {"dz": np.nan, "p": np.nan, "n": len(common_donors)}
        rows.append({
            "module": mname, "n_genes": len(found),
            "muscle_n_pairs": res_t["Muscle"]["n"], "muscle_Met_vs_Pla_dz": res_t["Muscle"]["dz"], "muscle_p": res_t["Muscle"]["p"],
            "adipose_n_pairs": res_t["Adipose"]["n"], "adipose_Met_vs_Pla_dz": res_t["Adipose"]["dz"], "adipose_p": res_t["Adipose"]["p"],
            "tissue_interaction_n": inter["n"], "muscle_minus_adipose_dz": inter["dz"], "tissue_interaction_p": inter["p"],
        })
    df = pd.DataFrame(rows)
    df["muscle_fdr"] = bh_fdr(df["muscle_p"])
    df["adipose_fdr"] = bh_fdr(df["adipose_p"])
    df["tissue_interaction_fdr"] = bh_fdr(df["tissue_interaction_p"])
    df.to_csv(out_dir / "108FvF_MILES_tissue_metformin.csv", index=False)
    summary = {
        "study_id": "108FvF",
        "n_muscle_pairs": int(df["muscle_n_pairs"].max()) if len(df) else 0,
        "n_adipose_pairs": int(df["adipose_n_pairs"].max()) if len(df) else 0,
        "n_muscle_fdr05": int((df["muscle_fdr"] < 0.05).sum()),
        "n_adipose_fdr05": int((df["adipose_fdr"] < 0.05).sum()),
        "n_interaction_fdr05": int((df["tissue_interaction_fdr"] < 0.05).sum()),
        "results": df.to_dict("records"),
    }
    save_json(summary, out_dir / "108FvF_summary.json")
    return summary

def run_108FvG(pxd1967, meta1967, pxd21652, meta21652, pxd006182, meta006182):
    """108FvG: Nuclear lamina and nuclear pore proteomic validation."""
    out_dir = RES / "108FvG_nuclear_envelope_proteomics"
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    age = meta1967["Age"].values
    na_cols = meta21652.index[meta21652["group"] == "NA"]
    ma_cols = meta21652.index[meta21652["group"] == "MA"]
    for pname, genes in NUCLEAR_PANELS_108F.items():
        z1, f1 = score_module_z(pxd1967, genes)
        if len(f1) >= 1:
            ok = np.isfinite(z1.values) & np.isfinite(age)
            r1, p1 = stats.spearmanr(age[ok], z1.values[ok])
        else:
            r1, p1 = np.nan, np.nan
        z2, f2 = score_module_z(pxd21652, genes, ref_cols=na_cols)
        g2 = hedges_g(z2.loc[ma_cols], z2.loc[na_cols]) if len(f2) >= 1 else {"g": np.nan, "p": np.nan}
        z3, f3 = score_module_z(pxd006182, genes)
        g3 = hedges_g(z3.loc[meta006182["age_group"] == "Old"], z3.loc[meta006182["age_group"] == "Young"]) if len(f3) >= 1 else {"g": np.nan, "p": np.nan}
        rows.append({
            "panel": pname,
            "PXD011967_n_prot": len(f1), "PXD011967_age_r": float(r1) if np.isfinite(r1) else np.nan, "PXD011967_age_p": float(p1) if np.isfinite(p1) else np.nan,
            "PXD021652_n_prot": len(f2), "PXD021652_MA_vs_NA_g": g2["g"], "PXD021652_p": g2["p"],
            "PXD006182_n_prot": len(f3), "PXD006182_Old_vs_Young_g": g3["g"], "PXD006182_p": g3["p"],
        })
    df = pd.DataFrame(rows)
    df["PXD011967_fdr"] = bh_fdr(df["PXD011967_age_p"])
    df["PXD021652_fdr"] = bh_fdr(df["PXD021652_p"])
    df.to_csv(out_dir / "108FvG_nuclear_proteomics.csv", index=False)
    summary = {
        "study_id": "108FvG",
        "results": df.to_dict("records"),
        "mechanistic_ceiling": "Conventional TMT/LFQ proteomics does not separate lamin A from progerin without unique isoform peptides.",
    }
    save_json(summary, out_dir / "108FvG_summary.json")
    return summary

def run_108FvP(pxd1967, meta1967, pxd21652, meta21652, pxd006182, meta006182):
    """108FvP: Sarcoplasmic-reticulum calcium-handling proteome in ageing muscle."""
    out_dir = RES / "108FvP_sr_calcium_proteomics"
    out_dir.mkdir(parents=True, exist_ok=True)
    age = meta1967["Age"].values
    na_cols = meta21652.index[meta21652["group"] == "NA"]
    ma_cols = meta21652.index[meta21652["group"] == "MA"]
    # Fiber-composition proxy in PXD011967: MYH7 (slow) - MYH1/2 (fast)
    myh_slow, _ = score_module_z(pxd1967, ["MYH7"])
    myh_fast, _ = score_module_z(pxd1967, ["MYH1", "MYH2"])
    fiber_ratio = (myh_slow - myh_fast).values

    all_sr_genes = [g for gl in SR_CALCIUM_PANELS_108F.values() for g in gl]
    rows = []
    for g in all_sr_genes:
        rec = {"gene": g}
        if g in pxd1967.index:
            v = pxd1967.loc[g].values
            ok = np.isfinite(v) & np.isfinite(age)
            r, p = stats.spearmanr(age[ok], v[ok])
            X = np.column_stack([np.ones(len(age)), age / 10.0, meta1967["Sex_M"].values, fiber_ratio])
            fit = ols_fit(v, X, ["intercept", "age_10y", "sex_M", "fiber_ratio"])
            rec.update({"PXD011967_age_r": float(r), "PXD011967_age_p": float(p),
                        "PXD011967_fiber_adj_beta10y": fit["params"]["age_10y"]["beta"],
                        "PXD011967_fiber_adj_p": fit["params"]["age_10y"]["p"]})
        else:
            rec.update({"PXD011967_age_r": np.nan, "PXD011967_age_p": np.nan,
                        "PXD011967_fiber_adj_beta10y": np.nan, "PXD011967_fiber_adj_p": np.nan})
        if g in pxd21652.index:
            g2 = hedges_g(pxd21652.loc[g, ma_cols], pxd21652.loc[g, na_cols])
            rec.update({"PXD021652_MA_vs_NA_g": g2["g"], "PXD021652_p": g2["p"]})
        else:
            rec.update({"PXD021652_MA_vs_NA_g": np.nan, "PXD021652_p": np.nan})
        if g in pxd006182.index:
            gs = hedges_g(pxd006182.loc[g, (meta006182["fiber_type"] == "Slow") & (meta006182["age_group"] == "Old")],
                          pxd006182.loc[g, (meta006182["fiber_type"] == "Slow") & (meta006182["age_group"] == "Young")])
            gf = hedges_g(pxd006182.loc[g, (meta006182["fiber_type"] == "Fast") & (meta006182["age_group"] == "Old")],
                          pxd006182.loc[g, (meta006182["fiber_type"] == "Fast") & (meta006182["age_group"] == "Young")])
            rec.update({"PXD006182_slow_g": gs["g"], "PXD006182_slow_p": gs["p"],
                        "PXD006182_fast_g": gf["g"], "PXD006182_fast_p": gf["p"]})
        rows.append(rec)
    df = pd.DataFrame(rows)
    df["PXD011967_fdr"] = bh_fdr(df["PXD011967_age_p"])
    df["PXD021652_fdr"] = bh_fdr(df["PXD021652_p"])
    df.to_csv(out_dir / "108FvP_SR_calcium_proteomics.csv", index=False)
    srl_row = df[df["gene"] == "SRL"].to_dict("records")
    summary = {
        "study_id": "108FvP",
        "n_genes_quantified_PXD011967": int(df["PXD011967_age_r"].notna().sum()),
        "n_genes_quantified_PXD021652": int(df["PXD021652_MA_vs_NA_g"].notna().sum()),
        "SRL_protein_result": srl_row[0] if srl_row else {},
        "mechanistic_ceiling": "Protein abundance does not establish SR Ca2+ uptake kinetics, RyR1 leak, or excitation-contraction efficiency.",
    }
    save_json(summary, out_dir / "108FvP_summary.json")
    return summary

def run_108FvQ(expr157, meta157, expr164, meta164):
    """108FvQ: Independent replication of frozen 108C exercise-reversible ageing modules."""
    out_dir = RES / "108FvQ_exercise_module_replication"
    out_dir.mkdir(parents=True, exist_ok=True)
    # 1. Load GSE8479 (Melov resistance training + ageing)
    gpl2700 = load_gpl_map(DATA / "GPL2700.annot.gz")
    expr8479, meta8479 = load_series_expr(DATA / "GSE8479_series_matrix.txt.gz", gpl2700)
    # Parse GSE8479 titles/source_name: Young, Older before training, Older after training
    t_col = meta8479["title"].astype(str) if "title" in meta8479.columns else meta8479.iloc[:, 0].astype(str)
    s_col = meta8479["source_name_ch1"].astype(str) if "source_name_ch1" in meta8479.columns else t_col
    combo8479 = (t_col + " " + s_col).str.lower()
    y8479 = meta8479.index[combo8479.str.contains("young")]
    o_pre_8479 = meta8479.index[combo8479.str.contains("old|older") & combo8479.str.contains("before|pre")]
    o_post_8479 = meta8479.index[combo8479.str.contains("old|older") & combo8479.str.contains("after|post")]

    # 2. Load GSE5086 (81 human muscle samples ages 16-89)
    gpl570 = load_gpl_map(DATA / "GPL570.annot.gz")
    expr5086, meta5086 = load_series_expr(DATA / "GSE5086_series_matrix.txt.gz", gpl570)
    age5086 = []
    for _, r in meta5086.iterrows():
        txt = " ".join(str(x) for x in r.values)
        m = re.search(r"(\d+)\s*(?:yr|year|y\.o\.|years)", txt, re.I)
        if not m:
            m = re.search(r"age[:\s]+(\d+)", txt, re.I)
        age5086.append(float(m.group(1)) if m else np.nan)
    meta5086["age"] = age5086

    # 3. Placebo-arm paired exercise in GSE157585
    piv157 = meta157[meta157["arm"] == "Placebo"].reset_index().pivot_table(index="donor", columns="timepoint", values="sample", aggfunc="first").dropna(subset=["Pre", "Post"])

    rows = []
    for mname, genes in REPLICATION_PANEL_9.items():
        # GSE8479 age & exercise
        z8, f8 = score_module_z(expr8479, genes, ref_cols=y8479 if len(y8479) >= 5 else None)
        g_age_8 = hedges_g(z8.loc[o_pre_8479], z8.loc[y8479]) if len(f8) >= 2 else {"g": np.nan, "p": np.nan}
        g_ex_8 = hedges_g(z8.loc[o_post_8479], z8.loc[o_pre_8479]) if len(f8) >= 2 else {"g": np.nan, "p": np.nan}
        # GSE157585 Placebo paired exercise
        z157, f157 = score_module_z(expr157, genes, ref_cols=piv157["Pre"].tolist())
        d_ex_157 = paired_dz(z157.loc[piv157["Post"]], z157.loc[piv157["Pre"]]) if len(f157) >= 2 else {"dz": np.nan, "p": np.nan}
        # GSE164471 age
        z164, f164 = score_module_z(expr164, genes)
        ok164 = np.isfinite(z164.values) & np.isfinite(meta164["age"].values)
        r164, p164 = stats.spearmanr(meta164["age"].values[ok164], z164.values[ok164]) if len(f164) >= 2 and ok164.sum() >= 10 else (np.nan, np.nan)
        # GSE5086 age
        z5086, f5086 = score_module_z(expr5086, genes)
        ok5086 = np.isfinite(z5086.values) & np.isfinite(meta5086["age"].values)
        r5086, p5086 = stats.spearmanr(meta5086["age"].values[ok5086], z5086.values[ok5086]) if len(f5086) >= 2 and ok5086.sum() >= 10 else (np.nan, np.nan)

        rows.append({
            "module": mname,
            "GSE8479_age_g": g_age_8["g"], "GSE8479_age_p": g_age_8["p"],
            "GSE8479_ex_g": g_ex_8["g"], "GSE8479_ex_p": g_ex_8["p"],
            "GSE157585_Pla_ex_dz": d_ex_157["dz"], "GSE157585_Pla_ex_p": d_ex_157["p"],
            "GSE164471_age_r": float(r164) if np.isfinite(r164) else np.nan, "GSE164471_age_p": float(p164) if np.isfinite(p164) else np.nan,
            "GSE5086_age_r": float(r5086) if np.isfinite(r5086) else np.nan, "GSE5086_age_p": float(p5086) if np.isfinite(p5086) else np.nan,
        })
    df = pd.DataFrame(rows)
    for col in ["GSE8479_age_p", "GSE8479_ex_p", "GSE157585_Pla_ex_p", "GSE164471_age_p", "GSE5086_age_p"]:
        df[col.replace("_p", "_fdr")] = bh_fdr(df[col])
    df.to_csv(out_dir / "108FvQ_exercise_age_replication.csv", index=False)
    summary = {
        "study_id": "108FvQ",
        "cohorts": {
            "GSE8479": {"n_young": int(len(y8479)), "n_old_pre": int(len(o_pre_8479)), "n_old_post": int(len(o_post_8479))},
            "GSE157585_Placebo": {"n_pairs": int(len(piv157))},
            "GSE164471": {"n_donors": int(len(meta164))},
            "GSE5086": {"n_with_age": int(meta5086["age"].notna().sum())},
        },
        "results": df.to_dict("records"),
    }
    save_json(summary, out_dir / "108FvQ_summary.json")
    return summary

if __name__ == "__main__":
    print("Loading proteomics cohorts...")
    pxd1967, meta1967 = load_pxd011967()
    pxd21652, meta21652 = load_pxd021652()
    pxd006182, meta006182 = load_pxd006182()
    print(f"  PXD011967: {pxd1967.shape}, donors={len(meta1967)}")
    print(f"  PXD021652: {pxd21652.shape}, donors={len(meta21652)} (MA={(meta21652['group']=='MA').sum()}, NA={(meta21652['group']=='NA').sum()})")
    print(f"  PXD006182: {pxd006182.shape}, donor_fiber_profiles={len(meta006182)}, unique_donors={meta006182['donor_code'].nunique()}")

    print("Loading RCT & replication RNA-seq cohorts...")
    expr157, meta157 = load_gse157585()
    expr107, meta107 = load_gse107894()
    expr164, meta164 = load_gse164471_gene()
    print(f"  GSE157585: {expr157.shape} | GSE107894: {expr107.shape} | GSE164471: {expr164.shape}")

    p1 = {
        "108FvA": run_108FvA(pxd1967, meta1967, pxd21652, meta21652, pxd006182, meta006182),
        "108FvB": run_108FvB(pxd21652, meta21652),
        "108FvC": run_108FvC(pxd006182, meta006182),
        "108FvE": run_108FvE(expr157, meta157),
        "108FvF": run_108FvF(expr107, meta107),
        "108FvG": run_108FvG(pxd1967, meta1967, pxd21652, meta21652, pxd006182, meta006182),
        "108FvP": run_108FvP(pxd1967, meta1967, pxd21652, meta21652, pxd006182, meta006182),
        "108FvQ": run_108FvQ(expr157, meta157, expr164, meta164),
    }
    save_json(p1, RES / "phase1_summary.json")
    print("\n=== PHASE 1 COMPLETE (8/8 STUDIES) ===")
    for k, v in p1.items():
        print(f"  {k}: keys={list(v.keys())[:5]}")
