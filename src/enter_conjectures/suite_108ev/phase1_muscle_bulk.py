#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 108Ev Phase 1: Bulk Human Muscle Studies
Executes 7 studies on live public GEO data under ENTER-SIS 4.2:
  - 108EvA: Independent nuclear lamina & pore transcriptional replication (GSE117525, GSE1428, GSE175495)
  - 108EvD: Nuclear envelope & maintenance modules vs frailty/sarcopenia (GSE117525, GSE167186)
  - 108EvE: Biological muscle ageing at fixed chronological age ~80y (GSE174106 PROOF, n=72)
  - 108EvF: Disuse vs Ageing Triangulation (GSE126865 bed rest, GSE117525, GSE1428)
  - 108EvG: Acute exercise responsiveness vs chronic resilience (GSE151066, GSE330697, GSE28422)
  - 108EvH: NAD+ transcriptional compensation vs mitochondrial abundance (GSE175495, GSE126865, GSE151066, GSE117525)
  - 108EvR: Proteostasis network redistribution P01-P10 & CCT/TRiC TOST equivalence (GSE117525, GSE165630, GSE126865, GSE175495)
"""
from __future__ import annotations

import gzip
import re
import tarfile
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from core_108ev import (
    BASE, DATA, RES,
    MODULES_CORE, NAD_SUBMODULES, PROTEOSTASIS_10, NUCLEAR_ENVELOPE_PRIMARY_12,
    resolve_genes, bh_fdr, hedges_g, paired_dz, tost_equivalence,
    dersimonian_laird, ols_fit, log2_cpm, score_module_z,
    load_ncbi_gene_maps, parse_series_meta, save_json,
)


def extract_kv(row: pd.Series, key_prefix: str) -> str:
    kp = key_prefix.lower()
    for v in row.values:
        s = str(v).strip()
        if s.lower().startswith(kp):
            return s.split(":", 1)[1].strip()
    return ""


def load_gpl96_map() -> Dict[str, str]:
    mp: Dict[str, str] = {}
    with gzip.open(DATA / "GPL96.annot.gz", "rt", errors="replace") as f:
        hdr = None
        for ln in f:
            if ln.startswith(("#", "^", "!")):
                continue
            p = ln.rstrip("\r\n").split("\t")
            if hdr is None:
                hdr = p
                sym_i = next((i for i, h in enumerate(hdr) if h.lower() == "gene symbol"), 2)
                continue
            if len(p) > sym_i:
                sym = p[sym_i].split("///")[0].strip()
                if sym and sym != "---":
                    mp[p[0].strip()] = sym
    return mp


def load_series_matrix_expr(gz_path: Path, probe_map: Dict[str, str]) -> pd.DataFrame:
    rows, idx = [], []
    cols = None
    with gzip.open(gz_path, "rt", errors="replace") as f:
        in_tbl = False
        for ln in f:
            if ln.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            if ln.startswith("!series_matrix_table_end"):
                break
            if not in_tbl:
                continue
            p = [x.strip().strip('"') for x in ln.rstrip("\r\n").split("\t")]
            if cols is None:
                cols = p[1:]
                continue
            pid = p[0]
            sym = probe_map.get(pid)
            if not sym and pid.endswith("_at"):
                sym = probe_map.get(pid[:-3])
            if not sym:
                continue
            try:
                vals = [float(x) if x not in ("", "NA", "null", "NaN") else np.nan for x in p[1:len(cols)+1]]
                if len(vals) == len(cols):
                    idx.append(sym)
                    rows.append(vals)
            except ValueError:
                continue
    df = pd.DataFrame(rows, index=idx, columns=cols)
    return df.groupby(level=0).mean()


def load_gse117525(entrez_map: Dict[str, str]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    meta = parse_series_meta(DATA / "GSE117525_series_matrix.txt.gz")
    meta["group"] = [extract_kv(r, "group:") for _, r in meta.iterrows()]
    meta["subject"] = [extract_kv(r, "subjectid:") for _, r in meta.iterrows()]
    meta["sex"] = [extract_kv(r, "sex:") for _, r in meta.iterrows()]
    meta["age"] = [pd.to_numeric(extract_kv(r, "age (yrs):"), errors="coerce") for _, r in meta.iterrows()]
    meta["bmi"] = [pd.to_numeric(extract_kv(r, "bmi (kg/m2):"), errors="coerce") for _, r in meta.iterrows()]
    expr = load_series_matrix_expr(DATA / "GSE117525_series_matrix.txt.gz", entrez_map)
    common = [c for c in meta.index if c in expr.columns]
    return expr[common], meta.loc[common]


def load_gse1428(gpl96_map: Dict[str, str]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    meta = parse_series_meta(DATA / "GSE1428_series_matrix.txt.gz")
    desc = meta.get("description", pd.Series("", index=meta.index)).astype(str)
    meta["age_group"] = np.where(desc.str.contains("Young", case=False), "Young", "Old")
    expr = load_series_matrix_expr(DATA / "GSE1428_series_matrix.txt.gz", gpl96_map)
    # Log2 transform if raw Affymetrix intensities (>50)
    if float(np.nanmedian(expr.values)) > 30:
        expr = np.log2(expr.clip(lower=1.0))
    common = [c for c in meta.index if c in expr.columns]
    return expr[common], meta.loc[common]


def load_gse175495() -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    df_m = pd.read_csv(DATA / "GSE175495_Muscle_simple_counts.txt.gz", sep="\t", index_col=0)
    df_m = df_m.groupby(level=0).sum()
    expr_m = log2_cpm(df_m)
    meta_m = pd.DataFrame({
        "sample": expr_m.columns,
        "age_group": ["Old" if "Old" in Path(c).name else "Young" for c in expr_m.columns],
    }).set_index("sample")

    df_a = pd.read_csv(DATA / "GSE175495_Adipose_simple_counts.txt.gz", sep="\t", comment="#", index_col=0, on_bad_lines="skip", low_memory=False)
    df_a = df_a.groupby(level=0).sum()
    expr_a = log2_cpm(df_a)
    meta_a = pd.DataFrame({
        "sample": expr_a.columns,
        "age_group": ["Old" if "Old" in Path(c).name else "Young" for c in expr_a.columns],
    }).set_index("sample")
    return expr_m, meta_m, expr_a, meta_a


def load_gse174106() -> Tuple[pd.DataFrame, pd.DataFrame]:
    meta = parse_series_meta(DATA / "GSE174106_series_matrix.txt.gz")
    meta["group"] = [extract_kv(r, "group:") for _, r in meta.iterrows()]
    meta["sex"] = [extract_kv(r, "sex:") for _, r in meta.iterrows()]
    meta["age"] = [pd.to_numeric(extract_kv(r, "age (years):"), errors="coerce") for _, r in meta.iterrows()]
    meta["alm_cat"] = [extract_kv(r, "appendicular lean mass (alm):") for _, r in meta.iterrows()]
    meta["alm_var_pct_yr"] = [pd.to_numeric(extract_kv(r, "alm variation (%/year):"), errors="coerce") for _, r in meta.iterrows()]
    df = pd.read_csv(DATA / "GSE174106_Bechet_Raw_Counts.txt.gz", sep="\t", index_col=0)
    df.index = [str(i).split("|")[0].strip() for i in df.index]
    df = df.groupby(level=0).sum()
    # Map count columns "6_FRE-RE-004|Female_Gain" -> title "6_FRE-RE-004" -> GSM
    title_to_gsm = {str(r["title"]).strip(): gsm for gsm, r in meta.iterrows()}
    new_cols = {}
    for c in df.columns:
        t = str(c).split("|")[0].strip()
        if t in title_to_gsm:
            new_cols[c] = title_to_gsm[t]
    df = df[list(new_cols.keys())].rename(columns=new_cols)
    expr = log2_cpm(df)
    common = [c for c in meta.index if c in expr.columns]
    return expr[common], meta.loc[common]


def load_gse126865() -> Tuple[pd.DataFrame, pd.DataFrame]:
    xl = pd.read_excel(DATA / "GSE126865_Results_processed_data_file.xlsx", sheet_name=0)
    read_cols = [c for c in xl.columns if "(Reads)" in str(c)]
    sub = xl[["Gene"] + read_cols].dropna(subset=["Gene"]).copy()
    sub["Gene"] = sub["Gene"].astype(str).str.strip()
    sub = sub.groupby("Gene")[read_cols].sum()
    expr = log2_cpm(sub)
    rows = []
    for c in read_cols:
        m = re.match(r"(\d+)\.(pre|post)", str(c), re.I)
        if m:
            rows.append({"sample": c, "subject": m.group(1), "timepoint": m.group(2).capitalize()})
    meta = pd.DataFrame(rows).set_index("sample")
    return expr[meta.index], meta


def load_gse151066() -> Tuple[pd.DataFrame, pd.DataFrame]:
    meta = parse_series_meta(DATA / "GSE151066_series_matrix.txt.gz")
    meta["cohort"] = [extract_kv(r, "cohort:") for _, r in meta.iterrows()]
    meta["timepoint"] = [extract_kv(r, "time.point:") for _, r in meta.iterrows()]
    meta["subject"] = [extract_kv(r, "subject.id:") for _, r in meta.iterrows()]
    meta["sex"] = [extract_kv(r, "gender:") for _, r in meta.iterrows()]
    df = pd.read_csv(DATA / "GSE151066_rsem_genes_count.txt.gz", sep=r"\s+", index_col=0)
    df.index = [str(i).strip().strip('"') for i in df.index]
    df.columns = [str(c).strip().strip('"') for c in df.columns]
    title_to_gsm = {str(r["title"]).strip(): gsm for gsm, r in meta.iterrows()}
    keep = {c: title_to_gsm[c] for c in df.columns if c in title_to_gsm}
    df = df[list(keep.keys())].rename(columns=keep).groupby(level=0).sum()
    expr = log2_cpm(df)
    common = [c for c in meta.index if c in expr.columns]
    return expr[common], meta.loc[common]


def load_gse165630() -> Tuple[pd.DataFrame, pd.DataFrame]:
    meta = parse_series_meta(DATA / "GSE165630_series_matrix.txt.gz")
    meta["age"] = [pd.to_numeric(extract_kv(r, "age (years):"), errors="coerce") for _, r in meta.iterrows()]
    meta["weekly_hrs"] = [pd.to_numeric(extract_kv(r, "average weekly hours of training:"), errors="coerce") for _, r in meta.iterrows()]
    meta["group"] = np.where(meta["weekly_hrs"].fillna(0) > 0, "Lifelong_Trained", "Sedentary")
    series_dict = {}
    with tarfile.open(DATA / "GSE165630_RAW.tar") as tf:
        for mem in tf.getmembers():
            if not mem.name.endswith(".txt.gz"):
                continue
            gsm = mem.name.split("_")[0]
            with gzip.open(tf.extractfile(mem), "rt", errors="replace") as f:
                df_s = pd.read_csv(f, sep="\t")
                syms = df_s.iloc[:, 0].astype(str).str.split("_", n=1).str[-1]
                vals = pd.to_numeric(df_s.iloc[:, 1], errors="coerce").fillna(0.0)
                s = pd.Series(vals.values, index=syms).groupby(level=0).sum()
                series_dict[gsm] = np.log2(s + 1.0)
    expr = pd.DataFrame(series_dict).fillna(0.0)
    common = [c for c in meta.index if c in expr.columns]
    return expr[common], meta.loc[common]


def load_gse167186_bulk() -> Tuple[pd.DataFrame, pd.DataFrame]:
    meta = parse_series_meta(DATA / "GSE167186-GPL20301_series_matrix.txt.gz")
    meta["group"] = [extract_kv(r, "group:") for _, r in meta.iterrows()]
    meta["age"] = [pd.to_numeric(extract_kv(r, "age:"), errors="coerce") for _, r in meta.iterrows()]
    df = pd.read_csv(DATA / "GSE167186_counts.csv.gz", index_col=0)
    df = df.groupby(level=0).sum()
    # Map title (e.g. X_10 or 10) -> GSM
    title_to_gsm = {}
    for gsm, r in meta.iterrows():
        t = str(r["title"]).strip()
        title_to_gsm[t] = gsm
        title_to_gsm[f"X_{t}"] = gsm
        m = re.search(r"(\d+)$", t)
        if m:
            title_to_gsm[f"X_{m.group(1)}"] = gsm
    keep = {c: title_to_gsm[c] for c in df.columns if c in title_to_gsm}
    df = df[list(keep.keys())].rename(columns=keep)
    expr = log2_cpm(df)
    common = [c for c in meta.index if c in expr.columns]
    return expr[common], meta.loc[common]


def load_gse330697(ensg_map: Dict[str, str]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    meta = parse_series_meta(DATA / "GSE330697_series_matrix.txt.gz")
    df = pd.read_csv(DATA / "GSE330697_Final_raw_gene_counts_GEO.tsv.gz", sep="\t", index_col=0)
    df.index = [ensg_map.get(str(i).split(".")[0], str(i)) for i in df.index]
    df = df.groupby(level=0).sum()
    expr = log2_cpm(df)
    # Match Sample_01..Sample_93 by order or title
    if len(expr.columns) == len(meta):
        expr.columns = meta.index
    meta["timepoint"] = np.where(meta["title"].str.contains("After|Post", case=False), "Post", "Pre")
    meta["subject"] = [re.search(r"ID\s+(\S+),", str(t)).group(1) if re.search(r"ID\s+(\S+),", str(t)) else str(t) for t in meta["title"]]
    meta["group"] = [re.search(r"Group\s+(\d+)", str(t)).group(1) if re.search(r"Group\s+(\d+)", str(t)) else "Unknown" for t in meta["title"]]
    return expr, meta


def run_108EvA(expr117, meta117, expr1428, meta1428, expr175m, meta175m):
    out = RES / "studies/108EvA_nuclear_envelope_replication"
    out.mkdir(parents=True, exist_ok=True)
    cohorts = {
        "GSE117525_HealthyOld_vs_Young": (
            expr117,
            meta117.index[meta117["group"] == "Healthy older (baseline)"],
            meta117.index[meta117["group"] == "Young (baseline)"],
        ),
        "GSE1428_Old_vs_Young": (
            expr1428,
            meta1428.index[meta1428["age_group"] == "Old"],
            meta1428.index[meta1428["age_group"] == "Young"],
        ),
        "GSE175495_ActiveOld_vs_Young": (
            expr175m,
            meta175m.index[meta175m["age_group"] == "Old"],
            meta175m.index[meta175m["age_group"] == "Young"],
        ),
    }
    mod_rows, meta_rows, gene_rows = [], [], []
    for mname in ["A08_Nuclear_Lamina", "Nuclear_Pore", "Nuclear_Envelope_12"]:
        genes = MODULES_CORE[mname]
        gs, ses = [], []
        for cname, (ex, old_c, yng_c) in cohorts.items():
            z, found = score_module_z(ex, genes, ref_cols=yng_c)
            res = hedges_g(z.loc[old_c], z.loc[yng_c])
            mod_rows.append({"module": mname, "cohort": cname, "n_genes": len(found), **res})
            gs.append(res["g"]); ses.append(res["se"])
        dl = dersimonian_laird(gs, ses)
        meta_rows.append({"module": mname, **dl})
    # Per-gene across the 12 primary nuclear envelope genes
    for gname in NUCLEAR_ENVELOPE_PRIMARY_12:
        gs, ses = [], []
        rec = {"gene": gname}
        for cname, (ex, old_c, yng_c) in cohorts.items():
            found = resolve_genes(ex.index, [gname])
            if found:
                res = hedges_g(ex.loc[found[0], old_c], ex.loc[found[0], yng_c])
                rec[f"{cname.split('_')[0]}_g"] = res["g"]
                rec[f"{cname.split('_')[0]}_p"] = res["p"]
                gs.append(res["g"]); ses.append(res["se"])
        dl = dersimonian_laird(gs, ses)
        rec.update({"re_g": dl["re_est"], "re_se": dl["re_se"], "re_p": dl["p"], "I2_pct": dl["I2_pct"]})
        gene_rows.append(rec)

    df_mod = pd.DataFrame(mod_rows); df_mod["fdr"] = bh_fdr(df_mod["p"])
    df_meta = pd.DataFrame(meta_rows); df_meta["fdr"] = bh_fdr(df_meta["p"])
    df_gene = pd.DataFrame(gene_rows); df_gene["re_fdr"] = bh_fdr(df_gene["re_p"])
    df_mod.to_csv(out / "108EvA_cohort_module_effects.csv", index=False)
    df_meta.to_csv(out / "108EvA_meta_analysis.csv", index=False)
    df_gene.to_csv(out / "108EvA_12gene_meta.csv", index=False)
    s = {"study_id": "108EvA", "meta_analysis": df_meta.to_dict("records"), "cohorts": df_mod.to_dict("records")}
    save_json(s, out / "108EvA_summary.json")
    print("  108EvA done:", [(r["module"], round(r["re_est"], 3), round(r["p"], 4), round(r["I2_pct"], 1)) for r in meta_rows])
    return s


def run_108EvD(expr117, meta117, expr167, meta167):
    out = RES / "studies/108EvD_nuclear_frailty"
    out.mkdir(parents=True, exist_ok=True)
    mods = ["A08_Nuclear_Lamina", "Nuclear_Pore", "A16_OXPHOS", "A28_Cellular_Senescence", "SR_Calcium"]
    yng117 = meta117.index[meta117["group"] == "Young (baseline)"]
    hold117 = meta117.index[meta117["group"] == "Healthy older (baseline)"]
    frail117 = meta117.index[meta117["group"] == "Frail (baseline)"]
    # Paired 6-month training in GSE117525
    pre_m = meta117[meta117["group"].str.contains("baseline", case=False) & ~meta117["group"].str.contains("Young", case=False)]
    post_m = meta117[meta117["group"].str.contains("after training", case=False)]
    pair_subjs = sorted(set(pre_m["subject"]) & set(post_m["subject"]))
    pre_cols = [pre_m.index[pre_m["subject"] == s][0] for s in pair_subjs]
    post_cols = [post_m.index[post_m["subject"] == s][0] for s in pair_subjs]

    # GSE167186 sarcopenic vs old healthy
    grp167 = meta167["group"].astype(str)
    sarc167 = meta167.index[grp167.str.contains("Sarc", case=False)]
    old167 = meta167.index[grp167.str.contains("Old", case=False) & ~grp167.str.contains("Sarc", case=False)]

    rows = []
    for mname in mods:
        genes = MODULES_CORE[mname]
        z117, _ = score_module_z(expr117, genes, ref_cols=yng117)
        c1 = hedges_g(z117.loc[hold117], z117.loc[yng117])
        c2 = hedges_g(z117.loc[frail117], z117.loc[hold117])
        # Age+sex adjusted frailty (Frail vs Healthy older)
        sub_fh = meta117.loc[list(hold117) + list(frail117)].copy()
        is_frail = (sub_fh["group"] == "Frail (baseline)").astype(float).values
        sex_m = (sub_fh["sex"].str.upper() == "M").astype(float).values
        age_v = sub_fh["age"].fillna(sub_fh["age"].median()).values
        adj_f = ols_fit(np.column_stack([np.ones(len(sub_fh)), is_frail, age_v, sex_m]), z117.loc[sub_fh.index].values, target_col=1)
        c4 = paired_dz(z117.loc[post_cols].values, z117.loc[pre_cols].values)

        z167, _ = score_module_z(expr167, genes, ref_cols=old167)
        c3 = hedges_g(z167.loc[sarc167], z167.loc[old167])
        rows.append({
            "module": mname,
            "HealthyOld_vs_Young_g": c1["g"], "HealthyOld_vs_Young_p": c1["p"],
            "Frail_vs_HealthyOld_g": c2["g"], "Frail_vs_HealthyOld_p": c2["p"],
            "Frail_adj_agesex_beta": adj_f["beta"], "Frail_adj_agesex_p": adj_f["p"],
            "Sarcopenic_vs_HealthyOld_g": c3["g"], "Sarcopenic_vs_HealthyOld_p": c3["p"],
            "Training_6mo_paired_dz": c4["dz"], "Training_6mo_p": c4["p"], "Training_n_pairs": c4["n"],
        })
    df = pd.DataFrame(rows)
    for col in ("HealthyOld_vs_Young_p", "Frail_vs_HealthyOld_p", "Frail_adj_agesex_p", "Sarcopenic_vs_HealthyOld_p", "Training_6mo_p"):
        df[col.replace("_p", "_fdr")] = bh_fdr(df[col])
    df.to_csv(out / "108EvD_frailty_sarcopenia_training.csv", index=False)
    s = {"study_id": "108EvD", "n_pairs_training": len(pair_subjs), "n_sarc167": len(sarc167), "n_old167": len(old167), "results": df.to_dict("records")}
    save_json(s, out / "108EvD_summary.json")
    print(f"  108EvD done (training pairs={len(pair_subjs)}, sarc={len(sarc167)} vs old={len(old167)})")
    return s


def run_108EvE(expr174, meta174):
    out = RES / "studies/108EvE_fixed_age_muscle_resilience"
    out.mkdir(parents=True, exist_ok=True)
    mods = ["A08_Nuclear_Lamina", "Nuclear_Pore", "A16_OXPHOS", "A28_Cellular_Senescence", "SR_Calcium", "A29_Chromatin_Maintenance"]
    sarc_c = meta174.index[meta174["alm_cat"].str.contains("sarc", case=False)]
    gain_c = meta174.index[meta174["alm_cat"].str.contains("gain", case=False)]
    sex_m = (meta174["sex"].str.lower() == "male").astype(float).values
    age_v = meta174["age"].fillna(meta174["age"].median()).values
    alm_v = meta174["alm_var_pct_yr"].values
    rows = []
    for mname in mods:
        z, found = score_module_z(expr174, MODULES_CORE[mname])
        g_sg = hedges_g(z.loc[sarc_c], z.loc[gain_c])
        ok = np.isfinite(alm_v) & np.isfinite(z.values)
        r_sp, p_sp = stats.spearmanr(z.values[ok], alm_v[ok])
        adj = ols_fit(np.column_stack([np.ones(len(meta174)), z.values, sex_m, age_v]), alm_v, target_col=1)
        rows.append({
            "module": mname, "n_genes": len(found),
            "Sarc_vs_Gain_g": g_sg["g"], "Sarc_vs_Gain_p": g_sg["p"],
            "ALM_var_spearman_r": float(r_sp), "ALM_var_spearman_p": float(p_sp),
            "ALM_var_adj_sex_age_beta": adj["beta"], "ALM_var_adj_p": adj["p"], "n": int(ok.sum()),
        })
    df = pd.DataFrame(rows)
    df["Sarc_vs_Gain_fdr"] = bh_fdr(df["Sarc_vs_Gain_p"])
    df["ALM_var_adj_fdr"] = bh_fdr(df["ALM_var_adj_p"])
    df.to_csv(out / "108EvE_PROOF_fixed_age_resilience.csv", index=False)
    s = {
        "study_id": "108EvE",
        "cohort": "GSE174106 (PROOF ~80y)",
        "phenotype_public": True,
        "n_total": int(len(meta174)),
        "age_range": [float(meta174["age"].min()), float(meta174["age"].max())],
        "group_counts": meta174["alm_cat"].value_counts().to_dict(),
        "results": df.to_dict("records"),
    }
    save_json(s, out / "108EvE_summary.json")
    print(f"  108EvE done (PROOF n={len(meta174)}, groups={s['group_counts']})")
    return s


def run_108EvF(expr126, meta126, expr117, meta117, expr1428, meta1428):
    out = RES / "studies/108EvF_disuse_ageing_decomposition"
    out.mkdir(parents=True, exist_ok=True)
    mods = ["A08_Nuclear_Lamina", "Nuclear_Pore", "A16_OXPHOS", "ATP_Synthase", "A28_Cellular_Senescence", "SR_Calcium", "A29_Chromatin_Maintenance", "A26_Inflammatory_Signaling"]
    # Bed rest pairs (n=3)
    subjs126 = sorted(meta126["subject"].unique())
    pre126 = [meta126.index[(meta126["subject"] == s) & (meta126["timepoint"] == "Pre")][0] for s in subjs126]
    post126 = [meta126.index[(meta126["subject"] == s) & (meta126["timepoint"] == "Post")][0] for s in subjs126]

    yng117 = meta117.index[meta117["group"] == "Young (baseline)"]
    hold117 = meta117.index[meta117["group"] == "Healthy older (baseline)"]
    pre_m = meta117[meta117["group"].str.contains("baseline", case=False) & ~meta117["group"].str.contains("Young", case=False)]
    post_m = meta117[meta117["group"].str.contains("after training", case=False)]
    ps117 = sorted(set(pre_m["subject"]) & set(post_m["subject"]))
    pre117 = [pre_m.index[pre_m["subject"] == s][0] for s in ps117]
    post117 = [post_m.index[post_m["subject"] == s][0] for s in ps117]

    yng1428 = meta1428.index[meta1428["age_group"] == "Young"]
    old1428 = meta1428.index[meta1428["age_group"] == "Old"]

    rows = []
    for mname in mods:
        genes = MODULES_CORE[mname]
        z126, _ = score_module_z(expr126, genes, ref_cols=pre126)
        D = paired_dz(z126.loc[post126].values, z126.loc[pre126].values)
        z117, _ = score_module_z(expr117, genes, ref_cols=yng117)
        A1 = hedges_g(z117.loc[hold117], z117.loc[yng117])
        E = paired_dz(z117.loc[post117].values, z117.loc[pre117].values)
        z1428, _ = score_module_z(expr1428, genes, ref_cols=yng1428)
        A2 = hedges_g(z1428.loc[old1428], z1428.loc[yng1428])
        A_meta = dersimonian_laird([A1["g"], A2["g"]], [A1["se"], A2["se"]])
        a_est, d_est, e_est = A_meta["re_est"], D["dz"], E["dz"]
        if a_est < -0.2 and d_est < -0.2 and e_est > 0.2:
            cls = "Disuse_Compatible_Decline"
        elif a_est > 0.2 and d_est > 0.2 and e_est < -0.2:
            cls = "Disuse_Compatible_Accumulation"
        elif abs(a_est) > 0.3 and abs(d_est) < 0.25:
            cls = "Candidate_Ageing_Specific"
        elif abs(d_est) > 0.5 and (d_est * e_est < 0):
            cls = "Activity_Sensitive"
        else:
            cls = "Context_Dependent_or_Unresolved"
        rows.append({
            "module": mname,
            "Ageing_meta_g": a_est, "Ageing_meta_p": A_meta["p"],
            "BedRest_10d_dz": d_est, "BedRest_p_exact": D["p_exact_signflip"], "BedRest_n_pairs": D["n"],
            "Training_6mo_dz": e_est, "Training_6mo_p": E["p"],
            "triangulation_class": cls,
        })
    df = pd.DataFrame(rows)
    df["Ageing_meta_fdr"] = bh_fdr(df["Ageing_meta_p"])
    df["Training_6mo_fdr"] = bh_fdr(df["Training_6mo_p"])
    r_ad, p_ad = stats.spearmanr(df["Ageing_meta_g"], df["BedRest_10d_dz"])
    r_de, p_de = stats.spearmanr(df["BedRest_10d_dz"], df["Training_6mo_dz"])
    df.to_csv(out / "108EvF_disuse_ageing_triangulation.csv", index=False)
    s = {
        "study_id": "108EvF",
        "bed_rest_n_pairs": len(subjs126),
        "bed_rest_exact_p_min": 2.0 / (2 ** len(subjs126)),
        "ageing_vs_bedrest_spearman_r": float(r_ad), "ageing_vs_bedrest_p": float(p_ad),
        "bedrest_vs_training_spearman_r": float(r_de), "bedrest_vs_training_p": float(p_de),
        "results": df.to_dict("records"),
    }
    save_json(s, out / "108EvF_summary.json")
    print(f"  108EvF done: Ageing vs BedRest r={r_ad:+.3f} (p={p_ad:.3f}), BedRest vs Training r={r_de:+.3f} (p={p_de:.3f})")
    return s


def run_108EvG(expr151, meta151, expr330, meta330):
    out = RES / "studies/108EvG_exercise_response_dynamics"
    out.mkdir(parents=True, exist_ok=True)
    mods = ["A08_Nuclear_Lamina", "Nuclear_Pore", "A16_OXPHOS", "A28_Cellular_Senescence", "SR_Calcium"]
    rows = []
    # GSE151066: Active vs Sedentary at Pre, Post, 3h
    pre_all = meta151.index[meta151["timepoint"].str.lower() == "pre"]
    for mname in mods:
        z, _ = score_module_z(expr151, MODULES_CORE[mname], ref_cols=pre_all)
        act_pre = meta151.index[(meta151["cohort"].str.contains("Active", case=False)) & (meta151["timepoint"].str.lower() == "pre")]
        sed_pre = meta151.index[(meta151["cohort"].str.contains("Sedentary", case=False)) & (meta151["timepoint"].str.lower() == "pre")]
        base_g = hedges_g(z.loc[act_pre], z.loc[sed_pre])
        # Compute paired Post - Pre and 3h - Pre per cohort
        deltas = {}
        for coh in ("Active", "Sedentary"):
            sub_m = meta151[meta151["cohort"].str.contains(coh, case=False)]
            for tp in ("Post", "3h"):
                p_sub = sub_m[sub_m["timepoint"].str.lower() == "pre"].set_index("subject")
                t_sub = sub_m[sub_m["timepoint"].str.lower().str.contains(tp.lower())].set_index("subject")
                common_s = sorted(set(p_sub.index) & set(t_sub.index))
                dvals = [float(z.loc[t_sub.loc[s].name if isinstance(t_sub.loc[s], pd.Series) else t_sub.loc[s].iloc[0].name] - z.loc[p_sub.loc[s].name if isinstance(p_sub.loc[s], pd.Series) else p_sub.loc[s].iloc[0].name]) for s in common_s] if False else []
                # Safe lookup using GSM column
                p_map = sub_m[sub_m["timepoint"].str.lower() == "pre"].groupby("subject").apply(lambda g: g.index[0]).to_dict()
                t_map = sub_m[sub_m["timepoint"].str.lower().str.contains(tp.lower())].groupby("subject").apply(lambda g: g.index[0]).to_dict()
                cs = sorted(set(p_map) & set(t_map))
                d_arr = np.array([float(z.loc[t_map[s]] - z.loc[p_map[s]]) for s in cs])
                deltas[(coh, tp)] = d_arr
        inter_post = hedges_g(deltas[("Active", "Post")], deltas[("Sedentary", "Post")])
        inter_3h = hedges_g(deltas[("Active", "3h")], deltas[("Sedentary", "3h")])
        # GSE330697 paired Post - Pre acute exercise
        z330, _ = score_module_z(expr330, MODULES_CORE[mname])
        p330 = meta330[meta330["timepoint"] == "Pre"].groupby("subject").apply(lambda g: g.index[0]).to_dict()
        t330 = meta330[meta330["timepoint"] == "Post"].groupby("subject").apply(lambda g: g.index[0]).to_dict()
        cs330 = sorted(set(p330) & set(t330))
        d330 = paired_dz([z330.loc[t330[s]] for s in cs330], [z330.loc[p330[s]] for s in cs330])
        rows.append({
            "module": mname,
            "GSE151066_Baseline_Act_vs_Sed_g": base_g["g"], "GSE151066_Baseline_p": base_g["p"],
            "GSE151066_AcutePost_Act_vs_Sed_Int_g": inter_post["g"], "GSE151066_AcutePost_Int_p": inter_post["p"],
            "GSE151066_Delayed3h_Act_vs_Sed_Int_g": inter_3h["g"], "GSE151066_Delayed3h_Int_p": inter_3h["p"],
            "GSE330697_Acute_paired_dz": d330["dz"], "GSE330697_Acute_p": d330["p"], "GSE330697_n_pairs": d330["n"],
        })
    df = pd.DataFrame(rows)
    df["GSE151066_Baseline_fdr"] = bh_fdr(df["GSE151066_Baseline_p"])
    df["GSE330697_Acute_fdr"] = bh_fdr(df["GSE330697_Acute_p"])
    df.to_csv(out / "108EvG_exercise_response_dynamics.csv", index=False)
    s = {"study_id": "108EvG", "results": df.to_dict("records")}
    save_json(s, out / "108EvG_summary.json")
    print("  108EvG done.")
    return s


def run_108EvH(expr175m, meta175m, expr175a, meta175a, expr117, meta117, expr126, meta126):
    out = RES / "studies/108EvH_nad_compensation"
    out.mkdir(parents=True, exist_ok=True)
    yng117 = meta117.index[meta117["group"] == "Young (baseline)"]
    hold117 = meta117.index[meta117["group"] == "Healthy older (baseline)"]
    frail117 = meta117.index[meta117["group"] == "Frail (baseline)"]
    sub_age117 = list(yng117) + list(hold117)
    is_old117 = np.array([0.0]*len(yng117) + [1.0]*len(hold117))
    z_ox117, _ = score_module_z(expr117, MODULES_CORE["A16_OXPHOS"], ref_cols=yng117)

    z_ox175m, _ = score_module_z(expr175m, MODULES_CORE["A16_OXPHOS"])
    is_old175m = (meta175m["age_group"] == "Old").astype(float).values
    z_ox175a, _ = score_module_z(expr175a, MODULES_CORE["A16_OXPHOS"])
    is_old175a = (meta175a["age_group"] == "Old").astype(float).values

    subjs126 = sorted(meta126["subject"].unique())
    pre126 = [meta126.index[(meta126["subject"] == s) & (meta126["timepoint"] == "Pre")][0] for s in subjs126]
    post126 = [meta126.index[(meta126["subject"] == s) & (meta126["timepoint"] == "Post")][0] for s in subjs126]

    rows = []
    for subname, genes in NAD_SUBMODULES.items():
        z117, f117 = score_module_z(expr117, genes, ref_cols=yng117)
        g_age = hedges_g(z117.loc[hold117], z117.loc[yng117])
        g_frail = hedges_g(z117.loc[frail117], z117.loc[hold117])
        adj117 = ols_fit(np.column_stack([np.ones(len(sub_age117)), is_old117, z_ox117.loc[sub_age117].values]), z117.loc[sub_age117].values, target_col=1)

        z175m, _ = score_module_z(expr175m, genes)
        adj175m = ols_fit(np.column_stack([np.ones(len(meta175m)), is_old175m, z_ox175m.values]), z175m.values, target_col=1)
        z175a, _ = score_module_z(expr175a, genes)
        adj175a = ols_fit(np.column_stack([np.ones(len(meta175a)), is_old175a, z_ox175a.values]), z175a.values, target_col=1)

        z126, _ = score_module_z(expr126, genes, ref_cols=pre126)
        d126 = paired_dz(z126.loc[post126].values, z126.loc[pre126].values)
        rows.append({
            "submodule": subname, "n_genes": len(f117),
            "GSE117525_Age_g": g_age["g"], "GSE117525_Age_p": g_age["p"],
            "GSE117525_Age_OXPHOSadj_beta": adj117["beta"], "GSE117525_Age_OXPHOSadj_p": adj117["p"],
            "GSE117525_Frail_g": g_frail["g"], "GSE117525_Frail_p": g_frail["p"],
            "GSE175495_Muscle_OXPHOSadj_beta": adj175m["beta"], "GSE175495_Muscle_OXPHOSadj_p": adj175m["p"],
            "GSE175495_Adipose_OXPHOSadj_beta": adj175a["beta"], "GSE175495_Adipose_OXPHOSadj_p": adj175a["p"],
            "GSE126865_BedRest_dz": d126["dz"],
        })
    df = pd.DataFrame(rows)
    df["GSE117525_Age_OXPHOSadj_fdr"] = bh_fdr(df["GSE117525_Age_OXPHOSadj_p"])
    df.to_csv(out / "108EvH_nad_submodules_oxphos_adjusted.csv", index=False)
    s = {
        "study_id": "108EvH",
        "mechanistic_ceiling": "Transcriptional NAD-related regulation only; bot_MISS[MATCHED_METABOLOMICS_NOT_AVAILABLE] in these RNA-seq cohorts.",
        "results": df.to_dict("records"),
    }
    save_json(s, out / "108EvH_summary.json")
    print("  108EvH done.")
    return s


def run_108EvR(expr117, meta117, expr165, meta165, expr126, meta126, expr175m, meta175m):
    out = RES / "studies/108EvR_proteostasis_redistribution"
    out.mkdir(parents=True, exist_ok=True)
    yng117 = meta117.index[meta117["group"] == "Young (baseline)"]
    hold117 = meta117.index[meta117["group"] == "Healthy older (baseline)"]
    frail117 = meta117.index[meta117["group"] == "Frail (baseline)"]
    pre_m = meta117[meta117["group"].str.contains("baseline", case=False) & ~meta117["group"].str.contains("Young", case=False)]
    post_m = meta117[meta117["group"].str.contains("after training", case=False)]
    ps117 = sorted(set(pre_m["subject"]) & set(post_m["subject"]))
    pre117 = [pre_m.index[pre_m["subject"] == s][0] for s in ps117]
    post117 = [post_m.index[post_m["subject"] == s][0] for s in ps117]

    tr165 = meta165.index[meta165["group"] == "Lifelong_Trained"]
    sed165 = meta165.index[meta165["group"] == "Sedentary"]

    subjs126 = sorted(meta126["subject"].unique())
    pre126 = [meta126.index[(meta126["subject"] == s) & (meta126["timepoint"] == "Pre")][0] for s in subjs126]
    post126 = [meta126.index[(meta126["subject"] == s) & (meta126["timepoint"] == "Post")][0] for s in subjs126]

    rows = []
    for pname, genes in PROTEOSTASIS_10.items():
        z117, f117 = score_module_z(expr117, genes, ref_cols=yng117)
        g_age = hedges_g(z117.loc[hold117], z117.loc[yng117])
        tost_age = tost_equivalence(g_age["g"], g_age["se"], bound=0.5)
        g_frail = hedges_g(z117.loc[frail117], z117.loc[hold117])
        d_tr = paired_dz(z117.loc[post117].values, z117.loc[pre117].values)
        z165, _ = score_module_z(expr165, genes, ref_cols=sed165)
        g_life = hedges_g(z165.loc[tr165], z165.loc[sed165])
        z126, _ = score_module_z(expr126, genes, ref_cols=pre126)
        d_bed = paired_dz(z126.loc[post126].values, z126.loc[pre126].values)
        z175, _ = score_module_z(expr175m, genes)
        g_act = hedges_g(z175.loc[meta175m.index[meta175m["age_group"] == "Old"]], z175.loc[meta175m.index[meta175m["age_group"] == "Young"]])
        rows.append({
            "module": pname, "n_genes": len(f117),
            "GSE117525_Age_g": g_age["g"], "GSE117525_Age_p": g_age["p"],
            "TOST_equiv_0.5_p": tost_age["tost_p"], "TOST_equivalent": tost_age["equivalent"],
            "GSE117525_Frail_g": g_frail["g"], "GSE117525_Frail_p": g_frail["p"],
            "GSE117525_Train6mo_dz": d_tr["dz"], "GSE117525_Train6mo_p": d_tr["p"],
            "GSE165630_LifelongTrain_g": g_life["g"], "GSE165630_LifelongTrain_p": g_life["p"],
            "GSE126865_BedRest_dz": d_bed["dz"],
            "GSE175495_ActiveAge_g": g_act["g"], "GSE175495_ActiveAge_p": g_act["p"],
        })
    df = pd.DataFrame(rows)
    for col in ("GSE117525_Age_p", "GSE117525_Frail_p", "GSE117525_Train6mo_p", "GSE165630_LifelongTrain_p"):
        df[col.replace("_p", "_fdr")] = bh_fdr(df[col])
    df.to_csv(out / "108EvR_proteostasis_10modules.csv", index=False)
    s = {"study_id": "108EvR", "results": df.to_dict("records")}
    save_json(s, out / "108EvR_summary.json")
    print("  108EvR done.")
    return s


def main() -> None:
    print("=== Suite 108Ev Phase 1: Loading Bulk Muscle Cohorts ===")
    entrez_map, ensg_map = load_ncbi_gene_maps()
    gpl96_map = load_gpl96_map()
    print(f"  Maps loaded: Entrez={len(entrez_map)}, ENSG={len(ensg_map)}, GPL96={len(gpl96_map)}")

    expr117, meta117 = load_gse117525(entrez_map)
    expr1428, meta1428 = load_gse1428(gpl96_map)
    expr175m, meta175m, expr175a, meta175a = load_gse175495()
    expr174, meta174 = load_gse174106()
    expr126, meta126 = load_gse126865()
    expr151, meta151 = load_gse151066()
    expr165, meta165 = load_gse165630()
    expr167, meta167 = load_gse167186_bulk()
    expr330, meta330 = load_gse330697(ensg_map)
    print(f"  Shapes: GSE117525={expr117.shape}, GSE1428={expr1428.shape}, GSE175495m={expr175m.shape}, GSE174106={expr174.shape}, GSE126865={expr126.shape}, GSE151066={expr151.shape}, GSE165630={expr165.shape}, GSE167186={expr167.shape}, GSE330697={expr330.shape}")

    sA = run_108EvA(expr117, meta117, expr1428, meta1428, expr175m, meta175m)
    sD = run_108EvD(expr117, meta117, expr167, meta167)
    sE = run_108EvE(expr174, meta174)
    sF = run_108EvF(expr126, meta126, expr117, meta117, expr1428, meta1428)
    sG = run_108EvG(expr151, meta151, expr330, meta330)
    sH = run_108EvH(expr175m, meta175m, expr175a, meta175a, expr117, meta117, expr126, meta126)
    sR = run_108EvR(expr117, meta117, expr165, meta165, expr126, meta126, expr175m, meta175m)

    save_json({"108EvA": sA, "108EvD": sD, "108EvE": sE, "108EvF": sF, "108EvG": sG, "108EvH": sH, "108EvR": sR}, RES / "phase1_summary.json")
    print("=== Phase 1 (7/20 studies) COMPLETE ===")


if __name__ == "__main__":
    main()
