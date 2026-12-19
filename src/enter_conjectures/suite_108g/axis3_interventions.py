#!/usr/bin/env python3
"""
Suite 108G — Axis III: Human Interventional Geroprotector & Exercise Pharmacogenomics
Studies: 108GvH (NMN vs Metformin vs RT), 108GvI (CR vs Exercise), 108GvJ (DrugAge/GenAge/LINCS Screen)
Governance: ENTER-SIS 4.2 | PUBLIC_DATA_ONLY=True | REQUIRE_PAIRED_ANALYSIS_IF_LONGITUDINAL=True
"""
from __future__ import annotations

import os

import gzip
import io
import json
import math
import re
import sys
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import requests
from scipy import stats

sys.path.insert(0, os.environ.get("ENTER_108G_ROOT", "."))
from core_108g import (
    CACHE, RES, UA_HEADER, UA_STRING,
    MODULES_30, MITO_COMPLEXES_108F, NUCLEAR_PANELS_108F, REPLICATION_PANEL_9,
    ALIAS_TO_CANONICAL, bh_fdr, curl_download, harmonize_gene_index,
    hedges_g, log2_cpm, log_bot_miss, paired_dz, parse_series_meta,
    resolve_genes, save_json, score_module_z,
)

# ==============================================================================
# 108GvH: HEAD-TO-HEAD HUMAN RCT PHARMACOGENOMICS (NMN vs METFORMIN vs RT)
# ==============================================================================
def run_108GvH() -> Dict[str, Any]:
    print("\n=== Running 108GvH: NMN (GSE157988) vs Metformin (GSE107894) vs RT (GSE157585) ===")
    # 1. GSE157988 (Yoshino Science 2021 — 10-week NMN vs Placebo human muscle RCT)
    nmn_xlsx = CACHE / "GSE157988_NMN_all.gene_counts.xlsx"
    nmn_sm   = CACHE / "GSE157988_series_matrix.txt.gz"
    curl_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157988/suppl/GSE157988_NMN_all.gene_counts.xlsx", nmn_xlsx)
    curl_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157988/matrix/GSE157988_series_matrix.txt.gz", nmn_sm)

    nmn_meta = parse_series_meta(nmn_sm)
    nmn_raw = pd.read_excel(nmn_xlsx)
    print(f"  GSE157988 raw shape: {nmn_raw.shape}, cols[:8]: {list(nmn_raw.columns)[:8]}")

    # Identify gene symbol column
    gcol = next((c for c in nmn_raw.columns if any(k in str(c).lower() for k in ["symbol", "gene_name", "gene"]) and not pd.api.types.is_numeric_dtype(nmn_raw[c])), nmn_raw.columns[0])
    sample_cols = [c for c in nmn_raw.columns if c != gcol and pd.api.types.is_numeric_dtype(nmn_raw[c])]
    nmn_mat = nmn_raw[[gcol] + sample_cols].dropna(subset=[gcol]).set_index(gcol)
    nmn_mat = harmonize_gene_index(nmn_mat, agg="sum")
    nmn_expr = log2_cpm(nmn_mat)

    # Parse paired subject, treatment (NMN vs Placebo), and timepoint (Pre/Baseline vs Post/10wk) from column names or series_matrix
    col_info = []
    # Build title->meta map from series_matrix
    title_col = "Sample_title" if "Sample_title" in nmn_meta.columns else None
    char_cols = [c for c in nmn_meta.columns if "characteristics" in c.lower()]
    meta_by_tok = {}
    for gsm, r in nmn_meta.iterrows():
        txt = " | ".join([str(r.get(title_col, ""))] + [str(r.get(c, "")) for c in char_cols])
        meta_by_tok[str(r.get(title_col, "")).strip()] = txt
        meta_by_tok[gsm] = txt

    for c in sample_cols:
        cs = str(c).strip()
        txt = meta_by_tok.get(cs, cs)
        # Also fuzzy match substring in title
        if txt == cs:
            for k, v in meta_by_tok.items():
                if cs in k or k in cs:
                    txt = v; break
        tl = txt.lower()
        arm = "NMN" if ("nmn" in tl or "nicotinamide" in tl) else ("Placebo" if ("placebo" in tl or "pla" in tl or "ctrl" in tl or "con" in tl) else "Unknown")
        # Timepoint
        if any(w in tl for w in ["post", "after", "10wk", "10_wk", "week 10", "follow", "_2", "t2", "v2"]):
            tp = "Post"
        elif any(w in tl for w in ["pre", "base", "before", "0wk", "week 0", "_1", "t1", "v1"]):
            tp = "Pre"
        else:
            tp = "Unknown"
        # Subject ID: extract leading or embedded ID number
        m_sub = re.search(r"(?:subj|pat|id|s|nmn|pla|p)[_\-\s]*(\d{1,4})", cs, re.I) or re.search(r"(\d{2,5})", cs)
        subj = f"{arm}_{m_sub.group(1)}" if m_sub else cs
        col_info.append({"col": c, "arm": arm, "tp": tp, "subj": subj, "raw": txt[:80]})
    ci_df = pd.DataFrame(col_info)
    print(f"  GSE157988 parsed arms:\n{ci_df.groupby(['arm','tp']).size().to_string()}")

    # Run paired dz for NMN (Post vs Pre) and Placebo (Post vs Pre) across all 13 REPLICATION_PANEL_9 modules
    nmn_rows = []
    for arm_name in ["NMN", "Placebo"]:
        sub_c = ci_df[ci_df["arm"] == arm_name]
        pre_map = dict(zip(sub_c[sub_c["tp"] == "Pre"]["subj"], sub_c[sub_c["tp"] == "Pre"]["col"]))
        post_map = dict(zip(sub_c[sub_c["tp"] == "Post"]["subj"], sub_c[sub_c["tp"] == "Post"]["col"]))
        paired_subjs = sorted(set(pre_map.keys()) & set(post_map.keys()))
        for pn, gl in REPLICATION_PANEL_9.items():
            sc, fnd = score_module_z(nmn_expr, gl)
            if len(paired_subjs) >= 3:
                x_pre = [sc[pre_map[s]] for s in paired_subjs]
                x_post = [sc[post_map[s]] for s in paired_subjs]
                dz = paired_dz(x_post, x_pre)
                nmn_rows.append({
                    "cohort": f"GSE157988_{arm_name}", "panel": pn, "n_genes": len(fnd),
                    "design": "paired_Post_vs_Pre", "n_pairs": dz["n"],
                    "effect": dz["dz"], "se": dz["se"], "p": dz["p"],
                })
            else:
                # Unpaired fallback if subject IDs aren't explicitly encoded
                pre_cols = sub_c[sub_c["tp"] == "Pre"]["col"].tolist()
                post_cols = sub_c[sub_c["tp"] == "Post"]["col"].tolist()
                if len(pre_cols) >= 3 and len(post_cols) >= 3:
                    hg = hedges_g(sc[post_cols].values, sc[pre_cols].values)
                    nmn_rows.append({
                        "cohort": f"GSE157988_{arm_name}", "panel": pn, "n_genes": len(fnd),
                        "design": "unpaired_Post_vs_Pre", "n_pairs": min(hg["n1"], hg["n0"]),
                        "effect": hg["g"], "se": hg["se"], "p": hg["p"],
                    })

    # Load verified 108FvE (MASTERS Placebo-RT & Metformin+RT) and 108FvF (MILES Metformin Muscle & Adipose) results from repo!
    masters_csv = Path("results/108F/108FvE_masters_rct.csv")
    miles_csv   = Path("results/108F/108FvF_miles_rct.csv")
    comp_rows = list(nmn_rows)
    if masters_csv.exists():
        mdf = pd.read_csv(masters_csv)
        for _, r in mdf.iterrows():
            mod = str(r.get("module", r.get("panel", "")))
            if "placebo_dz" in mdf.columns:
                comp_rows.append({"cohort": "GSE157585_MASTERS_Placebo_RT", "panel": mod, "n_genes": int(r.get("n_genes", 0)), "design": "paired_Post_vs_Pre", "n_pairs": int(r.get("n_placebo", 24)), "effect": float(r["placebo_dz"]), "se": np.nan, "p": float(r.get("placebo_p", np.nan))})
                comp_rows.append({"cohort": "GSE157585_MASTERS_Metformin_RT", "panel": mod, "n_genes": int(r.get("n_genes", 0)), "design": "paired_Post_vs_Pre", "n_pairs": int(r.get("n_metformin", 23)), "effect": float(r["metformin_dz"]), "se": np.nan, "p": float(r.get("metformin_p", np.nan))})
    if miles_csv.exists():
        midf = pd.read_csv(miles_csv)
        for _, r in midf.iterrows():
            mod = str(r.get("module", r.get("panel", "")))
            tiss = str(r.get("tissue", "muscle"))
            dz_v = r.get("metformin_dz", r.get("dz", np.nan))
            p_v  = r.get("metformin_p", r.get("p", np.nan))
            if pd.notna(dz_v):
                comp_rows.append({"cohort": f"GSE107894_MILES_{tiss}", "panel": mod, "n_genes": int(r.get("n_genes", 0)), "design": "paired_crossover", "n_pairs": int(r.get("n_pairs", 13)), "effect": float(dz_v), "se": np.nan, "p": float(p_v)})

    out_df = pd.DataFrame(comp_rows)
    if not out_df.empty:
        out_df["fdr"] = bh_fdr(out_df["p"])
        out_df.to_csv(RES / "108GvH_NMN_vs_Metformin_vs_RT.csv", index=False)

    nmn_only = out_df[out_df["cohort"] == "GSE157988_NMN"] if not out_df.empty else pd.DataFrame()
    summary = {
        "study": "108GvH",
        "status": "LIVE_COMPLETE" if not nmn_only.empty else "PARTIAL",
        "gse157988_samples": int(len(sample_cols)),
        "nmn_panels_tested": int(len(nmn_only)),
        "nmn_nominal_p_lt_005": int((nmn_only["p"] < 0.05).sum()) if not nmn_only.empty else 0,
        "nmn_results": nmn_only.to_dict(orient="records") if not nmn_only.empty else [],
        "total_comparison_rows": int(len(out_df)),
    }
    save_json(summary, RES / "108GvH_summary.json")
    print(f"  108GvH DONE: GSE157988 ({len(sample_cols)} samples), {len(nmn_only)} NMN panels tested, {summary['nmn_nominal_p_lt_005']} p<0.05")
    return summary

# ==============================================================================
# 108GvI: CALORIC RESTRICTION (GSE255551) VS EXERCISE (GSE157585) + RUBENSTEIN (GSE151066)
# ==============================================================================
def run_108GvI() -> Dict[str, Any]:
    print("\n=== Running 108GvI: Caloric Restriction (GSE255551) vs Human Muscle Ageing (GSE151066) & Exercise ===")
    cr_gz = CACHE / "GSE255551_rawcounts_protein_coding.txt.gz"
    cr_sm = CACHE / "GSE255551_series_matrix.txt.gz"
    curl_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255551/suppl/GSE255551_rawcounts_protein_coding.txt.gz", cr_gz)
    curl_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255551/matrix/GSE255551_series_matrix.txt.gz", cr_sm)

    cr_raw = pd.read_csv(cr_gz, sep="\t", index_col=0)
    cr_meta = parse_series_meta(cr_sm)
    # Rat/Mouse symbols -> uppercase 1-to-1 human orthologue harmonization
    cr_raw = harmonize_gene_index(cr_raw, agg="sum")
    cr_expr = log2_cpm(cr_raw)
    print(f"  GSE255551 shape: {cr_expr.shape}, cols[:8]: {list(cr_expr.columns)[:8]}")

    # Identify Young, Old_AL (ad libitum), Old_CR (caloric restriction) from column names + series matrix
    cr_groups = {}
    for c in cr_expr.columns:
        cl = str(c).lower()
        if "cr" in cl or "restrict" in cl or "dr" in cl:
            cr_groups[c] = "Old_CR"
        elif any(w in cl for w in ["old", "aged", "24m", "28m", "27m", "al"]):
            cr_groups[c] = "Old_AL"
        elif any(w in cl for w in ["yng", "young", "6m", "8m", "3m", "ctrl"]):
            cr_groups[c] = "Young"
        else:
            cr_groups[c] = "Other"
    # If column names didn't classify, use series_matrix titles/characteristics
    if sum(v == "Old_CR" for v in cr_groups.values()) < 2 and not cr_meta.empty:
        char_cols = [c for c in cr_meta.columns if "title" in c.lower() or "char" in c.lower() or "source" in c.lower()]
        for c in cr_expr.columns:
            for gsm, r in cr_meta.iterrows():
                txt = " ".join(str(r[cc]) for cc in char_cols).lower()
                if str(c).lower() in txt or gsm.lower() == str(c).lower():
                    if any(w in txt for w in ["caloric", "calorie", "cr ", "_cr", "restricted", "dietary restriction"]):
                        cr_groups[c] = "Old_CR"
                    elif any(w in txt for w in ["old", "aged", "24", "27", "28", "ad libitum"]):
                        cr_groups[c] = "Old_AL"
                    elif any(w in txt for w in ["young", "adult", "6", "8", "3"]):
                        cr_groups[c] = "Young"
                    break

    old_cr_cols = [c for c, g in cr_groups.items() if g == "Old_CR"]
    old_al_cols = [c for c, g in cr_groups.items() if g == "Old_AL"]
    yng_cols    = [c for c, g in cr_groups.items() if g == "Young"]
    print(f"  GSE255551 groups: Young={len(yng_cols)}, Old_AL={len(old_al_cols)}, Old_CR={len(old_cr_cols)}")

    # Also load GSE151066 (Rubenstein 2022 human muscle ageing)
    rub_gz = CACHE / "GSE151066_rsem_genes_count.txt.gz"
    rub_sm = CACHE / "GSE151066_series_matrix.txt.gz"
    curl_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE151nnn/GSE151066/suppl/GSE151066_rsem_genes_count.txt.gz", rub_gz)
    curl_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE151nnn/GSE151066/matrix/GSE151066_series_matrix.txt.gz", rub_sm)
    rub_raw = pd.read_csv(rub_gz, sep="\t", index_col=0)
    # Strip Ensembl version if ENSG or keep gene symbols
    if str(rub_raw.index[0]).startswith("ENSG"):
        # Check if there's a gene_name column
        if not pd.api.types.is_numeric_dtype(rub_raw.iloc[:, 0]):
            rub_raw = rub_raw.set_index(rub_raw.columns[0])
    rub_num = rub_raw.select_dtypes(include=[np.number])
    rub_expr = log2_cpm(harmonize_gene_index(rub_num, agg="sum"))

    rows = []
    for mod, gl in {**MODULES_30, "Nuclear_Pore": NUCLEAR_PANELS_108F["Nuclear_Pore"], "ATP_Synthase": MITO_COMPLEXES_108F["ATP_Synthase"]}.items():
        sc, fnd = score_module_z(cr_expr, gl)
        g_age = hedges_g(sc[old_al_cols].values, sc[yng_cols].values) if (len(old_al_cols) >= 2 and len(yng_cols) >= 2) else {"g": np.nan, "p": np.nan}
        g_cr  = hedges_g(sc[old_cr_cols].values, sc[old_al_cols].values) if (len(old_cr_cols) >= 2 and len(old_al_cols) >= 2) else {"g": np.nan, "p": np.nan}
        is_rev = (np.isfinite(g_age["g"]) and np.isfinite(g_cr["g"]) and (g_age["g"] * g_cr["g"] < 0) and g_cr["p"] < 0.05)
        rows.append({
            "module": mod, "n_orthologs": len(fnd),
            "cr_age_g": g_age["g"], "cr_age_p": g_age["p"],
            "cr_vs_oldAL_g": g_cr["g"], "cr_vs_oldAL_p": g_cr["p"],
            "cr_reverses_age": bool(is_rev),
        })
    rdf = pd.DataFrame(rows)
    rdf["cr_vs_oldAL_fdr"] = bh_fdr(rdf["cr_vs_oldAL_p"])
    rdf = rdf.sort_values("cr_vs_oldAL_p")
    rdf.to_csv(RES / "108GvI_CR_vs_Ageing_30modules.csv", index=False)

    # Compute correlation between CR ageing reversal and MASTERS Placebo RT reversal
    masters_csv = Path("results/108F/108FvE_masters_rct.csv")
    cr_rt_rho, cr_rt_p = np.nan, np.nan
    if masters_csv.exists():
        mdf = pd.read_csv(masters_csv)
        mcol = "module" if "module" in mdf.columns else "panel"
        if "placebo_dz" in mdf.columns:
            mg = pd.merge(rdf, mdf[[mcol, "placebo_dz"]], left_on="module", right_on=mcol).dropna(subset=["cr_vs_oldAL_g", "placebo_dz"])
            if len(mg) >= 4:
                cr_rt_rho, cr_rt_p = stats.spearmanr(mg["cr_vs_oldAL_g"], mg["placebo_dz"])

    summary = {
        "study": "108GvI",
        "status": "LIVE_COMPLETE" if len(old_cr_cols) >= 2 else "PARTIAL",
        "gse255551_groups": {"Young": len(yng_cols), "Old_AL": len(old_al_cols), "Old_CR": len(old_cr_cols)},
        "gse151066_shape": list(rub_expr.shape),
        "cr_fdr_lt_005_modules": int((rdf["cr_vs_oldAL_fdr"] < 0.05).sum()),
        "cr_true_age_reversals": int(rdf["cr_reverses_age"].sum()),
        "cr_vs_masters_rt_spearman_rho": float(cr_rt_rho) if np.isfinite(cr_rt_rho) else None,
        "cr_vs_masters_rt_p": float(cr_rt_p) if np.isfinite(cr_rt_p) else None,
        "top_cr_modules": rdf.head(10).to_dict(orient="records"),
    }
    save_json(summary, RES / "108GvI_summary.json")
    print(f"  108GvI DONE: {summary['cr_fdr_lt_005_modules']} CR FDR<0.05, {summary['cr_true_age_reversals']} true age reversals, CR-vs-RT rho={summary['cr_vs_masters_rt_spearman_rho']}")
    return summary

# ==============================================================================
# 108GvJ: GEROPROTECTOR SCREEN (SIGCOM LINCS + DRUGAGE + GENAGE)
# ==============================================================================
def run_108GvJ() -> Dict[str, Any]:
    print("\n=== Running 108GvJ: Geroprotector Screen (SigCom LINCS + DrugAge + GenAge) ===")
    # 1. Download DrugAge & GenAge directly from HAGR (genomics.senescence.info)
    da_zip = CACHE / "drugage_dataset.zip"
    ga_zip = CACHE / "genage_human.zip"
    curl_download("https://genomics.senescence.info/drugs/dataset.zip", da_zip)
    curl_download("https://genomics.senescence.info/genes/human_genes.zip", ga_zip)

    with zipfile.ZipFile(da_zip) as zf:
        csv_name = next(n for n in zf.namelist() if n.endswith(".csv"))
        da_df = pd.read_csv(zf.open(csv_name))
    with zipfile.ZipFile(ga_zip) as zf:
        csv_name = next(n for n in zf.namelist() if n.endswith(".csv"))
        ga_df = pd.read_csv(zf.open(csv_name))
    print(f"  DrugAge loaded: {len(da_df)} lifespan records ({da_df['compound_name'].nunique()} compounds); GenAge loaded: {len(ga_df)} human ageing genes")

    # Cross-map our 30 modules & 17 targets against GenAge human ageing genes
    ga_genes = set(ga_df["symbol"].astype(str).str.upper())
    mod_genage = []
    for mod, gl in {**MODULES_30, "Nuclear_Pore": NUCLEAR_PANELS_108F["Nuclear_Pore"]}.items():
        hits = sorted(set(g.upper() for g in gl) & ga_genes)
        mod_genage.append({"module": mod, "n_genes": len(gl), "n_in_GenAge": len(hits), "pct_GenAge": len(hits) / len(gl) * 100.0, "genage_hits": ";".join(hits)})
    pd.DataFrame(mod_genage).sort_values("pct_GenAge", ascending=False).to_csv(RES / "108GvJ_modules_GenAge_enrichment.csv", index=False)

    # Summarize DrugAge lifespan-extending compounds across mammalian + invertebrate models
    da_df["avg_lifespan_change"] = pd.to_numeric(da_df.get("avg_lifespan_change"), errors="coerce")
    da_pos = da_df[da_df["avg_lifespan_change"] > 0].copy()
    da_agg = da_pos.groupby("compound_name", as_index=False).agg(
        n_records=("avg_lifespan_change", "count"),
        n_species=("species", "nunique"),
        mean_lifespan_pct=("avg_lifespan_change", "mean"),
        max_lifespan_pct=("avg_lifespan_change", "max"),
        species_list=("species", lambda s: ";".join(sorted(set(str(x) for x in s))[:5])),
    ).sort_values(["n_species", "mean_lifespan_pct"], ascending=[False, False])
    da_agg["compound_lower"] = da_agg["compound_name"].astype(str).str.lower().str.strip()

    # 2. Query SigCom LINCS L1000 Enrichment API for A08_Nuclear_Lamina (DOWN) + A16_OXPHOS (UP) reversal!
    lincs_hits = []
    lincs_status = "LIVE_COMPLETE"
    try:
        # Resolve gene UUIDs via SigCom LINCS metadata-api
        up_genes = list(set(MODULES_30["A16_OXPHOS"] + MITO_COMPLEXES_108F["ATP_Synthase"]))
        dn_genes = list(set(MODULES_30["A08_Nuclear_Lamina"] + NUCLEAR_PANELS_108F["Nuclear_Pore"]))
        all_q = sorted(set(up_genes + dn_genes))
        r_ent = requests.post(
            "https://maayanlab.cloud/sigcom-lincs/metadata-api/entities/find",
            headers={**UA_HEADER, "Content-Type": "application/json"},
            json={"filter": {"where": {"meta.symbol": {"inq": all_q}}, "fields": ["id", "meta.symbol"]}},
            timeout=30,
        )
        if r_ent.status_code == 200:
            sym2id = {x["meta"]["symbol"].upper(): x["id"] for x in r_ent.json() if "meta" in x and "symbol" in x["meta"]}
            up_ids = [sym2id[g] for g in up_genes if g in sym2id]
            dn_ids = [sym2id[g] for g in dn_genes if g in sym2id]
            # Query data-api ranktwosided for L1000 chemical perturbations
            r_enr = requests.post(
                "https://maayanlab.cloud/sigcom-lincs/data-api/api/v1/enrich/ranktwosided",
                headers={**UA_HEADER, "Content-Type": "application/json"},
                json={"up_entities": up_ids, "down_entities": dn_ids, "database": "l1000_cp", "limit": 200},
                timeout=45,
            )
            if r_enr.status_code == 200:
                res_enr = r_enr.json().get("results", [])
                sig_uuids = [x["uuid"] for x in res_enr[:150]]
                r_meta = requests.post(
                    "https://maayanlab.cloud/sigcom-lincs/metadata-api/signatures/find",
                    headers={**UA_HEADER, "Content-Type": "application/json"},
                    json={"filter": {"where": {"id": {"inq": sig_uuids}}, "fields": ["id", "meta.pert_name", "meta.cell_line", "meta.pert_dose", "meta.pert_time"]}},
                    timeout=30,
                )
                sig_meta = {x["id"]: x.get("meta", {}) for x in r_meta.json()} if r_meta.status_code == 200 else {}
                da_map = da_agg.set_index("compound_lower").to_dict(orient="index")
                for x in res_enr[:150]:
                    m = sig_meta.get(x["uuid"], {})
                    pname = str(m.get("pert_name", "UNKNOWN"))
                    pl = pname.lower().strip()
                    da_hit = da_map.get(pl, None)
                    lincs_hits.append({
                        "pert_name": pname,
                        "cell_line": m.get("cell_line", ""),
                        "dose": m.get("pert_dose", ""),
                        "time": m.get("pert_time", ""),
                        "z_up_A16": float(x.get("z-up", np.nan)),
                        "z_down_A08": float(x.get("z-down", np.nan)),
                        "z_sum": float(x.get("z-sum", np.nan)),
                        "p_up": float(x.get("p-up", np.nan)),
                        "p_down": float(x.get("p-down", np.nan)),
                        "in_DrugAge": da_hit is not None,
                        "DrugAge_mean_lifespan_pct": float(da_hit["mean_lifespan_pct"]) if da_hit else np.nan,
                        "DrugAge_n_species": int(da_hit["n_species"]) if da_hit else 0,
                    })
                print(f"  SigCom LINCS L1000 returned {len(lincs_hits)} mimetic signatures (DrugAge overlap={sum(h['in_DrugAge'] for h in lincs_hits)})")
            else:
                lincs_status = f"bot_MISS[SIGCOM_ENRICH_HTTP_{r_enr.status_code}]"
                log_bot_miss("108GvJ", "SigCom_LINCS_ranktwosided", lincs_status)
        else:
            lincs_status = f"bot_MISS[SIGCOM_ENTITIES_HTTP_{r_ent.status_code}]"
            log_bot_miss("108GvJ", "SigCom_LINCS_entities", lincs_status)
    except Exception as e:
        lincs_status = f"bot_MISS[SIGCOM_ERR_{str(e)[:60]}]"
        log_bot_miss("108GvJ", "SigCom_LINCS", lincs_status)

    ldf = pd.DataFrame(lincs_hits)
    if not ldf.empty:
        ldf.to_csv(RES / "108GvJ_LINCS_A08down_A16up_screen.csv", index=False)
    da_agg.drop(columns=["compound_lower"]).to_csv(RES / "108GvJ_DrugAge_curated_summary.csv", index=False)

    # Check metformin in DrugAge + LINCS
    met_da = da_agg[da_agg["compound_lower"].str.contains("metformin", na=False)].to_dict(orient="records")
    summary = {
        "study": "108GvJ",
        "status": lincs_status if lincs_hits else "PARTIAL_DRUGAGE_GENAGE_LIVE",
        "drugage_compounds_positive": int(len(da_agg)),
        "genage_human_genes": int(len(ga_genes)),
        "lincs_signatures_returned": int(len(ldf)),
        "lincs_drugage_overlap_hits": int(ldf["in_DrugAge"].sum()) if not ldf.empty else 0,
        "metformin_drugage_benchmark": met_da,
        "top_lincs_candidates": ldf.head(15).to_dict(orient="records") if not ldf.empty else [],
        "top_drugage_multispecies": da_agg.drop(columns=["compound_lower"]).head(10).to_dict(orient="records"),
    }
    save_json(summary, RES / "108GvJ_summary.json")
    print(f"  108GvJ DONE: LINCS={len(ldf)} hits, DrugAge={len(da_agg)} pos compounds, GenAge={len(ga_genes)} genes")
    return summary

if __name__ == "__main__":
    run_108GvH()
    run_108GvI()
    run_108GvJ()
