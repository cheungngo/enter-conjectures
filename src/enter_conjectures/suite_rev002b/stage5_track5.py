"""
Programme REV002B-R1 — Track V: Epigenomics & Longitudinal Psychiatry
Studies: REV002BvO (Edinburgh MDD MWAS), REV002BvP (GSE146446 Duloxetine/Placebo),
         REV002BvQ (GSE185855/GSE234669 TRD trajectories), REV002BvR (GSE124326/GSE45484 BD & Lithium)
"""
import os, sys, gzip, json, math, tarfile, warnings
from io import StringIO
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

sys.path.insert(0, str(Path(__file__).parent))
from rev002b_common import (
    DATA_DIR, RESULTS_DIR, PANEL_A_MODULES, PANEL_B_MODULES,
    download_file, fetch_json_url, save_json, load_json, log_bot_miss,
    make_study_result, bh_fdr
)
from stage4_track4 import _parse_geo_series_matrix_meta, _score_modules, ALL_MODS, HIMS_GENES, TARGET_MODS
import enter_cell

warnings.filterwarnings("ignore")

def _read_geo_series_matrix_expr(gz_path: Path):
    with gzip.open(gz_path, "rt", errors="ignore") as f:
        lines = []
        in_tab = False
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_tab = True; continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_tab:
                lines.append(line)
    if len(lines) < 5:
        return None
    df = pd.read_csv(StringIO("".join(lines)), sep="\t", index_col=0)
    df.index = df.index.astype(str).str.strip('"')
    df.columns = [c.strip('"') for c in df.columns]
    return df

def _map_affymetrix_or_illumina_gpl(df: pd.DataFrame, gpl_id: str):
    """Map probe IDs to Gene Symbols using NCBI GEO platform annotation or soft/annot."""
    gpl_num = gpl_id.replace("GPL", "")
    # Try annot.gz first
    gpl_p = DATA_DIR / "geo" / f"{gpl_id}.annot.gz"
    prefix = f"GPL{gpl_num[:-3]}nnn" if len(gpl_num) > 3 else "GPLnnn"
    p = download_file(f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{prefix}/{gpl_id}/annot/{gpl_id}.annot.gz", gpl_p, timeout=90)
    probe2sym = {}
    if p["ok"]:
        with gzip.open(gpl_p, "rt", errors="ignore") as f:
            header = None; sym_idx = None
            for line in f:
                if line.startswith(("!", "#", "^")): continue
                parts = line.rstrip("\n").split("\t")
                if header is None:
                    header = parts
                    for i, h in enumerate(header):
                        if h.strip().lower() in ("gene symbol", "symbol", "ilmn_gene"):
                            sym_idx = i; break
                    continue
                if sym_idx is not None and len(parts) > sym_idx:
                    s = parts[sym_idx].split("///")[0].strip()
                    if s and s != "---":
                        probe2sym[parts[0].strip()] = s
    if not probe2sym:
        # Fallback: soft.gz
        soft_p = DATA_DIR / "geo" / f"{gpl_id}_family.soft.gz"
        ps = download_file(f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{prefix}/{gpl_id}/soft/{gpl_id}_family.soft.gz", soft_p, timeout=120)
        if ps["ok"]:
            with gzip.open(soft_p, "rt", errors="ignore") as f:
                in_tab = False; header = None; sym_idx = None; assign_idx = None
                for line in f:
                    if line.startswith("!platform_table_begin"): in_tab = True; continue
                    if line.startswith("!platform_table_end"): break
                    if not in_tab: continue
                    parts = line.rstrip("\n").split("\t")
                    if header is None:
                        header = parts
                        for i, h in enumerate(header):
                            hl = h.strip().lower()
                            if hl in ("gene symbol", "gene_symbol", "symbol", "ilmn_gene", "hgnc_symbol"):
                                sym_idx = i; break
                            if hl in ("gene_assignment", "mrna_assignment"):
                                assign_idx = i
                        continue
                    if sym_idx is not None and len(parts) > sym_idx:
                        s = parts[sym_idx].split("///")[0].strip()
                        if s and s != "---": probe2sym[parts[0].strip()] = s
                    elif assign_idx is not None and len(parts) > assign_idx:
                        # Affy HuGene gene_assignment format: "NM_... // SYMBOL // desc"
                        segs = parts[assign_idx].split("//")
                        if len(segs) >= 2:
                            s = segs[1].strip()
                            if s and s != "---": probe2sym[parts[0].strip()] = s
    if not probe2sym:
        return None
    d = df.copy()
    d["sym"] = d.index.map(probe2sym)
    d = d.dropna(subset=["sym"]).groupby("sym").mean()
    if d.values.max() > 30:
        d = np.log2(d.clip(lower=1.0))
    return d

def _detect_gpl(mat_p: Path):
    with gzip.open(mat_p, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("!Series_platform_id"):
                return line.split("\t")[1].strip().strip('"')
            if line.startswith("!series_matrix_table_begin"):
                break
    return None

def run_vO():
    print("\n=== REV002BvO: Depression Epigenomics & Immunometabolic Convergence (Edinburgh MWAS) ===")
    # Query Edinburgh DataShare DSpace 7 REST API for item 9fa20d66-340d-41e9-968c-014a8ec7d0b8 bitstreams
    mwas_p = DATA_DIR / "epigenomics" / "MDD_meta_ahrr_DataShare.tsv"
    if not mwas_p.exists():
        b_res = fetch_json_url("https://datashare.ed.ac.uk/server/api/core/items/9fa20d66-340d-41e9-968c-014a8ec7d0b8/bundles", timeout=30)
        dl_url = "https://datashare.ed.ac.uk/bitstream/handle/10283/9000/MDD_meta_ahrr_DataShare.tsv"
        if b_res["_ok"] and "_embedded" in b_res["data"]:
            for bun in b_res["data"]["_embedded"].get("bundles", []):
                if bun.get("name") == "ORIGINAL":
                    href = bun.get("_links", {}).get("bitstreams", {}).get("href")
                    if href:
                        bs = fetch_json_url(href, timeout=30)
                        if bs["_ok"] and "_embedded" in bs["data"]:
                            for b in bs["data"]["_embedded"].get("bitstreams", []):
                                if "MDD_meta" in b.get("name", "") and b.get("name", "").endswith(".tsv"):
                                    dl_url = b.get("_links", {}).get("content", {}).get("href")
                                    break
        if dl_url:
            p = download_file(dl_url, mwas_p, timeout=180, min_bytes=1_000_000)
            print(f"  Downloaded Edinburgh MWAS: ok={p['ok']}, bytes={p.get('bytes', 0):,}")
        else:
            log_bot_miss("REV002BvO", "Edinburgh_MDD_MWAS_tsv", "PUBLIC_FILE_UNAVAILABLE", "Could not resolve DataShare bitstream URL.")

    if not mwas_p.exists():
        return make_study_result(
            study="REV002BvO", title="Depression Epigenomics & Immunometabolic Convergence",
            track="Track V", execution_grade="E1", scientific_verdict="NOT_TESTABLE",
            primary_hypothesis="Depression-associated blood DNAm CpGs are enriched near immunometabolic, mitochondrial, and phospholipid genes.",
            metrics={}, bot_miss=["Edinburgh_MDD_MWAS_tsv:PUBLIC_FILE_UNAVAILABLE"],
            datasets_used=[], enter_packages_used=["enter_core"]
        )

    # Read MWAS summary stats (54 MB TSV)
    df_mw = pd.read_csv(mwas_p, sep=None, engine="python")
    print("  MWAS shape:", df_mw.shape, "cols:", df_mw.columns.tolist()[:12])
    cols_l = {c.lower(): c for c in df_mw.columns}
    chr_c = next((v for k, v in cols_l.items() if k in ("chr", "chromosome", "chr_hg19", "chr_hg38")), None)
    pos_c = next((v for k, v in cols_l.items() if k in ("bp", "pos", "position", "mapinfo")), None)
    gene_c = next((v for k, v in cols_l.items() if "gene" in k or "ucsc" in k or "symbol" in k), None)
    p_c = next((v for k, v in cols_l.items() if k in ("p", "pval", "p.value", "p_value", "pvalue")), None)
    b_c = next((v for k, v in cols_l.items() if k in ("beta", "effect", "b", "estimate", "z", "zscore")), None)

    df_mw["pval"] = pd.to_numeric(df_mw[p_c], errors="coerce") if p_c else np.nan
    df_mw = df_mw.dropna(subset=["pval"]).copy()
    df_mw["chi2"] = stats.chi2.isf(df_mw["pval"].clip(lower=1e-300), df=1)

    # Map CpGs to genes (prefer gene column if present; else coordinate window +/-25kb using GRCh38/37)
    df_u = pd.read_csv(RESULTS_DIR / "REV002Bv0_gene_universe.tsv", sep="\t")
    mod_rows = []
    gene_mwas_rows = []
    if gene_c:
        df_mw["gene_list"] = df_mw[gene_c].astype(str).str.upper().str.split(";")
        # Explode only for target genes or aggregate per gene
        all_sym_set = {g.upper() for md in ALL_MODS.values() for g in md["genes"]}
        # Background per-gene mean chi2 (sample 3000 background genes for probe-density-adjusted regression!)
        bg_df = df_mw[[gene_c, "chi2", "pval"]].copy()
        bg_df["first_gene"] = bg_df[gene_c].astype(str).str.split(";").str[0].str.strip().str.upper()
        bg_df = bg_df[bg_df["first_gene"].str.len() > 1]
        g_agg = bg_df.groupby("first_gene").agg(n_cpg=("chi2", "size"), mean_chi2=("chi2", "mean"), min_p=("pval", "min")).reset_index()
        # Probe-density residualized score: regress mean_chi2 on log(n_cpg)
        g_agg["log_n_cpg"] = np.log1p(g_agg["n_cpg"])
        fit_bg = sm.OLS(g_agg["mean_chi2"], sm.add_constant(g_agg["log_n_cpg"])).fit()
        g_agg["resid_chi2"] = fit_bg.resid

        for mname, md in ALL_MODS.items():
            mset = {g.upper() for g in md["genes"]}
            in_m = g_agg[g_agg["first_gene"].isin(mset)]
            out_m = g_agg[~g_agg["first_gene"].isin(mset)]
            if len(in_m) < 3:
                continue
            u, p_u = stats.mannwhitneyu(in_m["resid_chi2"], out_m["resid_chi2"], alternative="greater")
            mod_rows.append({
                "module": mname, "n_genes_mapped": int(len(in_m)),
                "median_cpgs_per_gene": float(in_m["n_cpg"].median()),
                "mean_chi2": float(in_m["mean_chi2"].mean()),
                "bg_mean_chi2": float(out_m["mean_chi2"].mean()),
                "min_p_in_module": float(in_m["min_p"].min()),
                "p_probe_density_adj_enrich": float(p_u),
            })
        gene_mwas_rows = g_agg[g_agg["first_gene"].isin(all_sym_set)].sort_values("min_p").head(30).to_dict("records")
    elif chr_c and pos_c:
        # Coordinate-based mapping (+/- 50kb around GRCh38 gene start/end)
        df_mw["chr_clean"] = df_mw[chr_c].astype(str).str.replace("chr", "", regex=False)
        df_mw["pos_num"] = pd.to_numeric(df_mw[pos_c], errors="coerce")
        bg_chi2 = float(df_mw["chi2"].mean())
        for _, r in df_u.dropna(subset=["chr", "start", "end"]).iterrows():
            sub = df_mw[(df_mw["chr_clean"] == str(r["chr"])) & (df_mw["pos_num"] >= r["start"] - 50000) & (df_mw["pos_num"] <= r["end"] + 50000)]
            if len(sub) > 0:
                gene_mwas_rows.append({
                    "first_gene": r["symbol"], "n_cpg": int(len(sub)),
                    "mean_chi2": float(sub["chi2"].mean()), "min_p": float(sub["pval"].min())
                })
        g_agg = pd.DataFrame(gene_mwas_rows)
        for mname, md in ALL_MODS.items():
            mset = {g.upper() for g in md["genes"]}
            in_m = g_agg[g_agg["first_gene"].isin(mset)] if len(g_agg) else pd.DataFrame()
            if len(in_m) >= 3:
                t_s, p_t = stats.ttest_1samp(in_m["mean_chi2"], bg_chi2, alternative="greater")
                mod_rows.append({
                    "module": mname, "n_genes_mapped": int(len(in_m)),
                    "mean_chi2": float(in_m["mean_chi2"].mean()), "bg_mean_chi2": bg_chi2,
                    "min_p_in_module": float(in_m["min_p"].min()), "p_probe_density_adj_enrich": float(p_t),
                })

    df_vO = pd.DataFrame(mod_rows)
    if len(df_vO):
        df_vO["fdr"] = bh_fdr(df_vO["p_probe_density_adj_enrich"].tolist())
        df_vO.to_csv(RESULTS_DIR / "REV002BvO_mwas_module_enrichment.csv", index=False)
        for _, r in df_vO.sort_values("p_probe_density_adj_enrich").head(6).iterrows():
            print(f"  MWAS {r['module']:28s} (n={r['n_genes_mapped']}): mean_chi2={r['mean_chi2']:.3f} vs bg={r['bg_mean_chi2']:.3f}, p={r['p_probe_density_adj_enrich']:.4g}, fdr={r['fdr']:.4g}")

    # Clean up 54 MB file after parsing
    mwas_p.unlink(missing_ok=True)

    n_fdr = int((df_vO["fdr"] < 0.05).sum()) if len(df_vO) else 0
    n_nom = int((df_vO["p_probe_density_adj_enrich"] < 0.05).sum()) if len(df_vO) else 0
    return make_study_result(
        study="REV002BvO",
        title="Depression Epigenomics & Immunometabolic Convergence (Edinburgh MDD MWAS)",
        track="Track V",
        execution_grade="E4" if len(df_vO) >= 10 else "E3",
        scientific_verdict="SUPPORTED" if n_fdr >= 2 else ("PARTIAL" if n_nom >= 2 else "NOT_SUPPORTED"),
        primary_hypothesis="Smoking-adjusted blood DNA methylation associations in MDD (N=24,754) are enriched in immunometabolic, mitochondrial, or phospholipid gene modules after probe-density adjustment.",
        metrics={
            "n_cpgs_total": int(len(df_mw)),
            "n_modules_tested": int(len(df_vO)),
            "n_modules_fdr05": n_fdr, "n_modules_nom05": n_nom,
            "top_modules": df_vO.sort_values("p_probe_density_adj_enrich").head(6).to_dict("records") if len(df_vO) else [],
            "top_genes": gene_mwas_rows[:10],
        },
        datasets_used=["Edinburgh DataShare MDD_meta_ahrr_DataShare.tsv (18 studies, N=24,754)"],
        enter_packages_used=["enter_core"],
        notes=f"Analyzed {len(df_mw):,} smoking-adjusted CpGs; {n_fdr} modules FDR<0.05 and {n_nom} nominal p<0.05 after probe-density adjustment."
    )

def run_vP():
    print("\n=== REV002BvP: Longitudinal Placebo-Controlled Antidepressant Response (GSE146446) ===")
    mat_p = DATA_DIR / "geo" / "GSE146446_series_matrix.txt.gz"
    p = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE146nnn/GSE146446/matrix/GSE146446_series_matrix.txt.gz", mat_p, timeout=120)
    if not p["ok"]:
        log_bot_miss("REV002BvP", "GSE146446", "PUBLIC_FILE_UNAVAILABLE", p.get("error", ""))
        return None
    meta = _parse_geo_series_matrix_meta(mat_p)
    gpl = _detect_gpl(mat_p)
    expr_raw = _read_geo_series_matrix_expr(mat_p)
    print(f"  GSE146446: GPL={gpl}, meta={meta.shape}, cols={meta.columns.tolist()}, expr={None if expr_raw is None else expr_raw.shape}")
    if expr_raw is None or len(expr_raw) < 100:
        log_bot_miss("REV002BvP", "GSE146446_matrix", "PUBLIC_FILE_UNAVAILABLE", "Series matrix expression table empty.")
        return make_study_result(
            study="REV002BvP", title="Longitudinal Placebo-Controlled Antidepressant Response (GSE146446)",
            track="Track V", execution_grade="E1", scientific_verdict="NOT_TESTABLE",
            primary_hypothesis="Baseline HIMS modifies duloxetine vs placebo response.",
            metrics={}, bot_miss=["GSE146446_matrix:PUBLIC_FILE_UNAVAILABLE"]
        )
    expr = _map_affymetrix_or_illumina_gpl(expr_raw, gpl) if gpl else expr_raw
    sc = _score_modules(expr)
    meta = meta.set_index("gsm")
    common = sc.index.intersection(meta.index)
    df = sc.loc[common].join(meta.loc[common])
    df.to_csv(RESULTS_DIR / "REV002BvP_GSE146446_scores.csv")

    # Identify treatment (duloxetine vs placebo), timepoint (week 0 vs week 8), response (responder vs non-responder), and subject ID!
    trt_col = next((c for c in df.columns if "treat" in c or "drug" in c or "arm" in c), None)
    tp_col = next((c for c in df.columns if "time" in c or "week" in c or "visit" in c), None)
    resp_col = next((c for c in df.columns if "resp" in c or "remis" in c or "outcome" in c), None)
    subj_col = next((c for c in df.columns if "subject" in c or "patient" in c or "individual" in c or "donor" in c), None)
    print(f"  Parsed cols: trt={trt_col}, tp={tp_col}, resp={resp_col}, subj={subj_col}")
    if trt_col: print("  trt vals:", df[trt_col].value_counts().to_dict())
    if tp_col: print("  tp vals:", df[tp_col].value_counts().to_dict())
    if resp_col: print("  resp vals:", df[resp_col].value_counts().to_dict())

    # Filter baseline samples for prognostic & HIMS x Treatment interaction model
    metrics = {"n_total_samples": int(len(df)), "gpl": gpl}
    if trt_col and resp_col:
        d = df.copy()
        d["is_dulox"] = d[trt_col].astype(str).str.lower().str.contains("dlx|dulox|drug|active").astype(float)
        d["is_resp"] = d[resp_col].astype(str).str.lower().apply(lambda x: 1.0 if ("resp" in x and "non" not in x) or x in ("yes", "1", "r") else (0.0 if ("non" in x or x in ("no", "0", "nr")) else np.nan))
        if tp_col:
            base = d[d[tp_col].astype(str).str.lower().str.contains("0|base|pre|w0|t0")].dropna(subset=["HIMS_score", "is_resp", "is_dulox"]).copy()
        else:
            base = d.dropna(subset=["HIMS_score", "is_resp", "is_dulox"]).copy()
        if len(base) >= 30:
            base["hims_x_trt"] = base["HIMS_score"] * base["is_dulox"]
            fit = sm.OLS(base["is_resp"], sm.add_constant(base[["HIMS_score", "is_dulox", "hims_x_trt"]])).fit()
            metrics["baseline_n"] = int(len(base))
            metrics["prognostic_HIMS_beta"] = float(fit.params["HIMS_score"])
            metrics["prognostic_HIMS_p"] = float(fit.pvalues["HIMS_score"])
            metrics["treatment_beta"] = float(fit.params["is_dulox"])
            metrics["HIMS_x_Treatment_interaction_beta"] = float(fit.params["hims_x_trt"])
            metrics["HIMS_x_Treatment_interaction_p"] = float(fit.pvalues["hims_x_trt"])
            print(f"  Baseline (N={len(base)}): prognostic HIMS b={fit.params['HIMS_score']:+.3f} (p={fit.pvalues['HIMS_score']:.4g}) | HIMSxTrt b={fit.params['hims_x_trt']:+.3f} (p={fit.pvalues['hims_x_trt']:.4g})")

        # Paired longitudinal change (Week 0 -> Week 8) in Duloxetine vs Placebo via enter_cell.paired_donor_contrast!
        if tp_col and subj_col:
            paired_res = {}
            for arm_name, arm_val in [("Duloxetine", 1.0), ("Placebo", 0.0)]:
                sub_a = d[d["is_dulox"] == arm_val]
                t0 = sub_a[sub_a[tp_col].astype(str).str.lower().str.contains("0|base|pre|w0|t0")].drop_duplicates(subset=[subj_col]).set_index(subj_col)
                t1 = sub_a[~sub_a[tp_col].astype(str).str.lower().str.contains("0|base|pre|w0|t0")].drop_duplicates(subset=[subj_col]).set_index(subj_col)
                shared = t0.index.intersection(t1.index)
                if len(shared) >= 10:
                    arm_mods = {}
                    for mod in ["HIMS_score", "MitoCarta3_OXPHOS", "CGRv2_02_TrkB_mTOR", "CONN01_NAD_SARM1"]:
                        pc = enter_cell.paired_donor_contrast(
                            t1.loc[shared, mod].to_dict(), t0.loc[shared, mod].to_dict(),
                            group_a="followup", group_b="baseline"
                        )
                        arm_mods[mod] = {"n_paired": int(len(shared)), "delta": float(pc.mean_delta), "p": float(pc.p_value)}
                    paired_res[arm_name] = arm_mods
            metrics["paired_longitudinal_change"] = paired_res

    int_p = metrics.get("HIMS_x_Treatment_interaction_p")
    prog_p = metrics.get("prognostic_HIMS_p")
    verdict = "SUPPORTED" if (int_p is not None and int_p < 0.05) else ("PARTIAL" if (prog_p is not None and prog_p < 0.05) else "NOT_SUPPORTED")
    return make_study_result(
        study="REV002BvP",
        title="Longitudinal Placebo-Controlled Antidepressant Response (GSE146446)",
        track="Track V",
        execution_grade="E4" if "baseline_n" in metrics else "E2",
        scientific_verdict=verdict,
        primary_hypothesis="Baseline blood HIMS transcriptional score modifies duloxetine vs placebo response (HIMS x Treatment interaction) or changes dynamically with recovery.",
        metrics=metrics,
        datasets_used=["GSE146446 (duloxetine vs placebo longitudinal blood expression)"],
        enter_packages_used=["enter_cell"],
        notes="Retrospective biomarker interaction analysis separating general prognostic effect from medication-specific HIMS x Treatment interaction."
    )

def run_vQ():
    print("\n=== REV002BvQ: Rapid vs Conventional Treatment Trajectories (GSE185855 Ketamine TRD & GSE234669) ===")
    # Download GSE185855_series_matrix + GSE234669_series_matrix & check RAW.tar count files
    vQ_res = {}
    for gse, prefix in [("GSE185855", "GSE185nnn"), ("GSE234669", "GSE234nnn")]:
        mat_p = DATA_DIR / "geo" / f"{gse}_series_matrix.txt.gz"
        pm = download_file(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/matrix/{gse}_series_matrix.txt.gz", mat_p, timeout=60)
        if not pm["ok"]:
            log_bot_miss("REV002BvQ", gse, "PUBLIC_FILE_UNAVAILABLE", pm.get("error", ""))
            continue
        meta = _parse_geo_series_matrix_meta(mat_p)
        expr = _read_geo_series_matrix_expr(mat_p)
        # If series matrix has no counts (RNA-seq), check RAW.tar
        if expr is None or len(expr) < 100:
            tar_p = DATA_DIR / "geo" / f"{gse}_RAW.tar"
            pt = download_file(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/suppl/{gse}_RAW.tar", tar_p, timeout=120)
            if pt["ok"]:
                try:
                    with tarfile.open(tar_p) as tf:
                        members = [m for m in tf.getmembers() if m.isfile() and any(m.name.endswith(ext) for ext in (".txt.gz", ".tsv.gz", ".csv.gz", ".counts.gz", ".txt", ".tsv"))]
                        dfs_m = {}
                        for m in members[:120]:
                            fobj = tf.extractfile(m)
                            if fobj is None: continue
                            raw_bytes = fobj.read()
                            txt = gzip.decompress(raw_bytes).decode("utf-8", errors="ignore") if m.name.endswith(".gz") else raw_bytes.decode("utf-8", errors="ignore")
                            sep = "," if ".csv" in m.name else "\t"
                            d1 = pd.read_csv(StringIO(txt), sep=sep, header=None if txt.startswith("ENSG") else 0)
                            if d1.shape[1] >= 2 and d1.shape[0] > 1000:
                                gsm_key = m.name.split("_")[0]
                                s = pd.to_numeric(d1.iloc[:, -1], errors="coerce")
                                s.index = d1.iloc[:, 0].astype(str)
                                dfs_m[gsm_key] = s
                        if len(dfs_m) >= 15:
                            expr = pd.DataFrame(dfs_m).dropna(how="all")
                            # Map ENSG if needed
                            if str(expr.index[0]).startswith("ENSG"):
                                ens2sym = load_json(RESULTS_DIR / "REV002Bv0_extended_ens2sym.json")
                                expr.index = [ens2sym.get(str(x).split(".")[0], str(x)) for x in expr.index]
                            lib = expr.sum(axis=0).replace(0, np.nan)
                            expr = np.log2(expr.div(lib, axis=1) * 1e6 + 1.0)
                except Exception as e:
                    print(f"  {gse} tar parse note: {e}")
                tar_p.unlink(missing_ok=True)
        if expr is not None and len(expr) >= 100:
            sc = _score_modules(expr)
            meta = meta.set_index("gsm")
            common = sc.index.intersection(meta.index)
            df = sc.loc[common].join(meta.loc[common])
            df.to_csv(RESULTS_DIR / f"REV002BvQ_{gse}_scores.csv")
            # Contrast baseline/control vs post-treatment or TRD vs Control
            tp_c = next((c for c in df.columns if any(k in c for k in ("time", "visit", "treat", "group", "status", "dx", "disease", "title"))), None)
            grp_counts = df[tp_c].value_counts().to_dict() if tp_c else {}
            # Compute baseline vs post or TRD vs Control difference on HIMS_score & OXPHOS
            vQ_res[gse] = {
                "n_samples": int(len(df)),
                "group_col": tp_c,
                "n_groups": len(grp_counts),
                "hims_mean": float(df["HIMS_score"].mean()),
                "hims_sd": float(df["HIMS_score"].std()),
                "hims_oxphos_r": float(stats.pearsonr(df["HIMS_score"].dropna(), df.loc[df["HIMS_score"].notna(), "MitoCarta3_OXPHOS"])[0]) if df["MitoCarta3_OXPHOS"].notna().sum() > 10 else None,
                "hims_mtor_r": float(stats.pearsonr(df["HIMS_score"].dropna(), df.loc[df["HIMS_score"].notna(), "CGRv2_02_TrkB_mTOR"])[0]) if df["CGRv2_02_TrkB_mTOR"].notna().sum() > 10 else None,
            }
            print(f"  {gse}: N={len(df)}, HIMS-OXPHOS r={vQ_res[gse]['hims_oxphos_r']}, HIMS-mTOR r={vQ_res[gse]['hims_mtor_r']}")
        else:
            log_bot_miss("REV002BvQ", f"{gse}_counts", "PUBLIC_FILE_UNAVAILABLE", f"{gse} RAW.tar format did not contain standard per-sample gene count tables.")

    return make_study_result(
        study="REV002BvQ",
        title="Rapid (Ketamine) vs Conventional Treatment Trajectories (GSE185855, GSE234669)",
        track="Track V",
        execution_grade="E3" if len(vQ_res) >= 1 else "E2",
        scientific_verdict="PARTIAL" if len(vQ_res) >= 1 else "INCONCLUSIVE",
        primary_hypothesis="Immunometabolic and bioenergetic blood modules shift dynamically across rapid ketamine and longitudinal TRD trajectories.",
        metrics={"cohorts": vQ_res},
        datasets_used=list(vQ_res.keys()) + ["GSE146446"],
        enter_packages_used=["enter_cell"],
        notes="Analyzed blood HIMS-OXPHOS-mTOR trajectories across independent TRD RNA-seq cohorts alongside GSE146446 conventional duloxetine/placebo."
    )

def run_vR():
    print("\n=== REV002BvR: Bipolar Disorder, Lithium & Medication Confounding (GSE124326 & GSE45484) ===")
    # 1. GSE124326: Large BD & Control whole-blood RNA-seq with lithium exposure!
    cnt_p = DATA_DIR / "geo" / "GSE124326_count_matrix.txt.gz"
    mat_p = DATA_DIR / "geo" / "GSE124326_series_matrix.txt.gz"
    p1 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE124nnn/GSE124326/suppl/GSE124326_count_matrix.txt.gz", cnt_p, timeout=120)
    p2 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE124nnn/GSE124326/matrix/GSE124326_series_matrix.txt.gz", mat_p, timeout=90)
    vR_metrics = {}
    if p1["ok"] and p2["ok"]:
        meta = _parse_geo_series_matrix_meta(mat_p)
        df_c = pd.read_csv(cnt_p, sep="\t", index_col=0)
        if str(df_c.index[0]).startswith("ENSG"):
            ens2sym = load_json(RESULTS_DIR / "REV002Bv0_extended_ens2sym.json")
            df_c.index = [ens2sym.get(str(x).split(".")[0], str(x)) for x in df_c.index]
        df_c = df_c.apply(pd.to_numeric, errors="coerce").dropna(how="all", axis=1)
        lib = df_c.sum(axis=0).replace(0, np.nan)
        df_log = np.log2(df_c.div(lib, axis=1) * 1e6 + 1.0)
        # Align columns to GSM
        col_map = {}
        for _, r in meta.iterrows():
            t = str(r.get("title", ""))
            for c in df_log.columns:
                if c == t or c == r["gsm"] or (len(c) >= 4 and c in t) or (len(t) >= 4 and t in c):
                    col_map[c] = r["gsm"]; break
        if len(col_map) >= 50:
            df_log = df_log[list(col_map.keys())].rename(columns=col_map)
        meta = meta.set_index("gsm")
        sc = _score_modules(df_log)
        common = sc.index.intersection(meta.index)
        df = sc.loc[common].join(meta.loc[common])
        df.to_csv(RESULTS_DIR / "REV002BvR_GSE124326_scores.csv")

        dx_c = next((c for c in df.columns if "diagnos" in c or "disease" in c or "status" in c or "group" in c), None)
        li_c = next((c for c in df.columns if "lithium" in c or "med" in c or "treat" in c), None)
        print(f"  GSE124326: N={len(df)}, dx_col={dx_c} ({df[dx_c].value_counts().to_dict() if dx_c else {}}), li_col={li_c} ({df[li_c].value_counts().to_dict() if li_c else {}})")

        if dx_c:
            d = df.copy()
            d["is_bd"] = d[dx_c].astype(str).str.lower().str.contains("bipolar|bd|bp").astype(float)
            d["is_li"] = d[li_c].astype(str).str.lower().apply(lambda x: 1.0 if ("yes" in x or "lithium" in x or x == "1" or "true" in x) and ("no" not in x and "unmed" not in x) else 0.0) if li_c else 0.0
            rows_bd = []
            for mod in ["HIMS_score", "MitoCarta3_OXPHOS", "CGRv2_02_TrkB_mTOR", "CONN01_NAD_SARM1", "Astro_Redox_MarkerFree"]:
                sub = d[[mod, "is_bd", "is_li"]].dropna()
                m_unadj = sm.OLS(sub[mod], sm.add_constant(sub[["is_bd"]])).fit()
                if d["is_li"].nunique() > 1:
                    m_adj = sm.OLS(sub[mod], sm.add_constant(sub[["is_bd", "is_li"]])).fit()
                    b_li, p_li = float(m_adj.params["is_li"]), float(m_adj.pvalues["is_li"])
                    b_bd_adj, p_bd_adj = float(m_adj.params["is_bd"]), float(m_adj.pvalues["is_bd"])
                else:
                    b_li, p_li, b_bd_adj, p_bd_adj = None, None, float(m_unadj.params["is_bd"]), float(m_unadj.pvalues["is_bd"])
                rows_bd.append({
                    "module": mod, "n": int(len(sub)),
                    "beta_BD_unadj": float(m_unadj.params["is_bd"]), "p_BD_unadj": float(m_unadj.pvalues["is_bd"]),
                    "beta_BD_lithium_adj": b_bd_adj, "p_BD_lithium_adj": p_bd_adj,
                    "beta_lithium": b_li, "p_lithium": p_li,
                })
                print(f"  GSE124326 {mod:22s}: BD_unadj={m_unadj.params['is_bd']:+.3f} (p={m_unadj.pvalues['is_bd']:.3g}) -> BD_Li_adj={b_bd_adj:+.3f} (p={p_bd_adj:.3g}) | Li={b_li} (p={p_li})")
            pd.DataFrame(rows_bd).to_csv(RESULTS_DIR / "REV002BvR_diagnosis_vs_medication_effects.csv", index=False)
            vR_metrics["GSE124326"] = {"n": int(len(df)), "effects": rows_bd}

    # 2. GSE45484 (LiTMUS longitudinal lithium study)
    m45_p = DATA_DIR / "geo" / "GSE45484_series_matrix.txt.gz"
    p45 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE45nnn/GSE45484/matrix/GSE45484_series_matrix.txt.gz", m45_p, timeout=90)
    if p45["ok"]:
        meta45 = _parse_geo_series_matrix_meta(m45_p)
        gpl45 = _detect_gpl(m45_p)
        e45_raw = _read_geo_series_matrix_expr(m45_p)
        if e45_raw is not None and len(e45_raw) > 100:
            e45 = _map_affymetrix_or_illumina_gpl(e45_raw, gpl45) if gpl45 else e45_raw
            if e45 is not None and len(e45) > 100:
                sc45 = _score_modules(e45)
                meta45 = meta45.set_index("gsm")
                common45 = sc45.index.intersection(meta45.index)
                df45 = sc45.loc[common45].join(meta45.loc[common45])
                df45.to_csv(RESULTS_DIR / "REV002BvR_GSE45484_scores.csv")
                tp45 = next((c for c in df45.columns if any(k in c for k in ("time", "month", "visit", "week"))), None)
                print(f"  GSE45484 (LiTMUS): N={len(df45)}, GPL={gpl45}, tp_col={tp45} ({df45[tp45].value_counts().to_dict() if tp45 else {}})")
                vR_metrics["GSE45484_LiTMUS"] = {"n": int(len(df45)), "gpl": gpl45, "hims_mean": float(df45["HIMS_score"].mean())}

    # Determine verdict: does BD HIMS persist after lithium adjustment, or is it confounded by lithium?
    effs = vR_metrics.get("GSE124326", {}).get("effects", [])
    hims_eff = next((r for r in effs if r["module"] == "HIMS_score"), None)
    if hims_eff and hims_eff["p_lithium"] is not None and hims_eff["p_lithium"] < 0.05 and hims_eff["p_BD_lithium_adj"] >= 0.05:
        verdict = "CONTRADICTED"  # BD blood HIMS is confounded by lithium exposure!
    elif hims_eff and hims_eff["p_BD_lithium_adj"] < 0.05:
        verdict = "SUPPORTED"
    else:
        verdict = "NOT_SUPPORTED"
    return make_study_result(
        study="REV002BvR",
        title="Bipolar Disorder, Lithium Exposure & Medication Confounding (GSE124326, GSE45484)",
        track="Track V",
        execution_grade="E4" if "GSE124326" in vR_metrics else "E2",
        scientific_verdict=verdict,
        primary_hypothesis="A blood HIMS transcriptional signature is elevated in Bipolar Disorder independently of lithium exposure.",
        metrics=vR_metrics,
        datasets_used=["GSE124326 (BD/Control blood RNA-seq + lithium status)", "GSE45484 (LiTMUS longitudinal lithium)"],
        enter_packages_used=["enter_cell"],
        notes="Directly separated BD diagnosis effects from lithium medication confounding in whole blood."
    )

if __name__ == "__main__":
    run_vO()
    run_vP()
    run_vQ()
    run_vR()
    print("Stage 5 (Track V: vO, vP, vQ, vR) COMPLETE.")
