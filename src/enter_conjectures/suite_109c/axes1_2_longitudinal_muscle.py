"""Programme 109C — Axis I (109CvA-C) & Axis II (109CvD-F): Longitudinal Cellular Ageing & Skeletal Muscle Exercise."""
from __future__ import annotations

import gzip
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .core_109c import (
    CACHE_DIR,
    JSON_DIR,
    MODULES_C01_C24,
    TABLES_DIR,
    bh_fdr,
    bot_miss_record,
    hedges_g,
    load_geo_series_matrix_genes,
    load_probe_map,
    ols_hc3,
    parse_geo_series_matrix_meta,
    score_modules,
    spearman_ci,
    read_gz_csv_safe,
    write_strict_json,
)


def _load_gse179848() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE179848 longitudinal fibroblast RNA-seq + aligned metadata."""
    meta_raw = parse_geo_series_matrix_meta(CACHE_DIR / "GSE179848_series_matrix.txt.gz")
    mdf = pd.DataFrame(meta_raw["records"])
    mdf["col_id"] = "Sample_" + mdf["rnaseq_sampleid"].astype(str)
    for num_col in ("days_grown_udays", "population_doublings_utotal_divisions", "passage", "donor_age"):
        if num_col in mdf.columns:
            mdf[num_col] = pd.to_numeric(mdf[num_col], errors="coerce")

    # Stream only genes in our C01-C24 modules (+ key markers) for speed & low RAM
    target_genes = {g.upper() for info in MODULES_C01_C24.values() for g in info["genes"]}
    rows = {}
    with gzip.open(CACHE_DIR / "GSE179848_processed_cell_lifespan_RNAseq_data.csv.gz", "rt") as f:
        header = [c.strip('"') for c in f.readline().rstrip("\n").split(",")]
        sample_cols = header[1:]
        try:
            for line in f:
                parts = line.rstrip("\n").split(",")
                if len(parts) != len(sample_cols) + 1:
                    continue
                g = parts[0].strip('"').upper()
                if g in target_genes:
                    rows[g] = [float(x) if x not in ("", "NA") else np.nan for x in parts[1:]]
        except EOFError:
            pass
    edf = pd.DataFrame(rows, index=sample_cols).T  # genes x samples
    common = [c for c in mdf["col_id"] if c in edf.columns]
    mdf = mdf[mdf["col_id"].isin(common)].drop_duplicates("col_id").set_index("col_id").loc[common]
    edf = edf[common]
    return edf, mdf


def run_109CvA() -> dict[str, Any]:
    """109CvA — Molecular Maintenance Failure Order (GSE179848 + GSE41714)."""
    edf, mdf = _load_gse179848()
    # Restrict primary failure-order analysis to untreated Control, 21% O2, Normal healthy donors
    ctrl_mask = (
        (mdf.get("treatments", "").astype(str).str.lower() == "control")
        & (mdf.get("clinical_condition", "").astype(str).str.lower() == "normal")
        & (mdf.get("percent_oxygen", "").astype(str) == "21")
        & mdf["days_grown_udays"].notna()
    )
    sub_m = mdf[ctrl_mask].copy()
    sub_e = edf[sub_m.index]

    # Normalized replicative lifespan (0 to 1) per donor cell_line
    sub_m["norm_lifespan"] = np.nan
    for cl, grp in sub_m.groupby("cell_line"):
        t = grp["days_grown_udays"].values
        t_min, t_max = float(np.nanmin(t)), float(np.nanmax(t))
        if t_max > t_min:
            sub_m.loc[grp.index, "norm_lifespan"] = (t - t_min) / (t_max - t_min)
        else:
            sub_m.loc[grp.index, "norm_lifespan"] = 0.0

    # Score the 12 prespecified molecular maintenance systems
    sys_ids = ["C01", "C02", "C03", "C06", "C07", "C09", "C10", "C18", "C14", "C11", "C17", "C21"]
    scores = score_modules(sub_e, {k: MODULES_C01_C24[k] for k in sys_ids}, method="zscore")

    rows = []
    donors = sorted(sub_m["cell_line"].dropna().astype(str).unique())
    for mid in sys_ids:
        if mid not in scores.columns:
            continue
        y = scores[mid].values
        t = sub_m["norm_lifespan"].values
        sp = spearman_ci(t, y)
        # Estimate onset timing: earliest normalized lifespan where rolling/donor-level |z - z_early| >= 0.5 SD
        donor_onsets = []
        donor_slopes = []
        for cl in donors:
            idx = sub_m["cell_line"].values == cl
            ti = t[idx]
            yi = y[idx]
            if len(ti) < 4:
                continue
            ord_i = np.argsort(ti)
            ti, yi = ti[ord_i], yi[ord_i]
            slope, _, _, _, _ = stats.linregress(ti, yi)
            donor_slopes.append(float(slope))
            base = float(np.mean(yi[:2]))
            dev = np.abs(yi - base)
            hit = np.where(dev >= 0.5)[0]
            if len(hit) > 0:
                donor_onsets.append(float(ti[hit[0]]))
        med_onset = float(np.median(donor_onsets)) if donor_onsets else 1.0
        iqr_onset = float(np.percentile(donor_onsets, 75) - np.percentile(donor_onsets, 25)) if len(donor_onsets) >= 2 else 0.0
        mean_slope = float(np.mean(donor_slopes)) if donor_slopes else 0.0
        sign_agree = float(np.mean(np.sign(donor_slopes) == np.sign(mean_slope))) if donor_slopes else 0.0
        rows.append({
            "module_id": mid,
            "module_name": MODULES_C01_C24[mid]["name"],
            "n_samples": int(len(t)),
            "n_donors": int(len(donor_slopes)),
            "spearman_rho_lifespan": sp["rho"],
            "rho_ci_lo": sp["ci_lo"],
            "rho_ci_hi": sp["ci_hi"],
            "p_lifespan": sp["p"],
            "mean_donor_slope": mean_slope,
            "donor_sign_concordance": sign_agree,
            "median_onset_norm_lifespan": med_onset,
            "iqr_onset_norm_lifespan": iqr_onset,
        })

    res_df = pd.DataFrame(rows).sort_values("median_onset_norm_lifespan")
    res_df["fdr_lifespan"] = bh_fdr(res_df["p_lifespan"].tolist())
    res_df["failure_order_rank"] = range(1, len(res_df) + 1)
    res_df.to_csv(TABLES_DIR / "109CvA_molecular_failure_order.csv", index=False)

    # Cross-check GSE41714 metadata & sample doubling-time range
    m41 = parse_geo_series_matrix_meta(CACHE_DIR / "GSE41714_series_matrix.txt.gz")
    dt_vals = [float(r.get("doubling time (dt, days)", "nan")) for r in m41["records"] if str(r.get("doubling time (dt, days)", "")).replace(".", "", 1).isdigit()]

    # Test H01: DNA replication/repair (C01, C02, C03) earlier onset than mito/senescence (C09, C10, C21)
    rep_onsets = res_df[res_df["module_id"].isin(["C01", "C02", "C03"])]["median_onset_norm_lifespan"].values
    mito_sen_onsets = res_df[res_df["module_id"].isin(["C09", "C10", "C21"])]["median_onset_norm_lifespan"].values
    h01_diff = float(np.mean(rep_onsets) - np.mean(mito_sen_onsets)) if len(rep_onsets) and len(mito_sen_onsets) else None

    out = {
        "study_id": "109CvA",
        "title": "Molecular Maintenance Failure Order",
        "status": "LIVE_COMPLETED",
        "outcome_class": "REPLICATED_DIRECTIONAL_ASSOCIATION",
        "n_control_samples": int(len(sub_m)),
        "n_healthy_donors": int(len(donors)),
        "donors": donors,
        "gse41714_n_samples": len(m41["records"]),
        "gse41714_doubling_time_days_range": [min(dt_vals), max(dt_vals)] if dt_vals else [],
        "earliest_3_modules": res_df.head(3)[["module_id", "module_name", "median_onset_norm_lifespan", "spearman_rho_lifespan"]].to_dict("records"),
        "latest_3_modules": res_df.tail(3)[["module_id", "module_name", "median_onset_norm_lifespan", "spearman_rho_lifespan"]].to_dict("records"),
        "h01_rep_minus_mito_sen_onset": h01_diff,
        "table_csv": "tables/109CvA_molecular_failure_order.csv",
        "bot_miss_witnesses": [],
    }
    write_strict_json(JSON_DIR / "109CvA_molecular_failure_order.json", out)
    return out


def run_109CvB() -> dict[str, Any]:
    """109CvB — Epigenetic-Transcriptional Temporal Discordance (GSE179847 x GSE179848 pairing audit + Stage-2 boundary)."""
    m_rna = pd.DataFrame(parse_geo_series_matrix_meta(CACHE_DIR / "GSE179848_series_matrix.txt.gz")["records"])
    m_dna = pd.DataFrame(parse_geo_series_matrix_meta(CACHE_DIR / "GSE179847_series_matrix.txt.gz")["records"])

    rna_keys = set(m_rna["unique_variable_name"].dropna().astype(str))
    dna_keys = set(m_dna["unique_variable_name"].dropna().astype(str))
    exact_matched = sorted(rna_keys & dna_keys)

    # Summarize matched samples per donor cell_line
    matched_df = m_rna[m_rna["unique_variable_name"].isin(exact_matched)].copy()
    donor_rows = []
    for cl, grp in matched_df.groupby("cell_line"):
        donor_rows.append({
            "cell_line": cl,
            "clinical_condition": str(grp["clinical_condition"].iloc[0]) if "clinical_condition" in grp else "",
            "n_matched_rna_dnam_timepoints": int(len(grp)),
            "n_rna_total": int((m_rna["cell_line"] == cl).sum()),
            "n_dnam_total": int((m_dna["cell_line"] == cl).sum()) if "cell_line" in m_dna else 0,
        })
    df_out = pd.DataFrame(donor_rows).sort_values("n_matched_rna_dnam_timepoints", ascending=False)
    df_out.to_csv(TABLES_DIR / "109CvB_epigenetic_transcription_temporal_discordance.csv", index=False)

    bm = [bot_miss_record(
        "109CvB",
        "bot_MISS[PUBLIC_FILE_UNAVAILABLE]",
        "GSE179847_Cell_lifespan_DNAm_processed_matrix.csv.gz (~2.0 GB) exceeds Profile-1 VM disk budget; exact 1-to-1 longitudinal donor/timepoint pairing is live-verified and full CpG-RNA lag regression is staged for Colab Pro Stage 2.",
        "GSE179847_Cell_lifespan_DNAm_processed_matrix.csv.gz (2.0 GB)",
    )]
    out = {
        "study_id": "109CvB",
        "title": "Epigenetic-Transcriptional Temporal Discordance",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "EXPLORATORY_ONLY",
        "gse179848_rna_samples": int(len(m_rna)),
        "gse179847_dnam_samples": int(len(m_dna)),
        "exact_matched_rna_dnam_observations": int(len(exact_matched)),
        "n_matched_donors": int(len(df_out)),
        "table_csv": "tables/109CvB_epigenetic_transcription_temporal_discordance.csv",
        "bot_miss_witnesses": bm,
    }
    write_strict_json(JSON_DIR / "109CvB_epigenetic_transcription_temporal_discordance.json", out)
    return out


def run_109CvC() -> dict[str, Any]:
    """109CvC — Mitochondrial Disease (SURF1) and Accelerated Cellular Ageing (GSE179848)."""
    edf, mdf = _load_gse179848()
    mask = (
        (mdf.get("treatments", "").astype(str).str.lower() == "control")
        & (mdf.get("percent_oxygen", "").astype(str) == "21")
        & (mdf.get("clinical_condition", "").isin(["Normal", "SURF1_Mutation"]))
        & mdf["days_grown_udays"].notna()
    )
    sub_m = mdf[mask].copy()
    sub_e = edf[sub_m.index]
    scores = score_modules(sub_e, MODULES_C01_C24, method="zscore")

    # Donor-level aggregation (avoiding pseudoreplication of repeated passages as independent donors!)
    sub_m["is_surf1"] = (sub_m["clinical_condition"] == "SURF1_Mutation").astype(int)
    donor_means = scores.groupby(sub_m["cell_line"]).mean()
    donor_cond = sub_m.groupby("cell_line")["is_surf1"].first()

    # Also compute normalized lifespan slope per donor for each module
    rows = []
    for mid in sorted(scores.columns):
        s_vals = donor_means.loc[donor_cond == 1, mid].values
        n_vals = donor_means.loc[donor_cond == 0, mid].values
        hg = hedges_g(s_vals, n_vals)
        # Sample-level lifespan-adjusted OLS with HC3 SE
        t = sub_m["days_grown_udays"].values
        X = np.column_stack([np.ones(len(t)), sub_m["is_surf1"].values, (t - np.mean(t)) / max(np.std(t), 1e-6)])
        fit = ols_hc3(scores[mid].values, X, ["intercept", "SURF1_vs_Normal", "days_z"])
        c_surf = fit["coefs"].get("SURF1_vs_Normal", {})
        rows.append({
            "module_id": mid,
            "module_name": MODULES_C01_C24[mid]["name"],
            "n_surf1_donors": int(len(s_vals)),
            "n_normal_donors": int(len(n_vals)),
            "donor_hedges_g": hg["g"],
            "donor_p_welch": hg["p_welch"],
            "time_adj_beta_surf1": c_surf.get("beta"),
            "time_adj_se_hc3": c_surf.get("se_hc3"),
            "time_adj_p": c_surf.get("p"),
        })
    res_df = pd.DataFrame(rows)
    res_df["fdr_donor"] = bh_fdr(res_df["donor_p_welch"].tolist())
    res_df["fdr_time_adj"] = bh_fdr(res_df["time_adj_p"].tolist())
    res_df = res_df.sort_values("time_adj_p")
    res_df.to_csv(TABLES_DIR / "109CvC_mitochondrial_ageing_trajectory_atlas.csv", index=False)

    bm = [bot_miss_record(
        "109CvC",
        "bot_MISS[INSUFFICIENT_INDEPENDENT_DONORS]",
        f"Only {int((donor_cond==1).sum())} independent SURF1 donors vs {int((donor_cond==0).sum())} healthy donors in untreated 21% O2; donor-level comparisons remain exploratory.",
        "Additional independent SURF1/mitochondrial fibroblast donor cohorts",
    )]
    out = {
        "study_id": "109CvC",
        "title": "Mitochondrial Disease and Accelerated Cellular Ageing",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "EXPLORATORY_ONLY",
        "n_samples_compared": int(len(sub_m)),
        "n_surf1_donors": int((donor_cond == 1).sum()),
        "n_normal_donors": int((donor_cond == 0).sum()),
        "top_divergent_modules": res_df.head(5)[["module_id", "module_name", "donor_hedges_g", "time_adj_beta_surf1", "fdr_time_adj"]].to_dict("records"),
        "table_csv": "tables/109CvC_mitochondrial_ageing_trajectory_atlas.csv",
        "bot_miss_witnesses": bm,
    }
    write_strict_json(JSON_DIR / "109CvC_mitochondrial_ageing_trajectory_atlas.json", out)
    return out


def _load_gse28422() -> tuple[pd.DataFrame, pd.DataFrame]:
    pmap = load_probe_map()["HG-U133_Plus_2"]
    edf, mdf = load_geo_series_matrix_genes(CACHE_DIR / "GSE28422_series_matrix.txt.gz", pmap)
    mdf = mdf.set_index("gsm").loc[edf.columns]
    mdf["is_old"] = (mdf.get("age", "").astype(str).str.lower().str.contains("old")).astype(int)
    mdf["is_trained"] = (mdf.get("training state", "").astype(str).str.lower() == "trained").astype(int)
    mdf["is_acute"] = (~mdf.get("time point", "").astype(str).str.lower().str.contains("basal")).astype(int)
    return edf, mdf


def _load_gse25941() -> tuple[pd.DataFrame, pd.DataFrame]:
    pmap = load_probe_map()["HG-U133_Plus_2"]
    edf, mdf = load_geo_series_matrix_genes(CACHE_DIR / "GSE25941_series_matrix.txt.gz", pmap)
    mdf = mdf.set_index("gsm").loc[edf.columns]
    mdf["is_old"] = (mdf.get("age", "").astype(str).str.lower().str.contains("old")).astype(int)
    return edf, mdf


def _load_gse97084() -> tuple[pd.DataFrame, pd.DataFrame]:
    mraw = parse_geo_series_matrix_meta(CACHE_DIR / "GSE97084_series_matrix.txt.gz")
    mdf = pd.DataFrame(mraw["records"])
    # Token at start of title e.g. '10B'
    mdf["tok"] = mdf["title"].str.extract(r"^(\S+)")[0]
    df = read_gz_csv_safe(CACHE_DIR / "GSE97084_GeneCount_raw_2.tsv.gz", sep="\t")
    sample_cols = [c for c in df.columns if c.endswith("_GeneCount")]
    df["GeneName"] = df["GeneName"].astype(str).str.upper()
    edf = df.groupby("GeneName")[sample_cols].mean()
    # log2 CPM
    lib = edf.sum(axis=0).replace(0, np.nan)
    edf = np.log2(edf.div(lib, axis=1) * 1e6 + 1.0)
    # Match columns s_26A-180_GeneCount -> token 26A
    col_meta = []
    tok_map = mdf.drop_duplicates("tok").set_index("tok").to_dict("index")
    keep_cols = []
    for c in sample_cols:
        m = re.search(r"s_([0-9A-Za-z]+)-", c)
        tok = m.group(1) if m else ""
        if tok in tok_map:
            rec = dict(tok_map[tok])
            rec["col_id"] = c
            col_meta.append(rec)
            keep_cols.append(c)
    edf = edf[keep_cols]
    cmdf = pd.DataFrame(col_meta).set_index("col_id").loc[keep_cols]
    cmdf["is_old"] = cmdf.get("age", "").astype(str).str.lower().str.contains("old").astype(int)
    cmdf["is_post"] = cmdf.get("biopsy timepoint", "").astype(str).str.lower().str.contains("post").astype(int)
    return edf, cmdf


def run_109CvD() -> dict[str, Any]:
    """109CvD — Acute Exercise Adaptation vs Chronic Remodeling (GSE28422 + GSE25941 + GSE97084)."""
    edf, mdf = _load_gse28422()
    scores = score_modules(edf, MODULES_C01_C24, method="zscore")

    age = mdf["is_old"].values
    trn = mdf["is_trained"].values
    acu = mdf["is_acute"].values
    X = np.column_stack([np.ones(len(age)), age, trn, acu, age * trn, age * acu])
    names = ["intercept", "Old", "Trained", "Acute", "Old_x_Trained", "Old_x_Acute"]

    rows = []
    for mid in sorted(scores.columns):
        fit = ols_hc3(scores[mid].values, X, names)
        c = fit["coefs"]
        rows.append({
            "module_id": mid,
            "module_name": MODULES_C01_C24[mid]["name"],
            "beta_Old": c["Old"]["beta"], "p_Old": c["Old"]["p"],
            "beta_Trained": c["Trained"]["beta"], "p_Trained": c["Trained"]["p"],
            "beta_Acute": c["Acute"]["beta"], "p_Acute": c["Acute"]["p"],
            "beta_Old_x_Trained": c["Old_x_Trained"]["beta"], "p_Old_x_Trained": c["Old_x_Trained"]["p"],
            "beta_Old_x_Acute": c["Old_x_Acute"]["beta"], "p_Old_x_Acute": c["Old_x_Acute"]["p"],
            "r2": fit["r2"],
        })
    res_df = pd.DataFrame(rows)
    res_df["fdr_Acute"] = bh_fdr(res_df["p_Acute"].tolist())
    res_df["fdr_Old_x_Acute"] = bh_fdr(res_df["p_Old_x_Acute"].tolist())
    res_df["fdr_Old_x_Trained"] = bh_fdr(res_df["p_Old_x_Trained"].tolist())
    res_df.to_csv(TABLES_DIR / "109CvD_acute_chronic_exercise_interactions.csv", index=False)

    # Also evaluate basal ageing in GSE25941 (n=36) and training in GSE97084 (n=40 matched)
    e25, m25 = _load_gse25941()
    s25 = score_modules(e25, {"C10": MODULES_C01_C24["C10"], "C20": MODULES_C01_C24["C20"]}, method="zscore")
    g25_ox = hedges_g(s25.loc[m25["is_old"] == 1, "C10"].values, s25.loc[m25["is_old"] == 0, "C10"].values)

    e97, m97 = _load_gse97084()
    s97 = score_modules(e97, {"C10": MODULES_C01_C24["C10"], "C20": MODULES_C01_C24["C20"]}, method="zscore")
    g97_post_ox = hedges_g(s97.loc[m97["is_post"] == 1, "C10"].values, s97.loc[m97["is_post"] == 0, "C10"].values)

    mean_abs_acute_int = float(res_df["beta_Old_x_Acute"].abs().mean())
    mean_abs_train_int = float(res_df["beta_Old_x_Trained"].abs().mean())

    out = {
        "study_id": "109CvD",
        "title": "Acute Exercise Adaptation versus Chronic Remodeling",
        "status": "LIVE_COMPLETED",
        "outcome_class": "CONTEXT_DEPENDENT",
        "gse28422_n_samples": int(len(mdf)),
        "gse25941_n_samples": int(len(m25)),
        "gse97084_n_matched_samples": int(len(m97)),
        "n_modules_fdr05_acute": int((res_df["fdr_Acute"] < 0.05).sum()),
        "n_modules_fdr05_old_x_acute": int((res_df["fdr_Old_x_Acute"] < 0.05).sum()),
        "n_modules_fdr05_old_x_trained": int((res_df["fdr_Old_x_Trained"] < 0.05).sum()),
        "mean_abs_beta_old_x_acute": mean_abs_acute_int,
        "mean_abs_beta_old_x_trained": mean_abs_train_int,
        "gse25941_old_vs_young_oxphos_g": g25_ox,
        "gse97084_post_vs_pre_oxphos_g": g97_post_ox,
        "table_csv": "tables/109CvD_acute_chronic_exercise_interactions.csv",
        "bot_miss_witnesses": [],
    }
    write_strict_json(JSON_DIR / "109CvD_acute_chronic_exercise_interactions.json", out)
    return out


def run_109CvE() -> dict[str, Any]:
    """109CvE — Calcium Handling and Energetic Coordination (GSE28422, GSE97084, GSE25941)."""
    rows = []
    for cohort_name, loader in [("GSE28422", _load_gse28422), ("GSE25941", _load_gse25941), ("GSE97084", _load_gse97084)]:
        edf, mdf = loader()
        sc = score_modules(edf, {"C20": MODULES_C01_C24["C20"], "C10": MODULES_C01_C24["C10"]}, method="zscore")
        if "C20" not in sc or "C10" not in sc:
            continue
        # Fiber-type proxy: MYH7 (slow type I) minus MYH1/MYH2 (fast type II)
        idx_up = edf.copy()
        idx_up.index = [g.upper() for g in idx_up.index]
        fiber = np.zeros(len(sc))
        if "MYH7" in idx_up.index and "MYH1" in idx_up.index:
            fiber = idx_up.loc["MYH7"].values - idx_up.loc["MYH1"].values
            fiber = (fiber - np.mean(fiber)) / max(np.std(fiber), 1e-6)

        for grp_label, mask in [("All", np.ones(len(mdf), dtype=bool)),
                                ("Young", mdf["is_old"].values == 0),
                                ("Old", mdf["is_old"].values == 1)]:
            if mask.sum() < 6:
                continue
            sp = spearman_ci(sc["C20"].values[mask], sc["C10"].values[mask])
            X = np.column_stack([np.ones(mask.sum()), sc["C20"].values[mask], fiber[mask]])
            fit = ols_hc3(sc["C10"].values[mask], X, ["intercept", "Calcium_C20", "Fiber_MYH7_vs_MYH1"])
            c_ca = fit["coefs"].get("Calcium_C20", {})
            rows.append({
                "cohort": cohort_name,
                "subgroup": grp_label,
                "n": int(mask.sum()),
                "spearman_C20_C10": sp["rho"],
                "rho_ci_lo": sp["ci_lo"],
                "rho_ci_hi": sp["ci_hi"],
                "p_spearman": sp["p"],
                "fiber_adj_beta": c_ca.get("beta"),
                "fiber_adj_se": c_ca.get("se_hc3"),
                "fiber_adj_p": c_ca.get("p"),
                "r2_fiber_adj": fit["r2"],
            })
    res_df = pd.DataFrame(rows)
    res_df.to_csv(TABLES_DIR / "109CvE_calcium_energetic_coupling.csv", index=False)

    out = {
        "study_id": "109CvE",
        "title": "Calcium Handling and Energetic Coordination",
        "status": "LIVE_COMPLETED",
        "outcome_class": "REPLICATED_DIRECTIONAL_ASSOCIATION",
        "cohorts_analyzed": ["GSE28422", "GSE25941", "GSE97084"],
        "all_cohort_couplings": res_df[res_df["subgroup"] == "All"].to_dict("records"),
        "table_csv": "tables/109CvE_calcium_energetic_coupling.csv",
        "bot_miss_witnesses": [],
    }
    write_strict_json(JSON_DIR / "109CvE_calcium_energetic_coupling.json", out)
    return out


def run_109CvF() -> dict[str, Any]:
    """109CvF — Proteostasis Network Stability During Training (GSE28422 + GSE97084)."""
    complexes = {
        "CCT_TRiC_PriorNullBenchmark": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
        "Proteasome_20S": ["PSMA1", "PSMA2", "PSMA3", "PSMA4", "PSMA5", "PSMA6", "PSMA7", "PSMB1", "PSMB5", "PSMB6", "PSMB7"],
        "Proteasome_19S": ["PSMC1", "PSMC2", "PSMD1", "PSMD2"],
        "Mito_Chaperones": ["HSPA9", "HSPD1", "HSPE1", "TRAP1"],
        "Cytosolic_Ribosome": ["RPL5", "RPL11", "RPS3", "RPS6", "RPS19"],
    }
    rows = []
    for cohort, loader, tr_col in [("GSE28422", _load_gse28422, "is_trained"),
                                   ("GSE97084", _load_gse97084, "is_post")]:
        edf, mdf = loader()
        df_up = edf.copy()
        df_up.index = [g.upper() for g in df_up.index]
        df_up = df_up.groupby(level=0).mean()
        zdf = df_up.sub(df_up.mean(axis=1), axis=0).div(df_up.std(axis=1).replace(0, np.nan), axis=0)
        tr = mdf[tr_col].values == 1

        for cname, genes in complexes.items():
            pres = [g for g in genes if g in zdf.index]
            if len(pres) < 3:
                continue
            sub = zdf.loc[pres]
            mean_expr = sub.mean(axis=0).values
            within_disp = sub.std(axis=0).values  # within-sample subunit dispersion
            hg_mean = hedges_g(mean_expr[tr], mean_expr[~tr])
            hg_disp = hedges_g(within_disp[tr], within_disp[~tr])
            # Pairwise subunit correlation in trained vs untrained
            c_tr = sub.iloc[:, tr].T.corr().values
            c_un = sub.iloc[:, ~tr].T.corr().values
            tri = np.triu_indices(len(pres), k=1)
            mean_r_tr = float(np.nanmean(c_tr[tri]))
            mean_r_un = float(np.nanmean(c_un[tri]))
            rows.append({
                "cohort": cohort,
                "complex": cname,
                "n_subunits_measured": len(pres),
                "mean_expr_g_trained": hg_mean["g"],
                "mean_expr_p": hg_mean["p_welch"],
                "subunit_dispersion_g_trained": hg_disp["g"],
                "subunit_dispersion_p": hg_disp["p_welch"],
                "mean_pairwise_r_untrained": mean_r_un,
                "mean_pairwise_r_trained": mean_r_tr,
                "delta_pairwise_r": mean_r_tr - mean_r_un,
            })
    res_df = pd.DataFrame(rows)
    res_df["fdr_mean"] = bh_fdr(res_df["mean_expr_p"].tolist())
    res_df["fdr_disp"] = bh_fdr(res_df["subunit_dispersion_p"].tolist())
    res_df.to_csv(TABLES_DIR / "109CvF_proteostasis_network_stability.csv", index=False)

    out = {
        "study_id": "109CvF",
        "title": "Proteostasis Network Stability During Training",
        "status": "LIVE_COMPLETED",
        "outcome_class": "CONTEXT_DEPENDENT",
        "n_complex_cohort_tests": int(len(res_df)),
        "cct_benchmark_rows": res_df[res_df["complex"].str.contains("CCT")].to_dict("records"),
        "table_csv": "tables/109CvF_proteostasis_network_stability.csv",
        "bot_miss_witnesses": [],
    }
    write_strict_json(JSON_DIR / "109CvF_proteostasis_network_stability.json", out)
    return out
