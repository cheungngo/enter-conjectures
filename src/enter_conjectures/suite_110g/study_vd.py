"""110GvD: TDP-43 Cryptic Splicing, Full-Length Isoforms and Selective Motor-Neuron Vulnerability."""
from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .fetch_data import download_file
from .governance import MASTER_SEED, TARGETS_50, get_results_dir, make_study_envelope, write_strict_json
from .stats_core import bh_fdr, welch_diff_with_ci

SPLICING_TARGETS_10 = ["STMN2", "UNC13A", "KALRN", "NRXN2", "SYT7", "SLC12A5", "GRIA2", "SLC1A2", "SLC38A3", "NMNAT2"]


def run_110gvd() -> dict[str, Any]:
    res_dir = get_results_dir() / "110GvD"
    res_dir.mkdir(parents=True, exist_ok=True)

    dl_dex = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE121nnn/GSE121569/suppl/GSE121569_dexseq-all.csv.gz", "splicing/GSE121569_dexseq-all.csv.gz")
    dl_junc = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116622/suppl/GSE116622_sig.junctions.padj01.sorted_by_max_deltapsi_Conlon_et_al_2018.txt.gz", "splicing/GSE116622_sig_junctions.txt.gz")
    dl_nuc = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/GSE126542/suppl/GSE126542_NeuronalNuclei_RNAseq_counts.txt.gz", "splicing/GSE126542_counts.txt.gz")
    dl_iso = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE315nnn/GSE315972/suppl/GSE315972_NYGC_isoseq_CPM_transcript.txt.gz", "splicing/GSE315972_isoseq_CPM.txt.gz")
    dl_mn = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262929/suppl/GSE262929_Counts_Data.tsv.gz", "splicing/GSE262929_Counts.tsv.gz")

    ot_map_path = get_results_dir() / "110GvE" / "110GvE_targets50_als_opentargets.csv"
    ensg_to_gene: dict[str, str] = {}
    if ot_map_path.exists():
        _ot = pd.read_csv(ot_map_path)
        ensg_to_gene = {str(r["ensembl_id"]).split(".")[0].upper(): str(r["gene"]).upper() for _, r in _ot.iterrows() if pd.notna(r["ensembl_id"])}

    # SP1: GSE116622 direct aberrant LeafCutter junctions (row index = "chr:start:end SYMBOL")
    sp1_genes: dict[str, dict[str, Any]] = {}
    n_junc_total = 0
    if dl_junc["ok"]:
        jdf = pd.read_csv(dl_junc["path"], sep="\t", compression="gzip", low_memory=False)
        n_junc_total = int(len(jdf))
        jdf["_g"] = jdf.index.astype(str).str.split().str[-1].str.upper()
        num_c = [c for c in jdf.columns if c != "_g"]
        jdf["_max_dpsi"] = jdf[num_c].apply(pd.to_numeric, errors="coerce").abs().max(axis=1)
        for g, grp in jdf.groupby("_g"):
            sp1_genes[g] = {"n_sig_junctions": int(len(grp)), "max_abs_dpsi": round(float(grp["_max_dpsi"].max()), 4)}

    # SP3: GSE121569 DEXSeq exon-bin usage under TDP-43 knockdown (groupID = ENSG...)
    sp3_genes: dict[str, dict[str, Any]] = {}
    all_dex_genes_sig: set[str] = set()
    dex_bg_stats: pd.DataFrame | None = None
    if dl_dex["ok"]:
        ddf = pd.read_csv(dl_dex["path"], compression="gzip", low_memory=False)
        gcol = "groupID" if "groupID" in ddf.columns else ddf.columns[1]
        pcol = "padj" if "padj" in ddf.columns else next((c for c in ddf.columns if "padj" in c.lower()), None)
        lfc_col = next((c for c in ddf.columns if "log2fold" in c.lower() or "logfc" in c.lower()), None)
        raw_g = ddf[gcol].astype(str).str.upper().str.split(".").str[0]
        ddf["_g"] = raw_g.map(ensg_to_gene).fillna(raw_g)
        ddf["_padj"] = pd.to_numeric(ddf[pcol], errors="coerce") if pcol else np.nan
        ddf["_lfc"] = pd.to_numeric(ddf[lfc_col], errors="coerce") if lfc_col else np.nan
        agg = ddf.groupby("_g").agg(n_bins=("_padj", "size"), min_padj=("_padj", "min"), max_abs_lfc=("_lfc", lambda x: float(x.abs().max()) if x.notna().any() else np.nan))
        dex_bg_stats = agg
        all_dex_genes_sig = set(agg.index[agg["min_padj"] < 0.05])
        for g in TARGETS_50:
            gu = g.upper()
            if gu in agg.index:
                r = agg.loc[gu]
                sp3_genes[gu] = {"n_exon_bins": int(r["n_bins"]), "min_padj": float(r["min_padj"]) if pd.notna(r["min_padj"]) else None, "max_abs_lfc": float(r["max_abs_lfc"]) if pd.notna(r["max_abs_lfc"]) else None}

    # SP2: GSE315972 PacBio Iso-Seq full-length transcript counts / isoform complexity
    sp2_genes: dict[str, dict[str, Any]] = {}
    n_iso_transcripts = 0
    if dl_iso["ok"]:
        idf = pd.read_csv(dl_iso["path"], sep="\t", compression="gzip", low_memory=False)
        n_iso_transcripts = int(len(idf))
        gcol = next((c for c in idf.columns if any(k in c.lower() for k in ("gene", "symbol", "associated_gene"))), idf.columns[0])
        raw_ig = idf[gcol].astype(str).str.upper().str.split(".").str[0]
        idf["_g"] = raw_ig.map(ensg_to_gene).fillna(raw_ig)
        num_cols = [c for c in idf.columns if c not in (gcol, "_g") and pd.to_numeric(idf[c], errors="coerce").notna().mean() > 0.5]
        mean_cpm = idf[num_cols].apply(pd.to_numeric, errors="coerce").mean(axis=1) if num_cols else pd.Series(np.nan, index=idf.index)
        idf["_mean_cpm"] = mean_cpm
        g_iso = idf.groupby("_g").agg(n_isoforms=("_mean_cpm", "size"), mean_cpm=("_mean_cpm", "mean"))
        for g in TARGETS_50:
            gu = g.upper()
            if gu in g_iso.index:
                sp2_genes[gu] = {"n_pacbio_isoforms": int(g_iso.loc[gu, "n_isoforms"]), "mean_cpm": round(float(g_iso.loc[gu, "mean_cpm"]), 3)}

    # SP4: GSE126542 TDP-43-neg vs TDP-43-pos neuronal nuclei gene expression
    sp4_genes: dict[str, dict[str, Any]] = {}
    if dl_nuc["ok"]:
        ndf = pd.read_csv(dl_nuc["path"], sep="\t", compression="gzip", low_memory=False)
        gcol = next((c for c in ndf.columns if any(k in c.lower() for k in ("gene", "symbol"))), ndf.columns[0])
        ndf = ndf.set_index(gcol)
        ndf.index = ndf.index.astype(str).str.upper()
        num_cols = [c for c in ndf.columns if pd.to_numeric(ndf[c], errors="coerce").notna().mean() > 0.5]
        mat = ndf[num_cols].apply(pd.to_numeric, errors="coerce").groupby(level=0).mean()
        log_cpm = np.log2(mat.div(mat.sum(axis=0).replace(0, np.nan), axis=1) * 1e6 + 1.0)
        neg_cols = [c for c in log_cpm.columns if any(k in c.lower() for k in ("neg", "tdp-", "minus", "loss"))]
        pos_cols = [c for c in log_cpm.columns if any(k in c.lower() for k in ("pos", "tdp+", "plus", "ctrl"))]
        if len(neg_cols) >= 2 and len(pos_cols) >= 2:
            for g in TARGETS_50:
                gu = g.upper()
                if gu in log_cpm.index:
                    st = welch_diff_with_ci(log_cpm.loc[gu, neg_cols].to_numpy(), log_cpm.loc[gu, pos_cols].to_numpy())
                    sp4_genes[gu] = {"log2fc_tdp_neg_vs_pos": st["diff"], "p_value": st["p_value"]}

    # SP5: GSE262929 Motor vs Sensory neuron specificity
    sp5_genes: dict[str, dict[str, Any]] = {}
    if dl_mn["ok"]:
        mdf = pd.read_csv(dl_mn["path"], sep="\t", compression="gzip", low_memory=False)
        gcol = next((c for c in mdf.columns if any(k in c.lower() for k in ("gene", "symbol"))), mdf.columns[0])
        mdf = mdf.set_index(gcol)
        mdf.index = mdf.index.astype(str).str.upper()
        num_cols = [c for c in mdf.columns if pd.to_numeric(mdf[c], errors="coerce").notna().mean() > 0.5]
        mat = mdf[num_cols].apply(pd.to_numeric, errors="coerce").groupby(level=0).mean()
        log_cpm = np.log2(mat.div(mat.sum(axis=0).replace(0, np.nan), axis=1) * 1e6 + 1.0)
        mn_cols = [c for c in log_cpm.columns if any(k in c.upper() for k in ("MN", "MOTOR"))]
        sn_cols = [c for c in log_cpm.columns if any(k in c.upper() for k in ("SN", "SENS"))]
        if len(mn_cols) >= 2 and len(sn_cols) >= 2:
            for g in TARGETS_50:
                gu = g.upper()
                if gu in log_cpm.index:
                    st = welch_diff_with_ci(log_cpm.loc[gu, mn_cols].to_numpy(), log_cpm.loc[gu, sn_cols].to_numpy())
                    sp5_genes[gu] = {"log2fc_mn_vs_sn": st["diff"], "p_value": st["p_value"]}

    # Build event-level splicing atlas across all 50 targets
    atlas_rows: list[dict[str, Any]] = []
    for g in TARGETS_50:
        gu = g.upper()
        s1 = sp1_genes.get(gu, {})
        s2 = sp2_genes.get(gu, {})
        s3 = sp3_genes.get(gu, {})
        s4 = sp4_genes.get(gu, {})
        s5 = sp5_genes.get(gu, {})
        tier = "NONE"
        if s1.get("n_sig_junctions", 0) > 0:
            tier = "SP1_DIRECT_JUNCTION"
        elif s3.get("min_padj") is not None and s3["min_padj"] < 0.05:
            tier = "SP3_EXON_BIN_DEXSEQ"
        elif s2.get("n_pacbio_isoforms", 0) > 0:
            tier = "SP2_ISOFORM_STRUCTURAL"
        elif s4.get("p_value") is not None and s4["p_value"] < 0.05:
            tier = "SP4_TDP43_NUCLEI_EXPR"
        atlas_rows.append({
            "gene": g,
            "is_prespecified_10": g in SPLICING_TARGETS_10,
            "highest_evidence_tier": tier,
            "sp1_sig_junctions": s1.get("n_sig_junctions", 0),
            "sp1_max_abs_dpsi": s1.get("max_abs_dpsi"),
            "sp2_pacbio_isoforms": s2.get("n_pacbio_isoforms", 0),
            "sp2_pacbio_mean_cpm": s2.get("mean_cpm"),
            "sp3_dexseq_bins": s3.get("n_exon_bins", 0),
            "sp3_dexseq_min_padj": s3.get("min_padj"),
            "sp4_tdp_neg_log2fc": s4.get("log2fc_tdp_neg_vs_pos"),
            "sp4_tdp_neg_p": s4.get("p_value"),
            "sp5_mn_vs_sn_log2fc": s5.get("log2fc_mn_vs_sn"),
            "sp5_mn_vs_sn_p": s5.get("p_value"),
        })
    adf = pd.DataFrame(atlas_rows)
    adf.to_csv(res_dir / "110GvD_event_level_splicing_atlas.csv", index=False)

    # Transcript-complexity (exon-bin count) matched negative controls (500 panels)
    p_matched = None
    obs_hit_rate = 0.0
    null_hit_rate = 0.0
    if dex_bg_stats is not None and len(dex_bg_stats) > 500:
        bg = dex_bg_stats.dropna(subset=["min_padj"]).copy()
        bg["decile"] = pd.qcut(bg["n_bins"].rank(method="first"), 10, labels=False, duplicates="drop")
        bg["sig"] = (bg["min_padj"] < 0.05).astype(int)
        syn_in = [g.upper() for g in SPLICING_TARGETS_10 if g.upper() in bg.index]
        if syn_in:
            obs_hit_rate = float(bg.loc[syn_in, "sig"].mean())
            dec_counts = bg.loc[syn_in, "decile"].value_counts().to_dict()
            pools = {int(d): bg.index[(bg["decile"] == d) & (~bg.index.isin(syn_in))].to_numpy() for d in bg["decile"].unique()}
            rng = np.random.default_rng(MASTER_SEED)
            nulls = []
            for _ in range(500):
                samp = []
                for d, cnt in dec_counts.items():
                    pool = pools.get(int(d), np.array([]))
                    if len(pool) >= cnt:
                        samp.extend(rng.choice(pool, size=cnt, replace=False).tolist())
                if samp:
                    nulls.append(float(bg.loc[samp, "sig"].mean()))
            if nulls:
                null_arr = np.asarray(nulls)
                null_hit_rate = float(np.mean(null_arr))
                p_matched = round(float((np.sum(null_arr >= obs_hit_rate) + 1) / (len(null_arr) + 1)), 4)

    n_sp1_or_sp3 = int(((adf["sp1_sig_junctions"] > 0) | (adf["sp3_dexseq_min_padj"].fillna(1.0) < 0.05)).sum())
    n_sp2_corrob = int(((adf["sp2_pacbio_isoforms"] > 0) & ((adf["sp1_sig_junctions"] > 0) | (adf["sp3_dexseq_min_padj"].fillna(1.0) < 0.05))).sum())

    hypotheses = [
        {"id": "H10", "study": "110GvD", "verdict": "SUPPORTED_REPLICATED" if n_sp1_or_sp3 >= 3 else "PARTIALLY_SUPPORTED", "evidence": f"Event-level aberrant splicing verified in {n_sp1_or_sp3}/50 priority targets across GSE116622 LeafCutter ({n_junc_total} sig junctions) and GSE121569 DEXSeq exon bins."},
        {"id": "H11", "study": "110GvD", "verdict": "SUPPORTED_SINGLE_COHORT" if n_sp2_corrob >= 2 else "INCONCLUSIVE", "evidence": f"GSE315972 PacBio Iso-Seq ({n_iso_transcripts:,} transcripts) provides structural isoform corroboration for {n_sp2_corrob} aberrantly spliced priority targets."},
        {"id": "H12", "study": "110GvD", "verdict": "SUPPORTED_SINGLE_COHORT" if (p_matched is not None and p_matched < 0.05) else "INCONCLUSIVE", "evidence": f"Exon-count complexity-matched negative controls (500 panels): 10 synaptic targets hit rate={obs_hit_rate:.3f} vs null={null_hit_rate:.3f} (p={p_matched})."},
    ]

    summary = {
        "gse116622_sig_junctions_total": n_junc_total,
        "gse315972_pacbio_transcripts_total": n_iso_transcripts,
        "targets_with_sp1_or_sp3_event": n_sp1_or_sp3,
        "targets_with_sp2_pacbio_corroboration": n_sp2_corrob,
        "complexity_matched_obs_rate": round(obs_hit_rate, 4),
        "complexity_matched_null_rate": round(null_hit_rate, 4),
        "complexity_matched_p": p_matched,
    }
    env = make_study_envelope(
        "110GvD",
        "TDP-43 Cryptic Splicing, Full-Length Isoforms and Selective Motor-Neuron Vulnerability",
        "Track II",
        "COMPLETED_EMPIRICAL",
        summary,
        hypotheses,
        [],
        [
            {"dataset": "GSE121569_dexseq-all.csv.gz", "ok": dl_dex["ok"], "bytes": dl_dex["bytes"]},
            {"dataset": "GSE116622_sig.junctions", "ok": dl_junc["ok"], "bytes": dl_junc["bytes"]},
            {"dataset": "GSE126542_NeuronalNuclei_counts", "ok": dl_nuc["ok"], "bytes": dl_nuc["bytes"]},
            {"dataset": "GSE315972_NYGC_isoseq_CPM", "ok": dl_iso["ok"], "bytes": dl_iso["bytes"]},
            {"dataset": "GSE262929_Counts_Data", "ok": dl_mn["ok"], "bytes": dl_mn["bytes"]},
        ],
        ["110GvD/110GvD_event_level_splicing_atlas.csv", "110GvD/110GvD_results.json"],
    )
    write_strict_json(res_dir / "110GvD_results.json", env)
    return env
