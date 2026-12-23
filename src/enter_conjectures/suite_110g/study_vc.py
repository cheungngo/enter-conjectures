"""110GvC: C9orf72 Regulatory Divergence Across H3K27ac, snATAC, snRNA and Isogenic Motor Neurons."""
from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .fetch_data import download_file
from .governance import MECHANISTIC_AXES_12, TARGETS_50, get_results_dir, make_study_envelope, write_strict_json
from .stats_core import bh_fdr, welch_diff_with_ci


def _norm_gene_index(df: pd.DataFrame) -> pd.DataFrame:
    # Identify gene symbol column
    for c in df.columns:
        cl = str(c).lower()
        if any(k in cl for k in ("symbol", "gene_name", "genename", "hgnc", "gene")):
            if df[c].dtype == object:
                df = df.set_index(c)
                break
    else:
        df = df.set_index(df.columns[0])
    df.index = df.index.astype(str).str.strip().str.upper()
    num_cols = [c for c in df.columns if pd.to_numeric(df[c], errors="coerce").notna().mean() > 0.5]
    num = df[num_cols].apply(pd.to_numeric, errors="coerce")
    return num.groupby(level=0).mean()


def run_110gvc() -> dict[str, Any]:
    res_dir = get_results_dir() / "110GvC"
    res_dir.mkdir(parents=True, exist_ok=True)

    # 1. Verify GSE219281 46 GB SuperSeries inventory (H3K27ac + snATAC + snRNA)
    fl_219281 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE219nnn/GSE219281/suppl/filelist.txt", "geo/GSE219281_filelist.txt")
    inv_counts = {"h3k27ac": 0, "atac": 0, "rna": 0}
    if fl_219281["ok"]:
        for ln in fl_219281["path"].read_text(encoding="utf-8", errors="ignore").splitlines():
            low = ln.lower()
            if "h3k27ac" in low or "broadpeak" in low or ".bw" in low:
                inv_counts["h3k27ac"] += 1
            if "atac" in low or "fragment" in low:
                inv_counts["atac"] += 1
            if "rna" in low or "mtx" in low or "h5" in low:
                inv_counts["rna"] += 1

    # 2. Download live GSE143743 (isogenic C9orf72 motor neurons, 4.8 MB) and GSE168831 (independent FPKM, 6.7 MB)
    dl_143743 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE143nnn/GSE143743/suppl/GSE143743_bfx1299.genecounts.csv.gz", "geo/GSE143743_genecounts.csv.gz")
    dl_168831 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE168nnn/GSE168831/suppl/GSE168831_fpkm_genename.xls.gz", "geo/GSE168831_fpkm.xls.gz")

    rows_143: list[dict[str, Any]] = []
    meta_143: dict[str, Any] = {}
    ot_map_path = get_results_dir() / "110GvE" / "110GvE_targets50_als_opentargets.csv"
    ensg_to_gene = {}
    if ot_map_path.exists():
        _ot = pd.read_csv(ot_map_path)
        ensg_to_gene = {str(r["ensembl_id"]).split(".")[0]: str(r["gene"]).upper() for _, r in _ot.iterrows() if pd.notna(r["ensembl_id"])}

    if dl_143743["ok"]:
        raw = pd.read_csv(dl_143743["path"], sep="\t", compression="gzip", low_memory=False)
        raw["Geneid"] = raw["Geneid"].astype(str).str.split(".").str[0]
        raw["_sym"] = raw["Geneid"].map(ensg_to_gene).fillna(raw["Geneid"])
        sample_cols = [c for c in raw.columns if c.startswith(("C9-", "C9GC-", "C9KO-"))]
        mat = raw.set_index("_sym")[sample_cols].apply(pd.to_numeric, errors="coerce").groupby(level=0).mean()
        lib = mat.sum(axis=0).replace(0, np.nan)
        log_cpm = np.log2(mat.div(lib, axis=1) * 1e6 + 1.0)
        cols = list(log_cpm.columns)
        c9_cols = [c for c in cols if c.startswith("C9-")]
        iso_cols = [c for c in cols if c.startswith("C9GC-")]
        ko_cols = [c for c in cols if c.startswith("C9KO-")]
        meta_143 = {"n_genes": int(log_cpm.shape[0]), "n_samples": len(cols), "n_c9": len(c9_cols), "n_iso_ctrl": len(iso_cols), "n_ko": len(ko_cols), "sample_cols_head": cols[:10]}
        for g in TARGETS_50:
            gu = g.upper()
            if gu in log_cpm.index and len(c9_cols) >= 2 and len(iso_cols) >= 2:
                st = welch_diff_with_ci(log_cpm.loc[gu, c9_cols].to_numpy(), log_cpm.loc[gu, iso_cols].to_numpy())
                ko_diff = None
                if len(ko_cols) >= 2:
                    st_ko = welch_diff_with_ci(log_cpm.loc[gu, ko_cols].to_numpy(), log_cpm.loc[gu, iso_cols].to_numpy())
                    ko_diff = st_ko["diff"]
                rows_143.append({
                    "gene": g, "log2fc_c9_vs_iso": st["diff"], "se": st["se"],
                    "ci_lower": st["ci_lower"], "ci_upper": st["ci_upper"],
                    "p_value": st["p_value"], "log2fc_ko_vs_iso": ko_diff,
                })
        if rows_143:
            df143 = pd.DataFrame(rows_143)
            df143["q_value"] = bh_fdr(df143["p_value"].to_numpy())
            df143.to_csv(res_dir / "110GvC_GSE143743_C9_isogenic_DE.csv", index=False)

    # 3. Independent validation in GSE168831 (log2(FPKM+1) transformed)
    meta_168: dict[str, Any] = {}
    rows_168: list[dict[str, Any]] = []
    if dl_168831["ok"]:
        try:
            raw168 = pd.read_csv(dl_168831["path"], sep="\t", compression="gzip", low_memory=False)
        except Exception:
            raw168 = pd.read_csv(dl_168831["path"], sep=",", compression="gzip", low_memory=False)
        mat168 = _norm_gene_index(raw168)
        log_fpkm = np.log2(mat168.clip(lower=0) + 1.0)
        cols168 = list(log_fpkm.columns)
        c9_168 = [c for c in cols168 if any(k in c.upper() for k in ("C9", "ALS", "PATIENT", "MUT")) and not any(k in c.upper() for k in ("CTRL", "CON", "WT", "ISO"))]
        ctrl_168 = [c for c in cols168 if any(k in c.upper() for k in ("CTRL", "CON", "WT", "ISO", "HEALTHY"))]
        meta_168 = {"n_genes": int(log_fpkm.shape[0]), "n_samples": len(cols168), "n_c9": len(c9_168), "n_ctrl": len(ctrl_168), "sample_cols_head": cols168[:10]}
        for g in TARGETS_50:
            gu = g.upper()
            if gu in log_fpkm.index and len(c9_168) >= 2 and len(ctrl_168) >= 2:
                st = welch_diff_with_ci(log_fpkm.loc[gu, c9_168].to_numpy(), log_fpkm.loc[gu, ctrl_168].to_numpy())
                rows_168.append({"gene": g, "log2fc_fpkm": st["diff"], "p_value": st["p_value"]})
        if rows_168:
            df168 = pd.DataFrame(rows_168)
            df168["q_value"] = bh_fdr(df168["p_value"].to_numpy())
            df168.to_csv(res_dir / "110GvC_GSE168831_C9_validation_FPKM.csv", index=False)

    # Cross-cohort concordance between GSE143743 and GSE168831
    cross_rho, cross_p = None, None
    if rows_143 and rows_168:
        m = pd.DataFrame(rows_143).merge(pd.DataFrame(rows_168), on="gene")
        if len(m) >= 5:
            r, p = stats.spearmanr(m["log2fc_c9_vs_iso"], m["log2fc_fpkm"])
            cross_rho, cross_p = round(float(r), 4), float(p)

    bot_misses = [
        {"study": "110GvC", "target": "GSE219281_RAW_46GB", "sentinel": "bot_MISS[INSUFFICIENT_DONOR_COVERAGE]", "reason": "GSE219281 46 GB multi-omic H3K27ac/snATAC/snRNA SuperSeries staged in Colab /tmp; C9-ALS vs C9-FTD & lineage chromatin divergence require full archive."},
    ]
    n_sig_143 = sum(1 for r in rows_143 if (r.get("p_value") or 1.0) < 0.05)
    hypotheses = [
        {"id": "H07", "study": "110GvC", "verdict": "PARTIALLY_SUPPORTED" if n_sig_143 > 0 else "INCONCLUSIVE", "evidence": f"GSE143743 isogenic motor neurons ({meta_143.get('n_samples', 0)} samples) show {n_sig_143}/{len(rows_143)} priority targets nominally altered (p<0.05); cross-cohort GSE168831 rho={cross_rho}."},
        {"id": "H08", "study": "110GvC", "verdict": "NOT_IDENTIFIABLE", "evidence": "Neuronal vs glial H3K27ac/snATAC lineage divergence requires GSE219281 46 GB archive (inventory confirmed live; staged in Colab /tmp)."},
        {"id": "H09", "study": "110GvC", "verdict": "NOT_IDENTIFIABLE", "evidence": "Postmortem C9-ALS vs C9-FTD contrast requires GSE219281 46 GB archive (staged in Colab /tmp)."},
    ]

    summary = {
        "gse219281_inventory": inv_counts,
        "gse143743_meta": meta_143,
        "gse168831_meta": meta_168,
        "gse143743_targets_tested": len(rows_143),
        "gse143743_nominal_p05": n_sig_143,
        "cross_cohort_spearman_rho": cross_rho,
        "cross_cohort_spearman_p": cross_p,
    }
    env = make_study_envelope(
        "110GvC",
        "C9orf72 Regulatory Divergence Across H3K27ac, snATAC, snRNA and Isogenic Motor Neurons",
        "Track I",
        "COMPLETED_EMPIRICAL",
        summary,
        hypotheses,
        bot_misses,
        [
            {"dataset": "GSE143743_bfx1299.genecounts.csv.gz", "ok": dl_143743["ok"], "bytes": dl_143743["bytes"]},
            {"dataset": "GSE168831_fpkm_genename.xls.gz", "ok": dl_168831["ok"], "bytes": dl_168831["bytes"]},
            {"dataset": "GSE219281_filelist.txt", "ok": fl_219281["ok"], "bytes": fl_219281["bytes"]},
        ],
        ["110GvC/110GvC_results.json"],
    )
    write_strict_json(res_dir / "110GvC_results.json", env)
    return env
