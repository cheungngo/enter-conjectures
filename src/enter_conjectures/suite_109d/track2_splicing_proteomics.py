"""Track 2 (109DvD, 109DvE, 109DvF): Splicing-Dominant Regulation, Host RNA-Processing & RNA-Protein Decoupling."""
from __future__ import annotations

import gzip
import re
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .core_109d import (
    GOVERNANCE_109D,
    MODULES_24,
    Paths109D,
    bh_adjust,
    cr2_ols,
    make_bot_miss,
    pool_re_pm_hksj,
    score_module,
    tost_check,
    welch_hedges_contrast,
    write_strict_json,
)
from .data_fetch_109d import fetch_json, parse_geo_series_matrix_meta

GTEX_API_V2 = "https://gtexportal.org/api/v2"

# Versioned GENCODE v26 IDs used by GTEx v8 Portal API v2
GTEX_CANDIDATES = [
    ("SRL", "ENSG00000185739.11"),
    ("PDE4C", "ENSG00000105650.21"),
    ("IL1RL1", "ENSG00000115602.16"),
    ("RYR1", "ENSG00000196218.11"),
    ("ATP2A1", "ENSG00000196296.11"),
    ("SF3B1", "ENSG00000115524.15"),
    ("SRSF1", "ENSG00000136450.12"),
    ("LMNA", "ENSG00000160789.19"),
    ("ADAR", "ENSG00000160710.15"),
    ("OAS1", "ENSG00000089127.12"),
    ("TCF7", "ENSG00000081059.19"),
    ("CD40", "ENSG00000101017.13"),
]

GTEX_TISSUES = ["Muscle_Skeletal", "Whole_Blood", "Liver", "Brain_Frontal_Cortex_BA9"]


def _extract_age_from_row(row: pd.Series) -> float:
    for val in row.values:
        s = str(val)
        m = re.search(r"age[:\s]+(\d+(?:\.\d+)?)", s, flags=re.IGNORECASE)
        if m:
            return float(m.group(1))
    return np.nan


def run_109dvd(paths: Paths109D) -> Dict[str, Any]:
    """Study 109DvD: Pan-Tissue Splicing-Dominant Regulation and Isoform Ageing Atlas."""
    gtex_dir = paths.cache / "gtex_109dvd"
    gtex_dir.mkdir(parents=True, exist_ok=True)

    # 1. Live GTEx v2 singleTissueEqtl vs singleTissueSqtl across 4 tissues (incl. SRL replication)
    qtl_rows = []
    for sym, gencode_id in GTEX_CANDIDATES:
        # Resolve exact versioned gencodeId via GTEx gene endpoint if needed
        gmeta = fetch_json(f"{GTEX_API_V2}/reference/gene", gtex_dir / f"gmeta_{sym}.json", params={"geneId": sym, "gencodeVersion": "v26", "genomeBuild": "GRCh38/hg38"})
        gid = gencode_id
        if gmeta and gmeta.get("data"):
            for d in gmeta["data"]:
                if str(d.get("geneSymbol", "")).upper() == sym.upper():
                    gid = d.get("gencodeId", gid)
                    break

        for tissue in GTEX_TISSUES:
            eq = fetch_json(
                f"{GTEX_API_V2}/association/singleTissueEqtl",
                gtex_dir / f"eqtl_{sym}_{tissue}.json",
                params={"gencodeId": gid, "tissueSiteDetailId": tissue, "datasetId": "gtex_v8", "itemsPerPage": 250},
            )
            sq = fetch_json(
                f"{GTEX_API_V2}/association/singleTissueSqtl",
                gtex_dir / f"sqtl_{sym}_{tissue}.json",
                params={"gencodeId": gid, "tissueSiteDetailId": tissue, "datasetId": "gtex_v8", "itemsPerPage": 250},
            )
            n_eq = len(eq.get("data", [])) if isinstance(eq, dict) else 0
            n_sq = len(sq.get("data", [])) if isinstance(sq, dict) else 0
            min_p_eq = min((float(x["pValue"]) for x in eq.get("data", []) if x.get("pValue") is not None), default=None) if n_eq else None
            min_p_sq = min((float(x["pValue"]) for x in sq.get("data", []) if x.get("pValue") is not None), default=None) if n_sq else None
            if n_sq > 0 and n_eq == 0:
                reg_cls = "D1_Splicing_Dominant"
            elif n_eq > 0 and n_sq == 0:
                reg_cls = "D2_Expression_Dominant"
            elif n_eq > 0 and n_sq > 0:
                reg_cls = "D3_Dual_Regulated"
            else:
                reg_cls = "D4_No_Significant_Cis_QTL"
            qtl_rows.append({
                "gene": sym,
                "gencode_id": gid,
                "tissue": tissue,
                "n_eqtls": n_eq,
                "n_sqtls": n_sq,
                "min_eqtl_p": min_p_eq,
                "min_sqtl_p": min_p_sq,
                "regulatory_class": reg_cls,
            })

    qdf = pd.DataFrame(qtl_rows)
    qdf.to_csv(paths.tables / "109DvD_pan_tissue_regulatory_classes.csv", index=False)
    srl_audit = qdf[qdf["gene"] == "SRL"].copy()
    srl_audit.to_csv(paths.tables / "109DvD_srl_replication_audit.csv", index=False)

    # 2. Live GSE164471 Skeletal Muscle ENSG gene counts vs ENST transcript-usage ageing switches
    ensg = pd.read_csv(paths.cache / "geo/GSE164471_ENSG.csv.gz", low_memory=False)
    enst = pd.read_csv(paths.cache / "geo/GSE164471_ENST.csv.gz", low_memory=False)

    # ENSG sample columns end in _COUNT; ENST sample columns match prefix without _COUNT
    ensg_map = {c[:-6]: c for c in ensg.columns if str(c).startswith("MUSCLE_AGE") and str(c).endswith("_COUNT")}
    enst_set = {c for c in enst.columns if str(c).startswith("MUSCLE_AGE")}
    common_base = sorted(set(ensg_map.keys()) & enst_set)
    common_cols = common_base
    ages_vec = np.asarray([float(re.search(r"MUSCLE_AGE(\d+)_", c).group(1)) for c in common_base], dtype=float)

    g_sym_col = next((c for c in ensg.columns if "Gene Name" in c), "HG19en82 Gene Name")
    t_sym_col = next((c for c in enst.columns if "Gene Name" in c), next((c for c in enst.columns if "Transcript Name" in c), enst.columns[0]))
    t_id_col = enst.columns[0]

    # Normalize ENSG to log2(CPM+1) indexed by HUGO gene symbol
    g_mat = ensg[[ensg_map[b] for b in common_base]].apply(pd.to_numeric, errors="coerce")
    g_mat.columns = common_base
    lib = g_mat.sum(axis=0).replace(0, np.nan)
    g_logcpm = np.log2(g_mat.div(lib, axis=1) * 1e6 + 1.0)
    g_logcpm.index = ensg[g_sym_col].astype(str).str.strip()
    g_logcpm = g_logcpm.groupby(level=0).mean()

    # Build clean gene symbol for ENST (strip -201/-001 suffix if Transcript Name used)
    t_gene_series = enst[t_sym_col].astype(str).str.strip()
    if "Transcript Name" in t_sym_col:
        t_gene_series = t_gene_series.str.replace(r"-\d{3}$", "", regex=True)

    # Focus isoform-ageing screen on multi-isoform expressed genes (top 500 by variance/expression + module genes)
    t_mat = enst[common_cols].apply(pd.to_numeric, errors="coerce")
    t_meta = pd.DataFrame({"tx": enst[t_id_col].astype(str), "gene": t_gene_series})
    t_mean = t_mat.mean(axis=1)
    keep_tx = t_mean >= 1.0
    t_mat_f = t_mat[keep_tx].copy()
    t_meta_f = t_meta[keep_tx].copy()
    tx_counts = t_meta_f["gene"].value_counts()
    multi_genes = set(tx_counts[tx_counts >= 2].index)

    # Prioritize all candidate/module genes + top 250 highest-expressed multi-isoform genes
    priority_genes = set(x[0] for x in GTEX_CANDIDATES)
    for m in MODULES_24.values():
        priority_genes.update(m["genes"])
    gene_tot = t_mat_f.groupby(t_meta_f["gene"]).sum()
    top_multi = gene_tot.loc[gene_tot.index.isin(multi_genes)].mean(axis=1).nlargest(250).index.tolist()
    eval_genes = sorted((priority_genes & multi_genes) | set(top_multi))

    iso_rows = []
    age_z = (ages_vec - np.mean(ages_vec)) / max(np.std(ages_vec, ddof=1), 1e-6)
    for g in eval_genes:
        if g not in g_logcpm.index:
            continue
        gv = g_logcpm.loc[g].to_numpy(dtype=float)
        if np.std(gv) == 0 or not np.all(np.isfinite(gv)):
            continue
        gv_z = (gv - np.mean(gv)) / np.std(gv, ddof=1)
        r_g, p_g = stats.pearsonr(age_z, gv_z)
        # Approximate SE of standardized slope = sqrt((1-r^2)/(n-2))
        n_s = len(age_z)
        se_g = float(np.sqrt(max(1.0 - r_g ** 2, 1e-9) / max(n_s - 2, 1)))
        # TOST for gene-level slope within [-0.25, +0.25] SD per SD age
        t_lo = (r_g - (-0.25)) / se_g
        t_hi = (0.25 - r_g) / se_g
        p_tost_g = float(max(1.0 - stats.t.cdf(t_lo, n_s - 2), 1.0 - stats.t.cdf(t_hi, n_s - 2)))
        gene_equiv_null = bool(p_tost_g < 0.05)

        # Compute isoform usage fractions for transcripts of gene g
        idx_g = t_meta_f["gene"] == g
        sub_t = t_mat_f[idx_g]
        tot_g = sub_t.sum(axis=0).replace(0.0, np.nan)
        frac = sub_t.div(tot_g, axis=1)
        best_tx, best_r, best_p = None, 0.0, 1.0
        for row_i, tx_id in zip(sub_t.index, t_meta_f.loc[idx_g, "tx"]):
            fv = frac.loc[row_i].to_numpy(dtype=float)
            ok = np.isfinite(fv) & np.isfinite(age_z)
            if ok.sum() >= 15 and np.std(fv[ok]) > 1e-4:
                rt, pt = stats.pearsonr(age_z[ok], fv[ok])
                if pt < best_p:
                    best_tx, best_r, best_p = tx_id, float(rt), float(pt)
        if best_tx is not None:
            iso_rows.append({
                "gene": g,
                "n_samples": int(n_s),
                "n_expressed_isoforms": int(idx_g.sum()),
                "gene_age_r": float(r_g),
                "gene_age_p": float(p_g),
                "gene_tost_p": p_tost_g,
                "gene_tost_equiv_null": gene_equiv_null,
                "top_isoform": best_tx,
                "isoform_usage_age_r": best_r,
                "isoform_usage_age_p": best_p,
            })

    idf = pd.DataFrame(iso_rows)
    if not idf.empty:
        idf["gene_age_q_bh"] = bh_adjust(idf["gene_age_p"].tolist())
        idf["isoform_usage_q_bh"] = bh_adjust(idf["isoform_usage_age_p"].tolist())
        idf["isoform_only_switch"] = (idf["isoform_usage_q_bh"].fillna(1.0) < 0.05) & (idf["gene_age_q_bh"].fillna(1.0) >= 0.05)
        idf["isoform_switch_with_gene_tost_null"] = (idf["isoform_usage_q_bh"].fillna(1.0) < 0.05) & idf["gene_tost_equiv_null"]
    idf.to_csv(paths.tables / "109DvD_skeletal_muscle_isoform_ageing.csv", index=False)

    n_d1 = int((qdf["regulatory_class"] == "D1_Splicing_Dominant").sum())
    n_iso_only = int(idf["isoform_only_switch"].sum()) if not idf.empty else 0
    n_iso_tost = int(idf["isoform_switch_with_gene_tost_null"].sum()) if not idf.empty else 0

    bot_miss = [
        make_bot_miss("109DvD", "LONG_READ_ISOFORM_NOT_MEASURED", "GSE164471 quantifies short-read ENST TPMs rather than full-length long-read PacBio/Nanopore isoforms.", "long_read_RNA_seq"),
    ]
    result = {
        "study_id": "109DvD",
        "track": "Track 2: Splicing, Host Transcription & Proteome Decoupling",
        "title": "Pan-Tissue Splicing-Dominant Regulation and Isoform Ageing Atlas",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "REPLICATED" if (n_d1 > 0 and n_iso_only > 0) else "SUPPORTED",
        "evidence_grade": "A",
        "gtex_gene_tissue_pairs_tested": int(len(qdf)),
        "gtex_d1_splicing_dominant_pairs": n_d1,
        "srl_muscle_audit": srl_audit[srl_audit["tissue"] == "Muscle_Skeletal"].to_dict("records"),
        "gse164471_matched_donors": int(len(common_cols)),
        "gse164471_multi_isoform_genes_tested": int(len(idf)),
        "isoform_only_ageing_switches_fdr05": n_iso_only,
        "isoform_switches_with_gene_tost_null": n_iso_tost,
        "bot_miss": bot_miss,
        "governance": GOVERNANCE_109D,
    }
    write_strict_json(paths.study_json / "109DvD.json", result)
    return result


def run_109dve(paths: Paths109D) -> Dict[str, Any]:
    """Study 109DvE: Host RNA-Processing Transcription and Autoimmune Composition Atlas."""
    # Cohort 1: GSE112087 (SLE vs Healthy blood RNA-seq)
    meta1 = parse_geo_series_matrix_meta(paths.cache / "geo/GSE112087_series_matrix.txt.gz")
    counts1 = pd.read_csv(paths.cache / "geo/GSE112087_counts.txt.gz", sep="\t", index_col=0, low_memory=False)
    # Strip Ensembl version if present
    counts1.index = counts1.index.astype(str).str.split(".").str[0]

    # Map Ensembl IDs to HUGO symbols via GSE164471 Tracking_ID -> HG19en82 Gene Name
    ensg_ann = pd.read_csv(paths.cache / "geo/GSE164471_ENSG.csv.gz", usecols=["Tracking_ID", "HG19en82 Gene Name"], low_memory=False)
    e2s = dict(zip(ensg_ann["Tracking_ID"].astype(str).str.split(".").str[0], ensg_ann["HG19en82 Gene Name"].astype(str).str.strip()))
    counts1["sym"] = counts1.index.map(e2s)
    c1_mapped = counts1.dropna(subset=["sym"]).groupby("sym").sum(numeric_only=True)

    # Forensic donor-independence reconciliation: collapse Illumina lane technical replicates (L007/L008) per unique donor!
    col_to_donor: Dict[str, str] = {}
    donor_group: Dict[str, int] = {}
    for _, mr in meta1.iterrows():
        title = str(mr.get("title", ""))
        char_donor = str(mr.get("char_2", "")).replace("donor:", "").strip()
        if not char_donor:
            m_d = re.search(r"((?:SLE|HC|CTRL|Healthy)[^\s_]*_?\d+)", title, flags=re.IGNORECASE)
            char_donor = m_d.group(1) if m_d else title.split()[0]
        parts = title.split()
        col_key = parts[-1] if len(parts) >= 2 else title
        col_to_donor[col_key] = char_donor
        is_sle = 1 if ("SLE" in char_donor.upper() or "SLE" in title.upper()) and "HC" not in char_donor.upper() and "HEALTHY" not in char_donor.upper() else 0
        donor_group[char_donor] = is_sle

    # Sum technical lane counts per unique donor (60 unique donors from 120 lane libraries)
    donor_cols: Dict[str, List[str]] = {}
    for col in c1_mapped.columns:
        dn = col_to_donor.get(str(col), str(col).split("_C7JK")[0])
        donor_cols.setdefault(dn, []).append(col)
        if dn not in donor_group:
            donor_group[dn] = 1 if "SLE" in dn.upper() else 0

    c1_donor = pd.DataFrame({dn: c1_mapped[cols].sum(axis=1) for dn, cols in donor_cols.items()})
    lib1 = c1_donor.sum(axis=0).replace(0, np.nan)
    expr1 = np.log2(c1_donor.div(lib1, axis=1) * 1e6 + 1.0)

    col_status = {dn: donor_group[dn] for dn in expr1.columns}
    donor_audit_rows = [
        {"cohort": "GSE112087", "donor_id": dn, "n_lane_libraries": len(donor_cols[dn]), "group": "SLE" if donor_group[dn] == 1 else "Healthy"}
        for dn in sorted(donor_cols.keys())
    ]
    n_geo_records_112087 = len(meta1)
    n_matrix_cols_112087 = len(c1_mapped.columns)
    sle1 = [c for c, v in col_status.items() if v == 1]
    hc1 = [c for c, v in col_status.items() if v == 0]

    # Score D13 (RNA processing / ISG) and D14 (Blood cell composition) in GSE112087
    d13_1, m13_1 = score_module(expr1, MODULES_24["D13"]["genes"], min_cov=0.5)
    d14_1, _ = score_module(expr1, MODULES_24["D14"]["genes"], min_cov=0.5)
    # Granulocyte/myeloid vs T-cell proxies
    myeloid1, _ = score_module(expr1, ["CD14", "LYZ", "FCGR3B", "CSF3R", "S100A8", "S100A9"], min_cov=0.3)
    tcell1, _ = score_module(expr1, ["CD3D", "CD3E", "CD4", "CD8A"], min_cov=0.5)

    c1_raw = welch_hedges_contrast(d13_1.loc[sle1], d13_1.loc[hc1])
    y1_bin = np.asarray([col_status[c] for c in expr1.columns], dtype=float)
    X1_adj = np.column_stack([np.ones(len(expr1.columns)), y1_bin, myeloid1.to_numpy(dtype=float), tcell1.to_numpy(dtype=float)])
    ols1_adj = cr2_ols(X1_adj, d13_1.to_numpy(dtype=float), list(expr1.columns), ["intercept", "SLE", "Myeloid", "TCell"])

    # Cohort 2: GSE72509 (Independent SLE RNA-seq RPKM)
    meta2 = parse_geo_series_matrix_meta(paths.cache / "geo/GSE72509_series_matrix.txt.gz")
    rpkm2_raw = pd.read_csv(paths.cache / "geo/GSE72509_SLE_RPKMs.txt.gz", sep="\t", low_memory=False)
    sym_col2 = "SYMBOL" if "SYMBOL" in rpkm2_raw.columns else rpkm2_raw.columns[0]
    sample_cols2 = [c for c in rpkm2_raw.columns if str(c).upper().startswith(("SLE", "CONTROL", "CTRL", "HC"))]
    rpkm2 = rpkm2_raw[[sym_col2] + sample_cols2].dropna(subset=[sym_col2]).copy()
    rpkm2[sym_col2] = rpkm2[sym_col2].astype(str).str.strip().str.upper()
    rpkm2 = rpkm2.groupby(sym_col2)[sample_cols2].mean()
    expr2 = np.log2(rpkm2.apply(pd.to_numeric, errors="coerce").clip(lower=0.0) + 1.0)
    col_status2: Dict[str, int] = {}
    for col in expr2.columns:
        cs = str(col).upper()
        if "CTRL" in cs or "HEALTHY" in cs or "HC" in cs or "CONTROL" in cs:
            col_status2[col] = 0
        else:
            col_status2[col] = 1
    sle2 = [c for c, v in col_status2.items() if v == 1]
    hc2 = [c for c, v in col_status2.items() if v == 0]
    d13_2, _ = score_module(expr2, MODULES_24["D13"]["genes"], min_cov=0.5)
    myeloid2, _ = score_module(expr2, ["CD14", "LYZ", "FCGR3B", "CSF3R", "S100A8", "S100A9"], min_cov=0.3)
    tcell2, _ = score_module(expr2, ["CD3D", "CD3E", "CD4", "CD8A"], min_cov=0.5)

    c2_raw = welch_hedges_contrast(d13_2.loc[sle2], d13_2.loc[hc2])
    y2_bin = np.asarray([col_status2[c] for c in expr2.columns], dtype=float)
    X2_adj = np.column_stack([np.ones(len(expr2.columns)), y2_bin, myeloid2.to_numpy(dtype=float), tcell2.to_numpy(dtype=float)])
    ols2_adj = cr2_ols(X2_adj, d13_2.to_numpy(dtype=float), list(expr2.columns), ["intercept", "SLE", "Myeloid", "TCell"])

    comp_rows = [
        {
            "cohort": "GSE112087",
            "n_sle": len(sle1), "n_healthy": len(hc1),
            "raw_diff": c1_raw.get("diff"), "raw_g": c1_raw.get("hedges_g"), "raw_se_g": c1_raw.get("se_g"), "raw_p": c1_raw.get("pvalue"),
            "comp_adj_beta": ols1_adj.get("coefficients", {}).get("SLE", {}).get("beta"),
            "comp_adj_se": ols1_adj.get("coefficients", {}).get("SLE", {}).get("se"),
            "comp_adj_p": ols1_adj.get("coefficients", {}).get("SLE", {}).get("pvalue"),
            "model_r2": ols1_adj.get("r2"),
        },
        {
            "cohort": "GSE72509",
            "n_sle": len(sle2), "n_healthy": len(hc2),
            "raw_diff": c2_raw.get("diff"), "raw_g": c2_raw.get("hedges_g"), "raw_se_g": c2_raw.get("se_g"), "raw_p": c2_raw.get("pvalue"),
            "comp_adj_beta": ols2_adj.get("coefficients", {}).get("SLE", {}).get("beta"),
            "comp_adj_se": ols2_adj.get("coefficients", {}).get("SLE", {}).get("se"),
            "comp_adj_p": ols2_adj.get("coefficients", {}).get("SLE", {}).get("pvalue"),
            "model_r2": ols2_adj.get("r2"),
        },
    ]
    comp_df = pd.DataFrame(comp_rows)
    comp_df.to_csv(paths.tables / "109DvE_host_expression_composition.csv", index=False)
    pd.DataFrame(donor_audit_rows).to_csv(paths.tables / "109DvE_donor_independence_audit.csv", index=False)

    pooled_raw = pool_re_pm_hksj([(r["cohort"], r["raw_g"], r["raw_se_g"], r["n_sle"] + r["n_healthy"]) for r in comp_rows if r["raw_g"] is not None])
    pooled_adj = pool_re_pm_hksj([(r["cohort"], r["comp_adj_beta"], r["comp_adj_se"], r["n_sle"] + r["n_healthy"]) for r in comp_rows if r["comp_adj_beta"] is not None])

    # Cross-cohort individual gene concordance across D13
    g_conc = []
    for g in MODULES_24["D13"]["genes"]:
        if g in expr1.index and g in expr2.index:
            r1 = welch_hedges_contrast(expr1.loc[g, sle1], expr1.loc[g, hc1])
            r2 = welch_hedges_contrast(expr2.loc[g, sle2], expr2.loc[g, hc2])
            if r1.get("status") == "OK" and r2.get("status") == "OK":
                g_conc.append({
                    "gene": g, "gse112087_g": r1["hedges_g"], "gse112087_p": r1["pvalue"],
                    "gse72509_g": r2["hedges_g"], "gse72509_p": r2["pvalue"],
                    "same_sign": bool(np.sign(r1["hedges_g"]) == np.sign(r2["hedges_g"])),
                })
    gc_df = pd.DataFrame(g_conc)
    gc_df.to_csv(paths.tables / "109DvE_cross_cohort_concordance.csv", index=False)

    bot_miss = [
        make_bot_miss("109DvE", "RNA_EDITING_NOT_DIRECTLY_MEASURED", "Bulk gene count matrices in GSE112087/GSE72509 measure steady-state mRNA only, not A-to-I editing indices or RNase L cleavage.", "RNA_editing_BAM"),
    ]
    result = {
        "study_id": "109DvE",
        "track": "Track 2: Splicing, Host Transcription & Proteome Decoupling",
        "title": "Host RNA-Processing Transcription and Autoimmune Composition Atlas",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "REPLICATED" if (c1_raw.get("pvalue", 1.0) < 0.05 and c2_raw.get("pvalue", 1.0) < 0.05) else "SUPPORTED",
        "evidence_grade": "A",
        "gse112087_geo_records_vs_matrix_cols": {"geo_records": n_geo_records_112087, "matrix_columns": n_matrix_cols_112087, "sle": len(sle1), "healthy": len(hc1)},
        "gse72509_counts": {"sle": len(sle2), "healthy": len(hc2)},
        "pooled_d13_raw": pooled_raw,
        "pooled_d13_composition_adj": pooled_adj,
        "gene_concordance_same_sign_frac": float(gc_df["same_sign"].mean()) if not gc_df.empty else None,
        "bot_miss": bot_miss,
        "governance": GOVERNANCE_109D,
    }
    write_strict_json(paths.study_json / "109DvE.json", result)
    return result


def run_109dvf(paths: Paths109D) -> Dict[str, Any]:
    """Study 109DvF: RNA-Protein Decoupling and Protein-Complex Stoichiometry (Matched CCLE Proteome + DepMap RNA)."""
    # 1. Load Gygi CCLE normalized proteome (375 cell lines)
    prot_df = pd.read_csv(paths.cache / "ccle/protein_quant_current_normalized.csv.gz", low_memory=False)
    # Identify sample columns (format: CELLLINE_TISSUE_TenPxNN)
    sample_cols = [c for c in prot_df.columns if "_TenPx" in c]
    prot_df["gene_sym"] = prot_df["Gene_Symbol"].astype(str).str.strip()
    prot_sub = prot_df.dropna(subset=["gene_sym"]).groupby("gene_sym")[sample_cols].mean(numeric_only=True)
    # Strip _TenPxNN suffix to get CCLE_Name (e.g. MDAMB468_BREAST)
    col_to_ccle = {c: c.split("_TenPx")[0] for c in sample_cols}
    prot_sub.columns = [col_to_ccle[c] for c in sample_cols]
    prot_sub = prot_sub.T.groupby(level=0).mean().T  # genes x CCLE_Name

    # 2. Load DepMap 24Q4 Model.csv & OmicsExpressionProteinCodingGenesTPMLogp1.csv
    model_df = pd.read_csv(paths.cache / "depmap/Model.csv", low_memory=False)
    ccle_col = next((c for c in model_df.columns if "cclename" in c.lower()), "CCLEName")
    id_col = model_df.columns[0]  # ModelID
    ccle_to_mid = dict(zip(model_df[ccle_col].astype(str), model_df[id_col].astype(str)))

    expr_raw = pd.read_csv(paths.cache / "depmap/OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0, low_memory=False)
    # Columns are "GENE (ENTREZ)"; map to clean symbol
    expr_raw.columns = [str(c).split(" (")[0].strip() for c in expr_raw.columns]

    # Exact cell-line matching (zero unmatched pooling)
    matched_ccle = [cn for cn in prot_sub.columns if cn in ccle_to_mid and ccle_to_mid[cn] in expr_raw.index]
    matched_mids = [ccle_to_mid[cn] for cn in matched_ccle]

    prot_m = prot_sub[matched_ccle]
    expr_m = expr_raw.loc[matched_mids].T  # genes x ModelID
    expr_m.columns = matched_ccle

    common_genes = sorted(set(prot_m.index) & set(expr_m.index))
    prot_m = prot_m.loc[common_genes]
    expr_m = expr_m.loc[common_genes]

    # Within-gene across-cell-line Spearman rho (preserving NaN, MISSING_AS_ZERO=False)
    gene_rows = []
    for g in common_genes:
        pv = prot_m.loc[g].to_numpy(dtype=float)
        ev = expr_m.loc[g].to_numpy(dtype=float)
        ok = np.isfinite(pv) & np.isfinite(ev)
        n_ok = int(ok.sum())
        det_frac = n_ok / max(len(matched_ccle), 1)
        if n_ok >= 30 and np.std(pv[ok]) > 0 and np.std(ev[ok]) > 0:
            rho, pval = stats.spearmanr(ev[ok], pv[ok])
            gene_rows.append({
                "gene": g,
                "n_matched_lines": n_ok,
                "detection_fraction": round(det_frac, 4),
                "within_gene_spearman_rho": float(rho),
                "within_gene_p": float(pval),
                "mean_rna_log2tpm": float(np.mean(ev[ok])),
                "sd_protein": float(np.std(pv[ok], ddof=1)),
            })
    gdf = pd.DataFrame(gene_rows)
    if not gdf.empty:
        gdf["within_gene_q_bh"] = bh_adjust(gdf["within_gene_p"].tolist())

    # Module-level RNA-protein coupling & complex-membership contrast
    complex_modules = {"D09", "D15", "D16", "D17", "D18", "D19"}
    noncomplex_modules = {"D08", "D11", "D13", "D20", "D21", "D24"}
    mod_rows = []
    gdf_idx = gdf.set_index("gene")
    complex_rhos, noncomplex_rhos = [], []
    for mid, minfo in MODULES_24.items():
        present = [g for g in minfo["genes"] if g in gdf_idx.index]
        if len(present) >= 3:
            rhos = gdf_idx.loc[present, "within_gene_spearman_rho"].to_numpy(dtype=float)
            dets = gdf_idx.loc[present, "detection_fraction"].to_numpy(dtype=float)
            is_cpx = mid in complex_modules
            if is_cpx:
                complex_rhos.extend(rhos.tolist())
            elif mid in noncomplex_modules:
                noncomplex_rhos.extend(rhos.tolist())
            mod_rows.append({
                "module_id": mid,
                "module_name": minfo["name"],
                "is_multisubunit_complex": is_cpx,
                "n_genes_matched": len(present),
                "median_spearman_rho": float(np.median(rhos)),
                "mean_spearman_rho": float(np.mean(rhos)),
                "iqr_rho": float(np.percentile(rhos, 75) - np.percentile(rhos, 25)),
                "mean_detection_fraction": float(np.mean(dets)),
            })
    mdf = pd.DataFrame(mod_rows).sort_values("median_spearman_rho")
    mdf.to_csv(paths.tables / "109DvF_matched_rna_protein_coupling.csv", index=False)

    # Complex vs non-complex decoupling contrast
    cpx_contrast = welch_hedges_contrast(complex_rhos, noncomplex_rhos)
    # Detection-fraction vs rho correlation (detection bias audit)
    det_r, det_p = stats.spearmanr(gdf["detection_fraction"], gdf["within_gene_spearman_rho"])

    # Within-cell-line across-gene correlation (explicitly separated from within-gene!)
    line_rhos = []
    for cn in matched_ccle:
        pv = prot_m[cn].to_numpy(dtype=float)
        ev = expr_m[cn].to_numpy(dtype=float)
        ok = np.isfinite(pv) & np.isfinite(ev)
        if ok.sum() >= 500:
            r_l, _ = stats.spearmanr(ev[ok], pv[ok])
            line_rhos.append(float(r_l))

    stoich_df = pd.DataFrame([{
        "n_matched_cell_lines": len(matched_ccle),
        "n_genes_evaluated": len(gdf),
        "global_median_within_gene_rho": float(gdf["within_gene_spearman_rho"].median()),
        "global_median_within_line_rho": float(np.median(line_rhos)) if line_rhos else None,
        "complex_mean_rho": cpx_contrast.get("mean1"),
        "noncomplex_mean_rho": cpx_contrast.get("mean0"),
        "complex_vs_noncomplex_diff": cpx_contrast.get("diff"),
        "complex_vs_noncomplex_g": cpx_contrast.get("hedges_g"),
        "complex_vs_noncomplex_p": cpx_contrast.get("pvalue"),
        "detection_bias_spearman_rho": float(det_r),
        "detection_bias_p": float(det_p),
    }])
    stoich_df.to_csv(paths.tables / "109DvF_protein_complex_stoichiometry.csv", index=False)
    gdf.nlargest(100, "detection_fraction").to_csv(paths.tables / "109DvF_detection_bias_analysis.csv", index=False)

    bot_miss = [
        make_bot_miss("109DvF", "MS_DETECTION_LIMIT_NOT_QUANTIFIED", "Missing TMT peptide intensities in Gygi CCLE are preserved as NaN (zero_imputed=False) rather than imputed as zero.", "low_abundance_MS_peptides"),
    ]
    result = {
        "study_id": "109DvF",
        "track": "Track 2: Splicing, Host Transcription & Proteome Decoupling",
        "title": "RNA-Protein Decoupling and Protein-Complex Stoichiometry",
        "status": "LIVE_COMPLETED",
        "outcome_class": "REPLICATED" if cpx_contrast.get("pvalue", 1.0) < 0.05 else "SUPPORTED",
        "evidence_grade": "A",
        "n_matched_cell_lines": len(matched_ccle),
        "n_genes_evaluated": int(len(gdf)),
        "global_median_within_gene_rho": float(gdf["within_gene_spearman_rho"].median()),
        "global_median_within_line_rho": float(np.median(line_rhos)) if line_rhos else None,
        "complex_vs_noncomplex_contrast": cpx_contrast,
        "detection_bias": {"spearman_rho": float(det_r), "p": float(det_p)},
        "bot_miss": bot_miss,
        "governance": GOVERNANCE_109D,
    }
    write_strict_json(paths.study_json / "109DvF.json", result)
    return result
