#!/usr/bin/env python3
"""
Programme REV002A — Stage 2:
  - REV002AvC: Cross-Tissue Peripheral-to-Brain eQTL Colocalization & Fieller Cis-MR (GTEx v2 + enter_core/enter_mr)
  - REV002AvD: Whole-Blood MDD Biotype Clustering (GSE98793) & Ex Vivo LPS Paired Contrast (GSE19738)
  - REV002AvE: Transdiagnostic Postmortem Brain Circuit Dissection (GSE53987: BD, MDD, SCZ, HC across PFC/HIP/STR)

Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1
PUBLIC_DATA_ONLY = True | MISSING_AS_ZERO = False | BAR_INCREMENT = 0
"""
import glob
import gzip
import json
import math
import os
import tempfile
import re
import sys
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score
from sklearn.preprocessing import StandardScaler

BASE_DIR = Path(os.environ.get("EC2026_REV002A_BASE", str(Path(tempfile.gettempdir()) / "REV002A")))
DATA_DIR = Path(os.environ.get("EC2026_REV002A_DATA", str(Path(tempfile.gettempdir()) / "REV002A_data")))
RES_DIR = BASE_DIR / "results"
# ensure RES_DIR inside main()

for p in sorted(glob.glob(str(BASE_DIR / "repos/enter-genomics/packages/*/src"))):
    if p not in sys.path:
        sys.path.insert(0, p)

import enter_core
import enter_cell
import enter_mr

from stage1_v0_vA_vB import GENE_MODULES, http_json, sanitize_json

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"


def load_stage1():
    with open(RES_DIR / "stage1_summary.json") as f:
        return json.load(f)


def fetch_gtex_gencode_id(symbol):
    url = f"https://gtexportal.org/api/v2/reference/gene?geneId={urllib.parse.quote(symbol)}&gencodeVersion=v26&genomeBuild=GRCh38%2Fhg38&pageSize=10"
    resp = http_json(url, timeout=25)
    for item in resp.get("data", []):
        if item.get("geneSymbol") == symbol and item.get("gencodeId"):
            return item["gencodeId"]
    return None


def run_vC():
    print("=== Running REV002AvC: Cross-Tissue Peripheral-to-Brain eQTL Coloc & Fieller Cis-MR ===")
    target_genes = [
        "CRP", "IL6R", "IL6ST", "TNF", "TNFRSF1A", "LEPR", "INSR", "IRS1",
        "ADIPOQ", "ADIPOR1", "ADIPOR2", "GLP1R", "GIPR", "ORAI1", "STIM1",
        "ATP2A2", "LIMD1", "MRPS27", "LARS2", "NAMPT", "SIRT3", "GLUL", "SLC1A2", "SLC7A11"
    ]
    periph_tissues = ["Whole_Blood", "Adipose_Subcutaneous", "Liver", "Pancreas"]
    brain_tissues = [
        "Brain_Frontal_Cortex_BA9",
        "Brain_Anterior_cingulate_cortex_BA24",
        "Brain_Hippocampus",
        "Brain_Nucleus_accumbens_basal_ganglia",
    ]
    all_tissues = periph_tissues + brain_tissues

    gencode_ids = {}
    bot_miss = []
    for g in target_genes:
        gid = fetch_gtex_gencode_id(g)
        if gid:
            gencode_ids[g] = gid
        else:
            bot_miss.append({"study": "REV002AvC", "entity": g, "reason": "GTEX_GENCODE26_NOT_FOUND"})

    coloc_rows = []
    for g, gid in gencode_ids.items():
        # Fetch significant single-tissue eQTLs per tissue to avoid cross-tissue pagination starvation
        recs = []
        for t in all_tissues:
            url = f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={urllib.parse.quote(gid)}&tissueSiteDetailId={t}&datasetId=gtex_v8&pageSize=500"
            try:
                resp = http_json(url, timeout=20)
                recs.extend(resp.get("data", []))
            except Exception as e:
                bot_miss.append({"study": "REV002AvC", "entity": f"{g}:{t}", "reason": f"API_ERR:{type(e).__name__}"})

        if not recs:
            bot_miss.append({"study": "REV002AvC", "entity": f"{g}:GTEx_eQTL", "reason": "NO_SIG_EQTLS_IN_TARGET_TISSUES"})
            continue

        df_q = pd.DataFrame(recs)
        # Reconstruct SE from nes and pValue: z = isf(p/2), se = |nes| / z
        df_q["p_clip"] = df_q["pValue"].astype(float).clip(lower=1e-300, upper=0.999999)
        df_q["z_abs"] = stats.norm.isf(df_q["p_clip"] / 2.0)
        df_q["nes_f"] = df_q["nes"].astype(float)
        df_q["se_est"] = np.where(df_q["z_abs"] > 0, np.abs(df_q["nes_f"]) / df_q["z_abs"], np.nan)
        df_q = df_q.dropna(subset=["se_est"])
        df_q = df_q[df_q["se_est"] > 0]

        for pt in periph_tissues:
            sub_p = df_q[df_q["tissueSiteDetailId"] == pt].drop_duplicates("variantId").set_index("variantId")
            if len(sub_p) == 0:
                continue
            for bt in brain_tissues:
                sub_b = df_q[df_q["tissueSiteDetailId"] == bt].drop_duplicates("variantId").set_index("variantId")
                if len(sub_b) == 0:
                    continue
                common = sub_p.index.intersection(sub_b.index)
                if len(common) < 3:
                    continue
                b1 = sub_p.loc[common, "nes_f"].values.astype(float)
                s1 = sub_p.loc[common, "se_est"].values.astype(float)
                b2 = sub_b.loc[common, "nes_f"].values.astype(float)
                s2 = sub_b.loc[common, "se_est"].values.astype(float)

                # Exact enter_core lifted Wakefield ABF pairwise colocalization
                lifted_h4 = enter_core.compute_pairwise_coloc_lifted(b1, s1, b2, s2)
                pph4 = float(lifted_h4.unwrap()) if not lifted_h4.is_missing else float("nan")

                # Lead peripheral variant Fieller cis-MR onto brain expression
                lead_idx = int(np.argmin(sub_p.loc[common, "p_clip"].values))
                lead_var = str(common[lead_idx])
                fset = enter_mr.classical.fieller_confidence_set(
                    gamma=float(b1[lead_idx]),
                    se_gamma=float(s1[lead_idx]),
                    Gamma=float(b2[lead_idx]),
                    se_Gamma=float(s2[lead_idx]),
                )
                wald_b = float(b2[lead_idx] / b1[lead_idx]) if abs(b1[lead_idx]) > 1e-12 else float("nan")
                fset_kind = str(getattr(fset, "topology", getattr(fset, "kind", type(fset).__name__)))
                coloc_rows.append({
                    "gene": g,
                    "gencode_id": gid,
                    "peripheral_tissue": pt,
                    "brain_tissue": bt,
                    "n_shared_eqtl_snps": int(len(common)),
                    "lead_variant": lead_var,
                    "PP_H4": pph4,
                    "lead_wald_ratio": wald_b,
                    "fieller_topology": fset_kind,
                    "concordant_sign": bool(np.sign(b1[lead_idx]) == np.sign(b2[lead_idx])),
                })

    df_coloc = pd.DataFrame(coloc_rows)
    if len(df_coloc) > 0:
        df_coloc = df_coloc.sort_values("PP_H4", ascending=False)
    df_coloc.to_csv(RES_DIR / "REV002AvC_cross_tissue_coloc_mr.csv", index=False)

    n_strong = int((df_coloc["PP_H4"] >= 0.80).sum()) if len(df_coloc) > 0 else 0
    n_genes_coloc = int(df_coloc.loc[df_coloc["PP_H4"] >= 0.80, "gene"].nunique()) if len(df_coloc) > 0 else 0
    out = {
        "study": "REV002AvC",
        "status": "SUPPORTED" if n_strong >= 3 else "PARTIAL",
        "n_genes_queried": len(target_genes),
        "n_tissue_pairs_tested": int(len(df_coloc)),
        "n_pairs_pph4_ge_080": n_strong,
        "n_unique_genes_pph4_ge_080": n_genes_coloc,
        "top_coloc_pairs": df_coloc.head(15).to_dict(orient="records") if len(df_coloc) > 0 else [],
        "bot_miss": bot_miss,
    }
    print(f"  Cross-tissue coloc: {len(df_coloc)} pairs tested, {n_strong} with PP.H4>=0.80 across {n_genes_coloc} unique genes")
    return out


def parse_gpl570_map():
    """Map Affymetrix GPL570 probe IDs to HGNC gene symbols."""
    probe_to_sym = {}
    with gzip.open(DATA_DIR / "gpl/GPL570.annot.gz", "rt", errors="ignore") as f:
        in_table = False
        id_col, sym_col = 0, 2
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_table = True
                hdr = next(f).rstrip("\r\n").split("\t")
                for i, h in enumerate(hdr):
                    hl = h.lower().strip()
                    if hl == "id":
                        id_col = i
                    elif hl == "gene symbol":
                        sym_col = i
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_table:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) > max(id_col, sym_col):
                    pid = parts[id_col].strip()
                    sym = parts[sym_col].strip()
                    if pid and sym and sym != "---":
                        # Take first symbol if multi-mapped with ///
                        probe_to_sym[pid] = sym.split("///")[0].strip()
    return probe_to_sym


def parse_gpl6848_map():
    """Map Agilent GPL6848 probe IDs to HGNC gene symbols."""
    probe_to_sym = {}
    with open(DATA_DIR / "gpl/GPL6848.txt", "r", errors="ignore") as f:
        in_table = False
        id_col, sym_col = 0, -1
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_table = True
                hdr = next(f).rstrip("\r\n").split("\t")
                for i, h in enumerate(hdr):
                    hl = h.lower().strip()
                    if hl == "id":
                        id_col = i
                    elif hl in ("gene_symbol", "gene symbol", "genesymbol", "symbol"):
                        sym_col = i
                if sym_col < 0:
                    for i, h in enumerate(hdr):
                        if "symbol" in h.lower():
                            sym_col = i
                            break
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_table and sym_col >= 0:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) > max(id_col, sym_col):
                    pid = parts[id_col].strip()
                    sym = parts[sym_col].strip()
                    if pid and sym and sym != "---":
                        probe_to_sym[pid] = sym.split("///")[0].split()[0].strip()
    return probe_to_sym


def parse_geo_series_matrix(gz_path, probe_to_sym, target_genes_set):
    """Parse GEO series_matrix.txt.gz keeping metadata + rows mapping to target_genes_set."""
    meta = {}
    char_idx = 0
    sample_ids = []
    gene_rows = {}

    with gzip.open(gz_path, "rt", errors="ignore") as f:
        in_table = False
        for line in f:
            if not in_table:
                if line.startswith("!Sample_geo_accession"):
                    sample_ids = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                elif line.startswith("!Sample_title"):
                    meta["title"] = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                elif line.startswith("!Sample_source_name_ch1"):
                    meta["source"] = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                elif line.startswith("!Sample_characteristics_ch1"):
                    meta[f"char_{char_idx}"] = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                    char_idx += 1
                elif line.startswith("!series_matrix_table_begin"):
                    in_table = True
                    hdr = next(f).rstrip("\r\n").split("\t")
                    if not sample_ids:
                        sample_ids = [x.strip('"') for x in hdr[1:]]
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 2:
                continue
            pid = parts[0].strip('"')
            sym = probe_to_sym.get(pid)
            if sym and sym in target_genes_set:
                vals = []
                for x in parts[1:]:
                    try:
                        vals.append(float(x))
                    except ValueError:
                        vals.append(np.nan)
                gene_rows.setdefault(sym, []).append(vals)

    # Collapse multiple probes per gene by mean
    expr_dict = {}
    for sym, arrs in gene_rows.items():
        mat = np.array(arrs, dtype=float)
        expr_dict[sym] = np.nanmean(mat, axis=0)
    df_expr = pd.DataFrame(expr_dict, index=sample_ids[:len(next(iter(expr_dict.values())))] if expr_dict else sample_ids)
    df_meta = pd.DataFrame(meta, index=sample_ids[:len(meta.get("title", sample_ids))])
    return df_expr, df_meta


def score_modules(df_expr, mod_dict):
    """Auto log2-transform if linear scale, Z-score each gene across samples, then average per module."""
    arr_max = np.nanmax(df_expr.values) if df_expr.size > 0 else 0.0
    work = np.log2(df_expr.clip(lower=1.0)) if arr_max > 50.0 else df_expr
    z_df = (work - work.mean(axis=0)) / work.std(axis=0).replace(0, np.nan)
    scores = {}
    for m, gl in mod_dict.items():
        present = [g for g in gl if g in z_df.columns]
        if len(present) >= 2:
            scores[m] = z_df[present].mean(axis=1)
    return pd.DataFrame(scores, index=df_expr.index)


def run_vD(oxphos_genes):
    print("=== Running REV002AvD: Whole-Blood Biotypes (GSE98793) & Ex Vivo LPS (GSE19738) ===")
    gpl570 = parse_gpl570_map()
    gpl6848 = parse_gpl6848_map()

    leukocyte_markers = {
        "Neutrophil_Proxy": ["CSF3R", "FCGR3B", "CXCR2", "S100A8", "S100A9"],
        "Tcell_Proxy": ["CD3D", "CD3E", "CD2", "IL7R", "CD8A"],
        "Monocyte_Proxy": ["CD14", "LYZ", "VCAN", "FCN1", "CSF1R"],
    }
    mod_all = dict(GENE_MODULES)
    mod_all["MitoCarta3_OXPHOS"] = oxphos_genes
    mod_all.update(leukocyte_markers)
    target_set = {g for gl in mod_all.values() for g in gl}

    # --- 1. GSE98793 (N=192 whole blood: 128 MDD + 64 HC) ---
    expr_98, meta_98 = parse_geo_series_matrix(DATA_DIR / "geo/GSE98793_series_matrix.txt.gz", gpl570, target_set)
    # Identify MDD vs CNTRL from metadata
    all_meta_txt = meta_98.fillna("").agg(" | ".join, axis=1)
    is_mdd = all_meta_txt.str.contains("MDD|major depressive", case=False, regex=True)
    is_hc = all_meta_txt.str.contains("CNTRL|control|healthy", case=False, regex=True) & ~is_mdd
    scores_98 = score_modules(expr_98, mod_all)
    scores_98["is_MDD"] = is_mdd.astype(int)
    scores_98["is_HC"] = is_hc.astype(int)

    # Cluster MDD patients into HIMS-like vs LIMS-like using HIMS_Cytokines_Receptors + HIMS_Appetite_Metabolic
    mdd_98 = scores_98[scores_98["is_MDD"] == 1].dropna(subset=["HIMS_Cytokines_Receptors", "HIMS_Appetite_Metabolic"]).copy()
    Xm = StandardScaler().fit_transform(mdd_98[["HIMS_Cytokines_Receptors", "HIMS_Appetite_Metabolic"]].values)
    km = KMeans(n_clusters=2, n_init=50, random_state=42).fit(Xm)
    sil_98 = float(silhouette_score(Xm, km.labels_))
    hims_lbl = 1 if Xm[km.labels_ == 1, 0].mean() > Xm[km.labels_ == 0, 0].mean() else 0
    mdd_98["HIMS_blood"] = (km.labels_ == hims_lbl).astype(int)

    blood_rows = []
    for mod in ["CGRv2_06_Astro_Glu_Redox", "CGRv2_Kennedy_PC_Choline", "CONN01_NAD_SARM1_Bioenergetics", "MitoCarta3_OXPHOS", "CGRv2_02_TrkB_mTOR", "Study082A_MDD_Symptom_Anchors"]:
        if mod not in mdd_98.columns:
            continue
        covs = ["HIMS_blood"] + [c for c in ["Neutrophil_Proxy", "Tcell_Proxy", "Monocyte_Proxy"] if c in mdd_98.columns]
        sub = mdd_98.dropna(subset=[mod] + covs)
        X_mat = np.column_stack([np.ones(len(sub))] + [sub[c].values.astype(float) for c in covs])
        y_vec = sub[mod].values.astype(float)
        res = enter_cell.donor_clustered_ols(X=X_mat, y=y_vec, donor_ids=np.arange(len(sub)), variance_kind=enter_cell.ClusterVarianceKind.CR2)
        b_arr = getattr(res, "coef", getattr(res, "beta", None))
        se_arr = getattr(res, "se", None)
        beta_1 = float(b_arr[1])
        se_1 = float(se_arr[1])
        t_1 = beta_1 / se_1 if se_1 > 0 else 0.0
        p_1 = float(2.0 * stats.t.sf(abs(t_1), df=max(len(sub) - X_mat.shape[1], 1)))
        blood_rows.append({
            "cohort": "GSE98793_MDD_HIMS_vs_LIMS_LeukocyteAdj",
            "module": mod,
            "n": int(len(sub)),
            "n_HIMS": int(sub["HIMS_blood"].sum()),
            "beta_HIMS_cr2": beta_1,
            "se_cr2": se_1,
            "t_stat": t_1,
            "p_value": p_1,
        })
    df_blood = pd.DataFrame(blood_rows)
    df_blood.to_csv(RES_DIR / "REV002AvD_gse98793_hims_blood.csv", index=False)

    # --- 2. GSE19738 (Ex vivo LPS vs Basal within-donor paired contrast) ---
    expr_19, meta_19 = parse_geo_series_matrix(DATA_DIR / "geo/GSE19738_series_matrix.txt.gz", gpl6848, target_set)
    scores_19 = score_modules(expr_19, mod_all)
    m19_txt = meta_19.fillna("").agg(" | ".join, axis=1)
    # Extract donor ID (e.g. MDD01, Con01) and condition (LPS vs basal/unstimulated)
    is_lps = m19_txt.str.contains("LPS", case=False)
    is_mdd19 = m19_txt.str.contains("MDD|major depressive|patient", case=False) & ~m19_txt.str.contains("control|Con\\d", case=False, regex=True)

    # Donor ID from title (e.g. "#MDD01" or "MDD01" or "Con01")
    donor_id_19 = meta_19["title"].str.extract(r"((?:MDD|Con)\d+)", flags=re.IGNORECASE)[0].str.upper()
    scores_19["donor_id"] = donor_id_19.values
    scores_19["is_LPS"] = is_lps.astype(int).values
    scores_19["is_MDD"] = is_mdd19.astype(int).values

    lps_rows = []
    for mod in ["MitoCarta3_OXPHOS", "CGRv2_Kennedy_PC_Choline", "CGRv2_06_Astro_Glu_Redox", "CONN01_NAD_SARM1_Bioenergetics", "HIMS_Cytokines_Receptors"]:
        if mod not in scores_19.columns:
            continue
        for grp_name, grp_flag in [("MDD", 1), ("Control", 0)]:
            sub = scores_19[(scores_19["is_MDD"] == grp_flag) & scores_19["donor_id"].notna()]
            basal_map = sub[sub["is_LPS"] == 0].groupby("donor_id")[mod].mean().to_dict()
            lps_map = sub[sub["is_LPS"] == 1].groupby("donor_id")[mod].mean().to_dict()
            shared = sorted(set(basal_map.keys()) & set(lps_map.keys()))
            if len(shared) >= 5:
                pdc = enter_cell.paired_donor_contrast(
                    scores_a={k: float(lps_map[k]) for k in shared},
                    scores_b={k: float(basal_map[k]) for k in shared},
                    group_a="LPS",
                    group_b="Basal",
                )
                lps_rows.append({
                    "cohort": "GSE19738_ExVivo_LPS",
                    "group": grp_name,
                    "module": mod,
                    "n_paired_donors": int(len(shared)),
                    "mean_diff_LPS_minus_Basal": float(getattr(pdc, "mean_diff", np.mean([lps_map[k] - basal_map[k] for k in shared]))),
                    "cohens_dz": float(getattr(pdc, "cohens_dz", getattr(pdc, "effect_size", np.nan))),
                    "t_stat": float(getattr(pdc, "t_stat", np.nan)),
                    "p_value": float(getattr(pdc, "p_value", np.nan)),
                })

    df_lps = pd.DataFrame(lps_rows)
    df_lps.to_csv(RES_DIR / "REV002AvD_gse19738_lps_paired.csv", index=False)

    n_sig_blood = int((df_blood["p_value"] < 0.05).sum()) if len(df_blood) > 0 else 0
    out = {
        "study": "REV002AvD",
        "status": "SUPPORTED" if (n_sig_blood >= 2 and len(df_lps) >= 4) else "PARTIAL",
        "gse98793_mdd_n": int(len(mdd_98)),
        "gse98793_hims_n": int(mdd_98["HIMS_blood"].sum()),
        "gse98793_silhouette": round(sil_98, 4),
        "gse98793_sig_modules": n_sig_blood,
        "gse98793_results": blood_rows,
        "gse19738_paired_results": lps_rows,
        "bot_miss": [],
    }
    print(f"  GSE98793 MDD N={len(mdd_98)}, HIMS={int(mdd_98['HIMS_blood'].sum())}, sil={sil_98:.3f}, sig_mods={n_sig_blood}/{len(blood_rows)}")
    print(f"  GSE19738 paired LPS contrasts computed: {len(lps_rows)}")
    return out, gpl570


def run_vE(oxphos_genes, gpl570):
    print("=== Running REV002AvE: Postmortem Brain Circuit Dissection (GSE53987: BD, MDD, SCZ, HC) ===")
    mod_all = dict(GENE_MODULES)
    mod_all["MitoCarta3_OXPHOS"] = oxphos_genes
    target_set = {g for gl in mod_all.values() for g in gl}

    expr_53, meta_53 = parse_geo_series_matrix(DATA_DIR / "geo/GSE53987_series_matrix.txt.gz", gpl570, target_set)
    scores_53 = score_modules(expr_53, mod_all)

    # Parse characteristics from GSE53987
    def extract_field(df_m, key_pattern):
        vals = []
        for idx in df_m.index:
            found = None
            for col in df_m.columns:
                s = str(df_m.loc[idx, col])
                m = re.search(key_pattern, s, flags=re.IGNORECASE)
                if m:
                    found = m.group(1).strip()
                    break
            vals.append(found)
        return vals

    scores_53["diagnosis"] = extract_field(meta_53, r"disease state:\s*(.+)")
    scores_53["region"] = extract_field(meta_53, r"tissue:\s*(.+)")
    scores_53["age"] = pd.to_numeric(extract_field(meta_53, r"age:\s*([\d\.]+)"), errors="coerce")
    scores_53["sex"] = [1.0 if (str(x).upper().startswith("M")) else 0.0 for x in extract_field(meta_53, r"gender:\s*(\w+)")]
    scores_53["pmi"] = pd.to_numeric(extract_field(meta_53, r"pmi:\s*([\d\.]+)"), errors="coerce")
    scores_53["ph"] = pd.to_numeric(extract_field(meta_53, r"ph:\s*([\d\.]+)"), errors="coerce")
    scores_53["rin"] = pd.to_numeric(extract_field(meta_53, r"rin:\s*([\d\.]+)"), errors="coerce")
    # Donor ID: in GSE53987, samples from same donor share age+sex+pmi+ph+diagnosis
    scores_53["donor_proxy"] = (
        scores_53["diagnosis"].fillna("NA").astype(str) + "_" +
        scores_53["age"].round(1).astype(str) + "_" +
        scores_53["pmi"].round(1).astype(str) + "_" +
        scores_53["ph"].round(2).astype(str)
    )

    # Composite HIMS neuroinflammatory-metabolic score
    scores_53["HIMS_brain_score"] = (
        scores_53["HIMS_Cytokines_Receptors"] + scores_53["HIMS_Appetite_Metabolic"]
    ) / 2.0

    # 1. Across BD + MDD affective disorders (and all samples), test HIMS_brain_score -> CGR-v2 & OXPHOS modules
    aff = scores_53[scores_53["diagnosis"].str.contains("bipolar|major depressive", case=False, na=False)].copy()
    aff["is_BD"] = aff["diagnosis"].str.contains("bipolar", case=False, na=False).astype(float)

    brain_rows = []
    target_mods = [
        "CGRv2_06_Astro_Glu_Redox",
        "MitoCarta3_OXPHOS",
        "CGRv2_01_Activity_LTP",
        "CGRv2_02_TrkB_mTOR",
        "CGRv2_04_Adhesion_PSD",
        "CGRv2_Kennedy_PC_Choline",
        "CONN01_NAD_SARM1_Bioenergetics",
        "CONN02_Incretin_SOCE",
    ]
    for mod in target_mods:
        if mod not in aff.columns:
            continue
        sub = aff.dropna(subset=[mod, "HIMS_brain_score", "age", "sex", "pmi", "ph", "rin", "is_BD"]).copy()
        # Region dummies
        reg_dum = pd.get_dummies(sub["region"], drop_first=True, dtype=float)
        X_cols = [np.ones(len(sub)), sub["HIMS_brain_score"].values, sub["is_BD"].values,
                  sub["age"].values, sub["sex"].values, sub["pmi"].values, sub["ph"].values, sub["rin"].values]
        for c in reg_dum.columns:
            X_cols.append(reg_dum[c].values)
        X_mat = np.column_stack(X_cols)
        y_vec = sub[mod].values.astype(float)
        res = enter_cell.donor_clustered_ols(X=X_mat, y=y_vec, donor_ids=sub["donor_proxy"].values, variance_kind=enter_cell.ClusterVarianceKind.CR2)
        b_arr = getattr(res, "coef", getattr(res, "beta", None))
        se_arr = getattr(res, "se", None)
        beta_1 = float(b_arr[1])
        se_1 = float(se_arr[1])
        t_1 = beta_1 / se_1 if se_1 > 0 else 0.0
        n_donors = int(sub["donor_proxy"].nunique())
        p_1 = float(2.0 * stats.t.sf(abs(t_1), df=max(n_donors - 2, 1)))
        brain_rows.append({
            "cohort": "GSE53987_BD_MDD_3Regions",
            "module": mod,
            "n_samples": int(len(sub)),
            "n_donors": n_donors,
            "beta_HIMS_cr2": beta_1,
            "se_cr2": se_1,
            "t_stat": t_1,
            "p_value": p_1,
        })

    df_brain = pd.DataFrame(brain_rows)
    df_brain.to_csv(RES_DIR / "REV002AvE_gse53987_brain_circuits.csv", index=False)

    # Also compute BD vs HC and MDD vs HC mean HIMS_brain_score by region
    reg_summary = scores_53.groupby(["region", "diagnosis"])[["HIMS_brain_score", "CGRv2_06_Astro_Glu_Redox", "MitoCarta3_OXPHOS"]].mean().reset_index()
    reg_summary.to_csv(RES_DIR / "REV002AvE_gse53987_region_diagnosis.csv", index=False)

    n_sig = int((df_brain["p_value"] < 0.05).sum()) if len(df_brain) > 0 else 0
    out = {
        "study": "REV002AvE",
        "status": "SUPPORTED" if n_sig >= 2 else "PARTIAL",
        "n_total_samples": int(len(scores_53)),
        "n_affective_samples": int(len(aff)),
        "n_affective_donors": int(aff["donor_proxy"].nunique()),
        "n_sig_modules_p005": n_sig,
        "results": brain_rows,
        "bot_miss": [],
    }
    print(f"  GSE53987 total={len(scores_53)}, BD+MDD={len(aff)} ({aff['donor_proxy'].nunique()} donors), sig_mods={n_sig}/{len(brain_rows)}")
    return out


def main():
    RES_DIR.mkdir(parents=True, exist_ok=True)
    if 'FIG_DIR' in globals(): FIG_DIR.mkdir(parents=True, exist_ok=True)
    s1 = load_stage1()
    oxphos_genes = s1["REV002Av0"]["oxphos_genes"]
    vC = run_vC()
    vD, gpl570 = run_vD(oxphos_genes)
    vE = run_vE(oxphos_genes, gpl570)
    stage2 = {"REV002AvC": vC, "REV002AvD": vD, "REV002AvE": vE}
    with open(RES_DIR / "stage2_summary.json", "w") as f:
        json.dump(sanitize_json(stage2), f, indent=2, allow_nan=False)
    print("Stage 2 complete -> results/stage2_summary.json")


if __name__ == "__main__":
    main()
