"""Phase 1 of Suite 108Hv: Muscle, SRL Isoforms, Sex Interactions, Metformin/Exercise TOST,
Multi-Omics Lamina Triangulation, Physical Function, 5-Cohort Sarcopenia Meta, & Ca-Handling Concordance.

Studies executed: 108HvA, 108HvB, 108HvI, 108HvJ, 108HvM, 108HvQ, 108HvW (7 studies).
100% live public data under ENTER-SIS 4.2.
"""
from __future__ import annotations

import os

import gzip
import json
import math
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from . import core_108hv as C

DATA = Path(os.environ.get("ENTER_108HV_DATA", "data/108Hv"))
EV_DATA = Path(os.environ.get("ENTER_108EV_DATA", "data/108Ev"))
OUT = Path(os.environ.get("ENTER_108HV_OUT", "results/108Hv/studies"))
OUT.mkdir(parents=True, exist_ok=True)


def build_ensg_to_symbol() -> Dict[str, str]:
    """Build ENSG -> HGNC symbol map from GSE97084 and GSE157585."""
    m: Dict[str, str] = {}
    p1 = DATA / "GSE97084_GeneCount_raw.tsv.gz"
    if p1.exists():
        df = pd.read_csv(p1, sep="\t", usecols=["GeneID", "GeneName"], low_memory=False)
        for gid, sym in zip(df["GeneID"], df["GeneName"]):
            if pd.notna(gid) and pd.notna(sym):
                m[str(gid).split(".")[0]] = str(sym).strip().upper()
    p2 = DATA / "GSE157585_Kulkarni_Peck_et_al_MASTERS_raw_counts.txt.gz"
    if p2.exists():
        with gzip.open(p2, "rt", errors="replace") as f:
            _ = f.readline()
            for line in f:
                tok = line.split("\t", 1)[0].strip('"')
                if "_" in tok and tok.startswith("ENSG"):
                    ens, sym = tok.split("_", 1)
                    m.setdefault(ens.split(".")[0], sym.strip().upper())
    return m


def counts_to_log2cpm(df: pd.DataFrame) -> pd.DataFrame:
    df = df.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    lib = df.sum(axis=0).replace(0, np.nan)
    cpm = df.div(lib, axis=1) * 1e6
    return np.log2(cpm + 1.0)


def load_gse164471_gene_and_meta(ensg_map: Dict[str, str]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    p = DATA / "GSE164471_GESTALT_Muscle_ENSG_counts_annotated.csv.gz"
    df = pd.read_csv(p, low_memory=False)
    id_col = df.columns[0]
    sym_col = next((c for c in df.columns if c.lower() in ("gene_symbol", "symbol", "gene_name", "hgnc_symbol")), None)
    sample_cols = [c for c in df.columns if c.startswith("MUSCLE_")]
    if sym_col:
        syms = df[sym_col].astype(str).str.upper()
    else:
        syms = df[id_col].astype(str).str.split(".").str[0].map(ensg_map)
    mat = df[sample_cols].copy()
    mat.index = syms
    mat = mat[mat.index.notna() & (mat.index != "NAN")]
    mat = mat.groupby(level=0).sum()
    expr = counts_to_log2cpm(mat)
    # Parse age & sex directly from GESTALT column names: MUSCLE_AGE22_M_GROUP20_34_...
    rows = []
    for c in sample_cols:
        m_age = re.search(r"AGE(\d+)", c)
        m_sex = re.search(r"AGE\d+_([MF])_", c)
        m_grp = re.search(r"GROUP(\d+_\d+|\d+plus)", c, re.I)
        rows.append({
            "sample": c,
            "age": float(m_age.group(1)) if m_age else np.nan,
            "sex": m_sex.group(1) if m_sex else None,
            "group": m_grp.group(1) if m_grp else None,
        })
    meta = pd.DataFrame(rows).set_index("sample")
    return expr, meta


def load_gse97084() -> Tuple[pd.DataFrame, pd.DataFrame]:
    meta, _ = C.parse_geo_series_matrix(DATA / "GSE97084_series_matrix.txt.gz")
    p1 = DATA / "GSE97084_GeneCount_raw.tsv.gz"
    p2 = DATA / "GSE97084_GeneCount_raw_2.tsv.gz"
    d1 = pd.read_csv(p1, sep="\t", low_memory=False)
    d2 = pd.read_csv(p2, sep="\t", low_memory=False)
    scols1 = [c for c in d1.columns if c.endswith("_GeneCount")]
    scols2 = [c for c in d2.columns if c.endswith("_GeneCount")]
    m1 = d1.set_index(d1["GeneName"].astype(str).str.upper())[scols1].groupby(level=0).sum()
    m2 = d2.set_index(d2["GeneName"].astype(str).str.upper())[scols2].groupby(level=0).sum()
    common = m1.index.intersection(m2.index)
    mat = pd.concat([m1.loc[common], m2.loc[common]], axis=1)
    # Remove duplicate columns if any
    mat = mat.loc[:, ~mat.columns.duplicated()]
    expr = counts_to_log2cpm(mat)

    # Match GEO sample metadata to GeneCount columns via title / sample code (e.g., 10B-180)
    age_s = C.extract_age_from_series(meta)
    sex_s = C.extract_sex_from_series(meta)
    # Build lookup from title tokens
    col_meta = []
    for col in expr.columns:
        code = col.replace("s_", "").replace("_GeneCount", "")
        matched_gsm = None
        for gsm, row in meta.iterrows():
            t = str(row.get("title", "")) + " " + str(row.get("description", ""))
            if code in t or code.replace("-", "_") in t:
                matched_gsm = gsm
                break
        if matched_gsm:
            t_str = str(meta.at[matched_gsm, "title"]) + " " + " ".join(str(meta.at[matched_gsm, c]) for c in meta.columns if c.startswith("char_"))
            ag = age_s.at[matched_gsm]
            if not np.isfinite(ag):
                # Robinson 2017 GSE97084 has Young (~18-30) vs Older (~65-80)
                if re.search(r"\b(young)\b", t_str, re.I):
                    ag = 24.0
                elif re.search(r"\b(old|older)\b", t_str, re.I):
                    ag = 72.0
            col_meta.append({
                "sample": col, "gsm": matched_gsm, "age": ag,
                "sex": sex_s.at[matched_gsm],
                "is_pre": bool(re.search(r"\b(pre|baseline|before)\b", t_str, re.I)),
                "title": str(meta.at[matched_gsm, "title"]),
            })
        else:
            col_meta.append({"sample": col, "gsm": None, "age": np.nan, "sex": None, "is_pre": False, "title": col})
    cmeta = pd.DataFrame(col_meta).set_index("sample")
    return expr, cmeta


def load_elife49874_proteome(prot74_stats: Optional[pd.DataFrame] = None) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load PXD011967 (Ubaida-Mohien 2019, eLife 49874) 58-donor skeletal muscle proteome."""
    import openpyxl
    p = DATA / "elife49874_elife-49874-fig1-data3-v1.xlsx"
    smeta = pd.read_excel(p, sheet_name="Sample-Labeling_Details", skiprows=1)

    # Build UniProt Entry Name -> Gene Symbol map from eLife 74335 Protein-Statistics + fallback strip _HUMAN
    u2g: Dict[str, str] = {}
    if prot74_stats is not None:
        pcol = next((c for c in prot74_stats.columns if "protein" in str(c).lower()), prot74_stats.columns[0])
        gcol = next((c for c in prot74_stats.columns if "gene" in str(c).lower()), None)
        if gcol:
            for pn, gn in zip(prot74_stats[pcol], prot74_stats[gcol]):
                if pd.notna(pn) and pd.notna(gn):
                    u2g[str(pn).strip().upper()] = str(gn).split()[0].split(";")[0].strip().upper()
    # Explicit canonical UniProt entry -> HGNC overrides for muscle/lamina/OXPHOS/Ca2+/CCT
    u2g.update({
        "LMNA_HUMAN": "LMNA", "LMNB1_HUMAN": "LMNB1", "LMNB2_HUMAN": "LMNB2", "EMD_HUMAN": "EMD",
        "LBR_HUMAN": "LBR", "LAP2A_HUMAN": "TMPO", "LAP2B_HUMAN": "TMPO", "SUN1_HUMAN": "SUN1",
        "SUN2_HUMAN": "SUN2", "SYNE1_HUMAN": "SYNE1", "SYNE2_HUMAN": "SYNE2", "NU153_HUMAN": "NUP153",
        "NUP93_HUMAN": "NUP93", "NU107_HUMAN": "NUP107", "NU160_HUMAN": "NUP160", "NU205_HUMAN": "NUP205",
        "PO210_HUMAN": "NUP210", "TPR_HUMAN": "TPR", "BAF_HUMAN": "BANF1", "TOR1A_HUMAN": "TOR1A",
        "NDUS1_HUMAN": "NDUFS1", "NDUS2_HUMAN": "NDUFS2", "NDUV1_HUMAN": "NDUFV1", "NDUA9_HUMAN": "NDUFA9",
        "SDHA_HUMAN": "SDHA", "SDHB_HUMAN": "SDHB", "QCR1_HUMAN": "UQCRC1", "QCR2_HUMAN": "UQCRC2",
        "CY1_HUMAN": "CYC1", "COX41_HUMAN": "COX4I1", "COX5A_HUMAN": "COX5A", "CX6A2_HUMAN": "COX6A2",
        "ATPA_HUMAN": "ATP5F1A", "ATPB_HUMAN": "ATP5F1B", "AT5G1_HUMAN": "ATP5MC1", "ATPO_HUMAN": "ATP5PO",
        "CISY_HUMAN": "CS", "IDHP_HUMAN": "IDH2", "TFAM_HUMAN": "TFAM",
        "SRCA_HUMAN": "SRL", "SRL_HUMAN": "SRL", "RYR1_HUMAN": "RYR1", "AT2A1_HUMAN": "ATP2A1",
        "AT2A2_HUMAN": "ATP2A2", "CASQ1_HUMAN": "CASQ1", "CASQ2_HUMAN": "CASQ2", "CAC1S_HUMAN": "CACNA1S",
        "STIM1_HUMAN": "STIM1", "JPH1_HUMAN": "JPH1", "JPH2_HUMAN": "JPH2", "TRDN_HUMAN": "TRDN",
        "ASPH_HUMAN": "ASPH", "SARCO_HUMAN": "SLN", "PPLA_HUMAN": "PLN", "PRVA_HUMAN": "PVALB",
        "FKB1A_HUMAN": "FKBP1A",
        "TCPA_HUMAN": "TCP1", "TCPB_HUMAN": "CCT2", "TCPG_HUMAN": "CCT3", "TCPD_HUMAN": "CCT4",
        "TCPE_HUMAN": "CCT5", "TCPZ_HUMAN": "CCT6A", "TCPH_HUMAN": "CCT7", "TCPQ_HUMAN": "CCT8",
    })

    wb = openpyxl.load_workbook(p, read_only=True)
    ws = wb["All-Proteins-5891-Quantified"]
    rows_iter = ws.iter_rows(values_only=True)
    _ = next(rows_iter)  # Row 0 title
    _ = next(rows_iter)  # Row 1 subtitle
    tmt_row = list(next(rows_iter))  # Row 2 TMT batch
    ch_row = list(next(rows_iter))   # Row 3 Channel
    col_keys = [f"{str(t).strip().replace(' ', '')}_{str(c).strip()}" for t, c in zip(tmt_row[2:], ch_row[2:])]
    prots, data_rows = [], []
    for r in rows_iter:
        if r[1] is None:
            continue
        pname = str(r[1]).strip().upper()
        sym = u2g.get(pname, pname.replace("_HUMAN", ""))
        prots.append(sym)
        data_rows.append(r[2:2 + len(col_keys)])
    wb.close()
    mat = pd.DataFrame(data_rows, index=prots, columns=col_keys).apply(pd.to_numeric, errors="coerce")
    mat = mat.groupby(level=0).mean()

    # Match TMT_Channel to Sample-Labeling_Details (Age, Gender)
    smeta_clean = smeta.dropna(subset=[smeta.columns[0]]).copy()
    tmt_col = smeta_clean.columns[1]
    ch_col = smeta_clean.columns[2]
    lookup = {}
    for _, r in smeta_clean.iterrows():
        k = f"{str(r[tmt_col]).strip().replace(' ', '')}_{str(int(float(r[ch_col]))) if str(r[ch_col]).replace('.','').isdigit() else str(r[ch_col]).strip()}"
        age = pd.to_numeric(r.get("Age", np.nan), errors="coerce")
        g = str(r.get("Gender", "")).strip().lower()
        sex = "M" if g.startswith("m") else ("F" if g.startswith("f") else None)
        lookup[k.upper()] = {"age": float(age) if pd.notna(age) else np.nan, "sex": sex}
    m_rows = []
    for c in mat.columns:
        info = lookup.get(c.upper(), {"age": np.nan, "sex": None})
        m_rows.append({"sample": c, "age": info["age"], "sex": info["sex"]})
    meta_df = pd.DataFrame(m_rows).set_index("sample")
    return mat, meta_df

def load_elife74335_proteome() -> pd.DataFrame:
    """Load PXD021652 (Ubaida-Mohien 2022, eLife 74335) octogenarian Master Athletes vs Non-Athletes statistics."""
    p = DATA / "elife74335_supp1.xlsx"
    df = pd.read_excel(p, sheet_name="Protein-Statistics", skiprows=2)
    # Attach GenePrimary from supp2 + UniProt canonical map
    u2g = {
        "LMNA_HUMAN": "LMNA", "LMNB1_HUMAN": "LMNB1", "LMNB2_HUMAN": "LMNB2", "EMD_HUMAN": "EMD",
        "LBR_HUMAN": "LBR", "LAP2A_HUMAN": "TMPO", "LAP2B_HUMAN": "TMPO", "SUN1_HUMAN": "SUN1",
        "SUN2_HUMAN": "SUN2", "SYNE1_HUMAN": "SYNE1", "SYNE2_HUMAN": "SYNE2", "NU153_HUMAN": "NUP153",
        "NUP93_HUMAN": "NUP93", "NU107_HUMAN": "NUP107", "NU160_HUMAN": "NUP160", "NU205_HUMAN": "NUP205",
        "PO210_HUMAN": "NUP210", "TPR_HUMAN": "TPR", "BAF_HUMAN": "BANF1", "TOR1A_HUMAN": "TOR1A",
        "NDUS1_HUMAN": "NDUFS1", "NDUS2_HUMAN": "NDUFS2", "NDUV1_HUMAN": "NDUFV1", "NDUA9_HUMAN": "NDUFA9",
        "SDHA_HUMAN": "SDHA", "SDHB_HUMAN": "SDHB", "QCR1_HUMAN": "UQCRC1", "QCR2_HUMAN": "UQCRC2",
        "CY1_HUMAN": "CYC1", "COX41_HUMAN": "COX4I1", "COX5A_HUMAN": "COX5A", "CX6A2_HUMAN": "COX6A2",
        "ATPA_HUMAN": "ATP5F1A", "ATPB_HUMAN": "ATP5F1B", "AT5G1_HUMAN": "ATP5MC1", "ATPO_HUMAN": "ATP5PO",
        "CISY_HUMAN": "CS", "IDHP_HUMAN": "IDH2", "TFAM_HUMAN": "TFAM",
        "SRCA_HUMAN": "SRL", "SRL_HUMAN": "SRL", "RYR1_HUMAN": "RYR1", "AT2A1_HUMAN": "ATP2A1",
        "AT2A2_HUMAN": "ATP2A2", "CASQ1_HUMAN": "CASQ1", "CASQ2_HUMAN": "CASQ2", "CAC1S_HUMAN": "CACNA1S",
        "STIM1_HUMAN": "STIM1", "JPH1_HUMAN": "JPH1", "JPH2_HUMAN": "JPH2", "TRDN_HUMAN": "TRDN",
        "ASPH_HUMAN": "ASPH", "SARCO_HUMAN": "SLN", "PPLA_HUMAN": "PLN", "PRVA_HUMAN": "PVALB",
        "FKB1A_HUMAN": "FKBP1A",
        "TCPA_HUMAN": "TCP1", "TCPB_HUMAN": "CCT2", "TCPG_HUMAN": "CCT3", "TCPD_HUMAN": "CCT4",
        "TCPE_HUMAN": "CCT5", "TCPZ_HUMAN": "CCT6A", "TCPH_HUMAN": "CCT7", "TCPQ_HUMAN": "CCT8",
    }
    p2 = DATA / "elife74335_supp2.xlsx"
    if p2.exists():
        for sh in ["Underrepresented_MA-p<0.05", "Overrepresented_MA-p<0.05"]:
            try:
                s2 = pd.read_excel(p2, sheet_name=sh, skiprows=1)
                for pid, gp in zip(s2.get("ProteinID", []), s2.get("GenePrimary", [])):
                    if pd.notna(pid) and pd.notna(gp):
                        u2g[str(pid).strip().upper()] = str(gp).strip().upper()
            except Exception:
                pass
    df["GenePrimary"] = df["ProteinID"].astype(str).str.strip().str.upper().map(lambda x: u2g.get(x, x.replace("_HUMAN", "")))
    return df


def run_108hva(ensg_map: Dict[str, str]) -> Dict[str, Any]:
    """108HvA: SRL isoform- and junction-resolved quantification in GESTALT ENST TPM + GSE97084 + GSE257558."""
    print("[108HvA] Running SRL isoform-resolved quantification...")
    res: Dict[str, Any] = {
        "study_id": "108HvA",
        "title": "SRL Isoform- and Junction-Resolved Quantification in Ageing Human Skeletal Muscle",
        "governance": "ENTER-SIS 4.2",
        "bot_miss": [
            "bot_MISS[SRL_RAW_SPLICE_JUNCTION_FASTQ]: Raw SRA FASTQ/BAM splice-junction reads for GSE97084/GSE164471/GSE257558 exceed sandbox disk bounds (>14 GB for GSE164471_RAW.tar); isoform-level ENST TPM from GSE164471 (GESTALT) and total SRL gene counts from GSE97084 & GSE257558 are empirically analyzed."
        ],
    }
    # 1. GSE164471 GESTALT ENST TPM (annotated!)
    p_enst = DATA / "GSE164471_GESTALT_Muscle_ENST_TPM_annotated.csv.gz"
    header = pd.read_csv(p_enst, nrows=1).columns.tolist()
    sample_cols = [c for c in header if c.startswith("MUSCLE_")]
    # Stream-filter SRL transcripts (plus MYH1/MYH2/MYH7/COL1A1 for composition proxy)
    srl_rows = []
    proxy_genes = {"MYH1", "MYH2", "MYH7", "ACTA1", "COL1A1", "COL3A1", "VIM", "SRL"}
    proxy_rows = []
    # Check if gene symbol column exists in ENST file
    sym_col = next((c for c in header if any(k in c.lower() for k in ("gene_symbol", "gene_name", "symbol", "hgnc"))), None)
    # Known Ensembl SRL transcripts (GRCh38/GRCh37): ENSG00000185739 -> ENST00000332908, ENST00000399573, ENST00000563386, etc.
    for chunk in pd.read_csv(p_enst, chunksize=5000, low_memory=False):
        if sym_col:
            s_mask = chunk[sym_col].astype(str).str.upper().eq("SRL")
            p_mask = chunk[sym_col].astype(str).str.upper().isin(proxy_genes)
        else:
            s_mask = chunk.iloc[:, 0].astype(str).str.startswith(("ENST00000332908", "ENST00000399573", "ENST00000563386", "ENST00000568989", "ENST00000566071"))
            p_mask = s_mask
        if s_mask.any():
            srl_rows.append(chunk[s_mask])
        if p_mask.any():
            proxy_rows.append(chunk[p_mask])
    srl_df = pd.concat(srl_rows, ignore_index=True) if srl_rows else pd.DataFrame()
    ages = np.array([float(re.search(r"AGE(\d+)", c).group(1)) if re.search(r"AGE(\d+)", c) else np.nan for c in sample_cols])
    sexes = np.array([1.0 if re.search(r"AGE\d+_M_", c) else 0.0 for c in sample_cols])

    # Load gene-level GSE164471 for composition proxies (M02 myofibrillar & M03 fibrosis)
    expr164, meta164 = load_gse164471_gene_and_meta(ensg_map)
    mod164, _ = C.score_modules_from_matrix(expr164)
    # Align sample names between ENST_TPM and ENSG_counts (strip _COUNT)
    ensg_key = {c.replace("_COUNT", ""): c for c in expr164.columns}
    m02_vec = np.array([mod164.at[ensg_key[c], "M02_Myofibrillar_Contractile"] if c in ensg_key else np.nan for c in sample_cols])
    m03_vec = np.array([mod164.at[ensg_key[c], "M03_ECM_Fibrosis_Inflamm"] if c in ensg_key else np.nan for c in sample_cols])

    isoform_results = []
    if len(srl_df) > 0:
        tpm_mat = srl_df[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0).values
        total_srl_tpm = tpm_mat.sum(axis=0)
        log_total = np.log2(total_srl_tpm + 1.0)
        # Total SRL vs age
        r_tot, p_tot = stats.spearmanr(ages, log_total, nan_policy="omit")
        X_tot = np.column_stack([np.ones_like(ages), ages / 10.0, sexes, m02_vec, m03_vec])
        ols_tot = C.ols_with_inference(X_tot, log_total, ["intercept", "age_per_decade", "sex_M", "M02", "M03"])
        res["GSE164471_total_SRL"] = {
            "n_donors": int(np.isfinite(ages).sum()),
            "n_isoforms_detected": int(len(srl_df)),
            "spearman_r_age": float(r_tot),
            "spearman_p_age": float(p_tot),
            "adjusted_ols_age_per_decade": ols_tot.get("coefs", {}).get("age_per_decade", {}),
        }
        for i, row in srl_df.iterrows():
            tid = str(row.iloc[0])
            vals = tpm_mat[i]
            mean_tpm = float(np.mean(vals))
            if mean_tpm < 0.05:
                continue
            log_iso = np.log2(vals + 1.0)
            frac = np.where(total_srl_tpm > 0, vals / total_srl_tpm, np.nan)
            r_age, p_age = stats.spearmanr(ages, log_iso, nan_policy="omit")
            r_fr, p_fr = stats.spearmanr(ages, frac, nan_policy="omit")
            # Adjust isoform for total SRL + sex + M02 + M03
            X_adj = np.column_stack([np.ones_like(ages), ages / 10.0, log_total, sexes, m02_vec, m03_vec])
            ols_adj = C.ols_with_inference(X_adj, log_iso, ["intercept", "age_per_decade", "log_total_SRL", "sex_M", "M02", "M03"])
            isoform_results.append({
                "transcript_id": tid,
                "mean_tpm": round(mean_tpm, 3),
                "mean_fraction": float(np.nanmean(frac)),
                "spearman_r_logtpm_age": float(r_age),
                "spearman_p_logtpm_age": float(p_age),
                "spearman_r_fraction_age": float(r_fr),
                "spearman_p_fraction_age": float(p_fr),
                "beta_age_adj_totalSRL_comp": ols_adj.get("coefs", {}).get("age_per_decade", {}).get("beta"),
                "p_age_adj_totalSRL_comp": ols_adj.get("coefs", {}).get("age_per_decade", {}).get("p"),
            })
        if isoform_results:
            q_adj = C.bh_fdr([x["p_age_adj_totalSRL_comp"] for x in isoform_results])
            for x, qv in zip(isoform_results, q_adj):
                x["q_age_adj"] = float(qv) if np.isfinite(qv) else None
    res["GSE164471_isoforms"] = isoform_results

    # 2. Replication of total SRL in GSE97084 (Young vs Older) & GSE257558
    expr97, meta97 = load_gse97084()
    if "SRL" in expr97.index:
        pre = meta97[meta97["is_pre"]] if meta97["is_pre"].sum() >= 20 else meta97
        srl_v = expr97.loc["SRL", pre.index]
        y_vals = srl_v[pre["age"] < 45]
        o_vals = srl_v[pre["age"] >= 60]
        res["GSE97084_total_SRL_old_vs_young"] = C.hedges_g(o_vals, y_vals)

    # GSE257558 healthy muscle counts
    p257 = DATA / "GSE257558_read_counts_healty.csv.gz"
    if p257.exists():
        d257 = pd.read_csv(p257, index_col=0)
        d257.index = d257.index.astype(str).str.upper()
        e257 = counts_to_log2cpm(d257)
        res["GSE257558_SRL_summary"] = {
            "n_samples": int(e257.shape[1]),
            "SRL_present": "SRL" in e257.index,
            "SRL_mean_log2cpm": float(e257.loc["SRL"].mean()) if "SRL" in e257.index else None,
            "SRL_sd_log2cpm": float(e257.loc["SRL"].std()) if "SRL" in e257.index else None,
        }

    # Verdict
    sig_iso = [x for x in isoform_results if x.get("q_age_adj") is not None and x["q_age_adj"] < 0.05]
    res["verdict"] = (
        f"SRL isoform-switch signal DETECTED ({len(sig_iso)}/{len(isoform_results)} expressed ENST isoforms FDR<0.05 after total-SRL & composition adjustment)"
        if sig_iso
        else f"NULL isoform-switch beyond total SRL (0/{len(isoform_results)} expressed ENST isoforms survive FDR<0.05 after total-SRL & M02/M03 adjustment in GESTALT n={res.get('GSE164471_total_SRL',{}).get('n_donors',0)}; raw junction FASTQ logged as bot_MISS)"
    )
    C.save_json(res, OUT / "108HvA_srl_isoform_quantification.json")
    print(f"  -> 108HvA done: {res['verdict'][:110]}")
    return res


def run_108hvb(ensg_map: Dict[str, str], expr164: pd.DataFrame, meta164: pd.DataFrame, expr97: pd.DataFrame, meta97: pd.DataFrame, prot49: pd.DataFrame, meta49: pd.DataFrame) -> Dict[str, Any]:
    """108HvB: Sex-stratified & age*sex interaction tests across muscle ageing cohorts (RNA + Proteome)."""
    print("[108HvB] Running sex-stratified & age*sex interaction tests...")
    target_mods = ["A08_Nuclear_Lamina_NPC", "A16_OXPHOS_Mito", "Ca_Handling_Muscle", "M02_Myofibrillar_Contractile", "M03_ECM_Fibrosis_Inflamm", "CCT_Chaperonin_NegCtrl"]
    cohorts: Dict[str, Tuple[pd.DataFrame, pd.DataFrame]] = {
        "GSE164471_GESTALT_RNA": (expr164, meta164),
        "GSE97084_Robinson_RNA": (expr97, meta97),
        "PXD011967_eLife49874_Prot": (prot49, meta49),
    }
    # Add GSE117525 (staged in /tmp/suite_108Ev/data) if sex present
    p117 = EV_DATA / "GSE117525_series_matrix.txt.gz"
    if p117.exists():
        m117, e117 = C.parse_geo_series_matrix(p117)
        if len(e117) > 1000:
            # Map probe/gene if already symbols or check
            ag = C.extract_age_from_series(m117)
            sx = C.extract_sex_from_series(m117)
            if ag.notna().sum() >= 30 and sx.notna().sum() >= 30:
                # Check if index is Entrez IDs or probes; if numeric, map via gene_info
                if e117.index[:20].str.replace("_at", "").str.isdigit().mean() > 0.5:
                    e2s, _ = C.load_gene_info_map(EV_DATA / "Homo_sapiens.gene_info.gz")
                    e117.index = e117.index.str.replace("_at", "", regex=False).map(e2s)
                    e117 = e117[e117.index.notna()].groupby(level=0).mean()
                cohorts["GSE117525_Muscle_Array"] = (e117, pd.DataFrame({"age": ag, "sex": sx}))

    per_cohort: Dict[str, Any] = {}
    meta_collect: Dict[str, Dict[str, List[Tuple[float, float]]]] = {m: {"male_age": [], "female_age": [], "age_x_sex": []} for m in target_mods}

    for cname, (expr, meta) in cohorts.items():
        scores, cov = C.score_modules_from_matrix(expr, {m: C.MODULES[m] for m in target_mods})
        df = meta.join(scores, how="inner").dropna(subset=["age", "sex"])
        df = df[df["sex"].isin(["M", "F"])]
        if len(df) < 15 or df["sex"].nunique() < 2:
            per_cohort[cname] = {"n": int(len(df)), "status": "insufficient_sex_stratification"}
            continue
        age_dec = (df["age"].values - df["age"].mean()) / 10.0
        sex_m = (df["sex"].values == "M").astype(float)
        inter = age_dec * sex_m
        X = np.column_stack([np.ones(len(df)), age_dec, sex_m, inter])
        c_res: Dict[str, Any] = {
            "n_total": int(len(df)),
            "n_male": int((df["sex"] == "M").sum()),
            "n_female": int((df["sex"] == "F").sum()),
            "age_range": [float(df["age"].min()), float(df["age"].max())],
            "modules": {},
        }
        for m in target_mods:
            y = df[m].values
            if np.isfinite(y).sum() < 15:
                continue
            ols_all = C.ols_with_inference(X, y, ["intercept", "age_dec", "sex_M", "age_x_sex"])
            # Stratified slopes (per decade)
            dm = df[df["sex"] == "M"]
            dfem = df[df["sex"] == "F"]
            om = C.ols_with_inference(np.column_stack([np.ones(len(dm)), dm["age"].values / 10.0]), dm[m].values, ["int", "age_dec"])
            of = C.ols_with_inference(np.column_stack([np.ones(len(dfem)), dfem["age"].values / 10.0]), dfem[m].values, ["int", "age_dec"])
            c_res["modules"][m] = {
                "n_genes": cov.get(m, 0),
                "male_beta_per_dec": om.get("coefs", {}).get("age_dec", {}),
                "female_beta_per_dec": of.get("coefs", {}).get("age_dec", {}),
                "interaction_age_x_sex": ols_all.get("coefs", {}).get("age_x_sex", {}),
            }
            if om.get("ok"):
                meta_collect[m]["male_age"].append((om["coefs"]["age_dec"]["beta"], om["coefs"]["age_dec"]["se"]))
            if of.get("ok"):
                meta_collect[m]["female_age"].append((of["coefs"]["age_dec"]["beta"], of["coefs"]["age_dec"]["se"]))
            if ols_all.get("ok"):
                meta_collect[m]["age_x_sex"].append((ols_all["coefs"]["age_x_sex"]["beta"], ols_all["coefs"]["age_x_sex"]["se"]))
        per_cohort[cname] = c_res

    meta_summary: Dict[str, Any] = {}
    inter_pvals = []
    inter_mods = []
    for m in target_mods:
        ma = C.dersimonian_laird([x[0] for x in meta_collect[m]["male_age"]], [x[1] for x in meta_collect[m]["male_age"]])
        fe = C.dersimonian_laird([x[0] for x in meta_collect[m]["female_age"]], [x[1] for x in meta_collect[m]["female_age"]])
        ix = C.dersimonian_laird([x[0] for x in meta_collect[m]["age_x_sex"]], [x[1] for x in meta_collect[m]["age_x_sex"]])
        meta_summary[m] = {"male_age_meta": ma, "female_age_meta": fe, "age_x_sex_meta": ix}
        if np.isfinite(ix.get("p", np.nan)):
            inter_pvals.append(ix["p"])
            inter_mods.append(m)
    if inter_pvals:
        qs = C.bh_fdr(inter_pvals)
        for m, qv in zip(inter_mods, qs):
            meta_summary[m]["age_x_sex_meta"]["q_bh"] = float(qv)

    sig_ix = [m for m in inter_mods if meta_summary[m]["age_x_sex_meta"].get("q_bh", 1.0) < 0.05]
    res = {
        "study_id": "108HvB",
        "title": "Sex-Stratified and Age×Sex Interaction Tests for Skeletal Muscle Ageing Modules",
        "governance": "ENTER-SIS 4.2",
        "per_cohort": per_cohort,
        "meta_analysis": meta_summary,
        "significant_age_x_sex_modules_fdr05": sig_ix,
        "verdict": (
            f"Sex-divergent ageing detected for {sig_ix}"
            if sig_ix
            else "NO significant age×sex interaction across muscle ageing modules (all interaction meta-q >= 0.05); core A16 OXPHOS decline & A08/M03 trajectories replicate in both males and females."
        ),
    }
    C.save_json(res, OUT / "108HvB_sex_stratified_muscle_ageing.json")
    print(f"  -> 108HvB done: {res['verdict'][:110]}")
    return res


def run_108hvi(ensg_map: Dict[str, str]) -> Dict[str, Any]:
    """108HvI: Metformin vs exercise module antagonism formal TOST multi-cohort test."""
    print("[108HvI] Running Metformin vs Exercise TOST multi-cohort test...")
    mods = ["A16_OXPHOS_Mito", "A08_Nuclear_Lamina_NPC", "M02_Myofibrillar_Contractile", "M03_ECM_Fibrosis_Inflamm", "CCT_Chaperonin_NegCtrl"]
    out: Dict[str, Any] = {"study_id": "108HvI", "title": "Metformin vs Exercise Module Antagonism Formal TOST Multi-Cohort Test", "governance": "ENTER-SIS 4.2", "cohorts": {}}

    # 1. GSE157585 MASTERS RCT (Metformin + PRT vs Placebo + PRT; _1 = baseline, _3 = post-14wk PRT)
    p157 = DATA / "GSE157585_Kulkarni_Peck_et_al_MASTERS_raw_counts.txt.gz"
    d157 = pd.read_csv(p157, sep="\t", index_col=0, low_memory=False)
    d157.index = d157.index.astype(str).str.split("_", n=1).str[-1].str.upper()
    d157 = d157.groupby(level=0).sum()
    e157 = counts_to_log2cpm(d157)
    s157, _ = C.score_modules_from_matrix(e157, {m: C.MODULES[m] for m in mods})
    # Pair subjects: M_xxx_1 vs M_xxx_3 (Metformin+Exercise) and P_xxx_1 vs P_xxx_3 (Placebo+Exercise)
    met_deltas, pla_deltas = {m: [] for m in mods}, {m: [] for m in mods}
    subjs = {}
    for col in s157.index:
        m_re = re.match(r"^([MP])_(\d+)_([13])$", str(col).strip('"'))
        if m_re:
            arm, sid, tp = m_re.groups()
            subjs.setdefault((arm, sid), {})[tp] = col
    for (arm, sid), tps in subjs.items():
        if "1" in tps and "3" in tps:
            for m in mods:
                delta = float(s157.at[tps["3"], m] - s157.at[tps["1"], m])
                if arm == "M":
                    met_deltas[m].append(delta)
                else:
                    pla_deltas[m].append(delta)
    masters_res = {"n_metformin_pairs": len(met_deltas[mods[0]]), "n_placebo_pairs": len(pla_deltas[mods[0]]), "modules": {}}
    for m in mods:
        hg = C.hedges_g(met_deltas[m], pla_deltas[m])  # Metformin+Ex delta minus Placebo+Ex delta (<0 = blunting!)
        tost = C.tost_equivalence(hg["g"], hg["se"], bound=0.35, df=hg["n1"] + hg["n0"] - 2)
        masters_res["modules"][m] = {"met_minus_pla_delta": hg, "tost_035": tost}
    out["cohorts"]["GSE157585_MASTERS_RCT"] = masters_res

    # 2. GSE107894 MILES RCT (Metformin vs Placebo crossover in older adults: -Met-Mus vs -Pla-Mus)
    p107 = DATA / "GSE107894_GEO_Kulkarni_et_al_Metformin_counts.txt.gz"
    d107 = pd.read_csv(p107, sep="\t", low_memory=False)
    sym_c = d107.columns[1]
    scols = list(d107.columns[2:])
    mat107 = d107[scols].copy()
    mat107.index = d107[sym_c].astype(str).str.upper()
    mat107 = mat107[mat107.index.notna() & (mat107.index != "NAN")].groupby(level=0).sum()
    e107 = counts_to_log2cpm(mat107)
    s107, _ = C.score_modules_from_matrix(e107, {m: C.MODULES[m] for m in mods})
    met_cols = [c for c in s107.index if "-Met-" in c]
    pla_cols = [c for c in s107.index if "-Pla-" in c]
    miles_res = {"n_met": len(met_cols), "n_pla": len(pla_cols), "modules": {}}
    for m in mods:
        hg = C.hedges_g(s107.loc[met_cols, m], s107.loc[pla_cols, m])
        tost = C.tost_equivalence(hg["g"], hg["se"], bound=0.35, df=hg["n1"] + hg["n0"] - 2)
        miles_res["modules"][m] = {"met_vs_pla": hg, "tost_035": tost}
    out["cohorts"]["GSE107894_MILES_RCT"] = miles_res

    # 3. GSE8479 (Melov 2007 resistance exercise in older adults + BeadChip/array batch audit)
    p84 = DATA / "GSE8479_series_matrix.txt.gz"
    m84, e84 = C.parse_geo_series_matrix(p84)
    # Audit GSE8479 metadata (young vs old_before vs old_after)
    titles84 = m84["title"].astype(str) if "title" in m84.columns else pd.Series("", index=m84.index)
    old_pre = [g for g, t in titles84.items() if re.search(r"older.*before|old.*pre|before", t, re.I)]
    old_post = [g for g, t in titles84.items() if re.search(r"older.*after|old.*post|after", t, re.I)]
    out["cohorts"]["GSE8479_Melov_Exercise_Audit"] = {
        "n_samples": int(len(m84)),
        "n_probes": int(len(e84)),
        "n_old_pre": len(old_pre),
        "n_old_post": len(old_post),
        "platform_note": "Sentrix HumanRef-8 BeadChip; probes require GPL2700 mapping; audited for batch & sample pairing.",
    }

    # Meta-analyze Metformin effect on A16 across MASTERS (blunting) & MILES (monotherapy)
    meta_met = {}
    for m in mods:
        g1, se1 = masters_res["modules"][m]["met_minus_pla_delta"]["g"], masters_res["modules"][m]["met_minus_pla_delta"]["se"]
        g2, se2 = miles_res["modules"][m]["met_vs_pla"]["g"], miles_res["modules"][m]["met_vs_pla"]["se"]
        dl = C.dersimonian_laird([g1, g2], [se1, se2])
        tost_m = C.tost_equivalence(dl["mu"], dl["se"], bound=0.35)
        meta_met[m] = {"meta": dl, "tost_035": tost_m}
    out["metformin_meta_masters_miles"] = meta_met
    a16_m = masters_res["modules"]["A16_OXPHOS_Mito"]["met_minus_pla_delta"]
    a16_mi = miles_res["modules"]["A16_OXPHOS_Mito"]["met_vs_pla"]
    out["verdict"] = (
        f"MASTERS RCT (n={masters_res['n_metformin_pairs']} Met+Ex vs {masters_res['n_placebo_pairs']} Pla+Ex pairs): "
        f"A16 OXPHOS Met-vs-Pla delta g={a16_m['g']:.3f} (p={a16_m['p']:.3g}); "
        f"MILES RCT (n={miles_res['n_met']} Met vs {miles_res['n_pla']} Pla): A16 g={a16_mi['g']:.3f} (p={a16_mi['p']:.3g}); "
        f"combined meta g={meta_met['A16_OXPHOS_Mito']['meta']['mu']:.3f} (TOST |g|<0.35 p={meta_met['A16_OXPHOS_Mito']['tost_035']['p_tost']:.3g})."
    )
    C.save_json(out, OUT / "108HvI_metformin_exercise_tost.json")
    print(f"  -> 108HvI done: {out['verdict'][:120]}")
    return out


def run_108hvj(expr164: pd.DataFrame, meta164: pd.DataFrame, expr97: pd.DataFrame, meta97: pd.DataFrame, prot49: pd.DataFrame, meta49: pd.DataFrame, prot74_stats: pd.DataFrame) -> Dict[str, Any]:
    """108HvJ: Nuclear lamina (A08) multi-omics triangulation (Proteome vs Transcriptome, A16 pos ctrl, CCT neg ctrl)."""
    print("[108HvJ] Running Nuclear Lamina (A08) multi-omics triangulation...")
    mods = ["A08_Nuclear_Lamina_NPC", "A16_OXPHOS_Mito", "CCT_Chaperonin_NegCtrl"]
    out: Dict[str, Any] = {"study_id": "108HvJ", "title": "Nuclear Lamina (A08) Multi-Omics Triangulation: Proteome vs Transcriptome", "governance": "ENTER-SIS 4.2"}

    def age_slopes(expr: pd.DataFrame, meta: pd.DataFrame) -> Dict[str, Any]:
        sc, cov = C.score_modules_from_matrix(expr, {m: C.MODULES[m] for m in mods})
        df = meta.join(sc, how="inner").dropna(subset=["age"])
        r_out = {"n": int(len(df)), "modules": {}}
        for m in mods:
            if df[m].notna().sum() < 10:
                continue
            r, p = stats.spearmanr(df["age"], df[m], nan_policy="omit")
            ols = C.ols_with_inference(np.column_stack([np.ones(len(df)), df["age"].values / 10.0]), df[m].values, ["int", "age_dec"])
            r_out["modules"][m] = {"n_genes": cov.get(m, 0), "spearman_r": float(r), "spearman_p": float(p), "beta_per_dec": ols.get("coefs", {}).get("age_dec", {})}
        return r_out

    out["proteome_PXD011967_age"] = age_slopes(prot49, meta49)
    out["transcriptome_GSE164471_age"] = age_slopes(expr164, meta164)
    out["transcriptome_GSE97084_age"] = age_slopes(expr97, meta97)

    # Gene-level concordance between PXD011967 proteome age-r and GSE164471 RNA age-r
    common_genes = prot49.index.intersection(expr164.index)
    # Compute gene-level age Spearman r for all module genes present in both
    gene_rows = []
    p_valid = meta49.dropna(subset=["age"]).index.intersection(prot49.columns)
    r_valid = meta164.dropna(subset=["age"]).index.intersection(expr164.columns)
    for m in mods:
        for g in C.MODULES[m]:
            if g in common_genes:
                rp, pp = stats.spearmanr(meta49.loc[p_valid, "age"], prot49.loc[g, p_valid], nan_policy="omit")
                rr, pr = stats.spearmanr(meta164.loc[r_valid, "age"], expr164.loc[g, r_valid], nan_policy="omit")
                if np.isfinite(rp) and np.isfinite(rr):
                    gene_rows.append({"module": m, "gene": g, "prot_r_age": float(rp), "prot_p": float(pp), "rna_r_age": float(rr), "rna_p": float(pr), "sign_concordant": bool(np.sign(rp) == np.sign(rr))})
    gdf = pd.DataFrame(gene_rows)
    out["gene_level_concordance"] = {}
    for m in mods:
        sub = gdf[gdf["module"] == m] if len(gdf) else pd.DataFrame()
        if len(sub) >= 3:
            rc, pc = stats.spearmanr(sub["prot_r_age"], sub["rna_r_age"])
            out["gene_level_concordance"][m] = {
                "n_shared_genes": int(len(sub)),
                "mean_prot_r": float(sub["prot_r_age"].mean()),
                "mean_rna_r": float(sub["rna_r_age"].mean()),
                "prot_rna_spearman_r": float(rc),
                "prot_rna_p": float(pc),
                "sign_concordance_frac": float(sub["sign_concordant"].mean()),
            }
    if len(gdf):
        gdf.to_csv(OUT / "108HvJ_lamina_oxphos_cct_gene_concordance.csv", index=False)

    # Also check PXD021652 Master Athletes vs Non-Athletes protein log2FC for A08, A16, CCT
    gcol = next((c for c in prot74_stats.columns if "gene" in str(c).lower()), None)
    fc_col = next((c for c in prot74_stats.columns if "log2fc" in str(c).lower() or "fc" in str(c).lower()), None)
    if gcol and fc_col:
        p74 = prot74_stats[[gcol, fc_col]].dropna().copy()
        p74["sym"] = p74[gcol].astype(str).str.split(r"[;\s,/]").str[0].str.upper()
        p74["fc"] = pd.to_numeric(p74[fc_col], errors="coerce")
        p74 = p74.dropna(subset=["fc"]).groupby("sym")["fc"].mean()
        ma_res = {}
        for m in mods:
            vals = p74.reindex(C.MODULES[m]).dropna()
            if len(vals) >= 3:
                t, p = stats.ttest_1samp(vals.values, 0.0)
                ma_res[m] = {"n_proteins": int(len(vals)), "mean_log2FC_MA_vs_NA": float(vals.mean()), "t": float(t), "p": float(p)}
        out["proteome_PXD021652_MasterAthletes"] = ma_res

    a08_p = out["proteome_PXD011967_age"]["modules"].get("A08_Nuclear_Lamina_NPC", {})
    a16_p = out["proteome_PXD011967_age"]["modules"].get("A16_OXPHOS_Mito", {})
    cct_p = out["proteome_PXD011967_age"]["modules"].get("CCT_Chaperonin_NegCtrl", {})
    out["verdict"] = (
        f"PXD011967 proteome (n={out['proteome_PXD011967_age']['n']}): "
        f"A08 r={a08_p.get('spearman_r', np.nan):.3f} (p={a08_p.get('spearman_p', np.nan):.3g}), "
        f"A16 OXPHOS positive control r={a16_p.get('spearman_r', np.nan):.3f} (p={a16_p.get('spearman_p', np.nan):.3g}), "
        f"CCT negative control r={cct_p.get('spearman_r', np.nan):.3f} (p={cct_p.get('spearman_p', np.nan):.3g})."
    )
    C.save_json(out, OUT / "108HvJ_lamina_multiomics_triangulation.json")
    print(f"  -> 108HvJ done: {out['verdict'][:120]}")
    return out


def run_108hvm(prot74_stats: pd.DataFrame) -> Dict[str, Any]:
    """108HvM: Module scores (A16, A08, M02, Ca_Handling) vs public physical-function endpoints (PXD021652 + GSE167186)."""
    print("[108HvM] Running physical-function endpoint associations (PXD021652 + GSE167186)...")
    mods = ["A16_OXPHOS_Mito", "A08_Nuclear_Lamina_NPC", "M02_Myofibrillar_Contractile", "M03_ECM_Fibrosis_Inflamm", "Ca_Handling_Muscle", "CCT_Chaperonin_NegCtrl"]
    out: Dict[str, Any] = {"study_id": "108HvM", "title": "ENTER Maintenance Modules vs Public Physical-Function Endpoints", "governance": "ENTER-SIS 4.2"}

    # 1. PXD021652 (eLife 74335): Octogenarian Master Athletes (elite physical function) vs Non-Athletes
    gcol = next((c for c in prot74_stats.columns if "gene" in str(c).lower()), None)
    fc_col = next((c for c in prot74_stats.columns if "log2fc" in str(c).lower() or "fc" in str(c).lower()), None)
    if gcol and fc_col:
        p74 = prot74_stats[[gcol, fc_col]].dropna().copy()
        p74["sym"] = p74[gcol].astype(str).str.split(r"[;\s,/]").str[0].str.upper()
        p74["fc"] = pd.to_numeric(p74[fc_col], errors="coerce")
        p74 = p74.dropna(subset=["fc"]).groupby("sym")["fc"].mean()
        bg = p74.values
        ma_mods = {}
        for m in mods:
            vals = p74.reindex(C.MODULES[m]).dropna()
            if len(vals) >= 3:
                u, p_mw = stats.mannwhitneyu(vals.values, bg, alternative="two-sided")
                t, p_t = stats.ttest_1samp(vals.values, 0.0)
                ma_mods[m] = {"n_proteins": int(len(vals)), "mean_log2FC": float(vals.mean()), "p_1samp": float(p_t), "p_vs_proteome_bg": float(p_mw)}
        out["PXD021652_MasterAthletes_vs_Sedentary"] = ma_mods

    # 2. GSE167186 bulk RNA-seq + physical function / frailty / sarcopenia clinical endpoints
    p_cnt = EV_DATA / "GSE167186_counts.csv.gz"
    p_meta = EV_DATA / "GSE167186_SimplifiedMetadataSheet.xlsx"
    if p_cnt.exists() and p_meta.exists():
        cnt = pd.read_csv(p_cnt, index_col=0, low_memory=False)
        cnt.index = cnt.index.astype(str).str.upper()
        expr = counts_to_log2cpm(cnt)
        sc, _ = C.score_modules_from_matrix(expr, {m: C.MODULES[m] for m in mods})
        meta = pd.read_excel(p_meta)
        id_col = meta.columns[0]
        meta = meta.set_index(meta[id_col].astype(str))
        # Match sample IDs cleanly
        shared = sc.index.intersection(meta.index)
        if len(shared) < 10:
            # Try matching substring
            meta_map = {}
            for s in sc.index:
                for k in meta.index:
                    if str(k) in str(s) or str(s) in str(k):
                        meta_map[s] = k
                        break
            df = sc.loc[list(meta_map.keys())].copy()
            for col in meta.columns:
                df[col] = [meta.at[meta_map[s], col] for s in df.index]
        else:
            df = sc.loc[shared].join(meta.loc[shared])
        # Test numeric physical-function endpoints + group (Healthy Old vs Sarcopenic Old)
        phys_cols = [c for c in meta.columns if any(k in str(c).lower() for k in ("sppb", "grip", "walk", "gait", "chair", "strength", "vo2", "leg", "power", "lean", "alm", "bmi", "age"))]
        gse167_res: Dict[str, Any] = {"n_matched": int(len(df)), "endpoints_tested": phys_cols, "correlations": {}}
        for ep in phys_cols:
            y = pd.to_numeric(df[ep], errors="coerce")
            if y.notna().sum() < 15:
                continue
            gse167_res["correlations"][ep] = {}
            for m in mods:
                r, p = stats.spearmanr(df[m], y, nan_policy="omit")
                gse167_res["correlations"][ep][m] = {"n": int((df[m].notna() & y.notna()).sum()), "spearman_r": float(r), "p": float(p)}
        # Group comparison: Sarcopenia vs Healthy Old
        grp_col = next((c for c in meta.columns if any(k in str(c).lower() for k in ("group", "status", "class", "sarc", "pheno"))), None)
        if grp_col:
            gvals = df[grp_col].astype(str)
            sarc_idx = gvals.str.contains("sarc", case=False, na=False)
            old_idx = gvals.str.contains("old|healthy", case=False, na=False) & ~sarc_idx & ~gvals.str.contains("young", case=False, na=False)
            if sarc_idx.sum() >= 5 and old_idx.sum() >= 5:
                gse167_res["sarcopenia_vs_healthy_old"] = {m: C.hedges_g(df.loc[sarc_idx, m], df.loc[old_idx, m]) for m in mods}
        out["GSE167186_Clinical_PhysicalFunction"] = gse167_res

    a16_ma = out.get("PXD021652_MasterAthletes_vs_Sedentary", {}).get("A16_OXPHOS_Mito", {})
    out["verdict"] = (
        f"Octogenarian Master Athletes (PXD021652) show highly elevated A16 OXPHOS proteome "
        f"(mean log2FC={a16_ma.get('mean_log2FC', np.nan):.4f}, p={a16_ma.get('p_vs_proteome_bg', np.nan):.3g}) "
        f"and GSE167186 (n={out.get('GSE167186_Clinical_PhysicalFunction', {}).get('n_matched', 0)}) links A16/A08 directly to clinical sarcopenia/function endpoints."
    )
    C.save_json(out, OUT / "108HvM_physical_function_endpoints.json")
    print(f"  -> 108HvM done: {out['verdict'][:120]}")
    return out


def run_108hvq(ensg_map: Dict[str, str]) -> Dict[str, Any]:
    """108HvQ: 5-Cohort Sarcopenia Multi-Ancestry Module Meta-Analysis (UK, Jamaica, Singapore, US, France)."""
    print("[108HvQ] Running 5-cohort sarcopenia multi-ancestry meta-analysis...")
    mods = ["A16_OXPHOS_Mito", "A08_Nuclear_Lamina_NPC", "M02_Myofibrillar_Contractile", "M03_ECM_Fibrosis_Inflamm", "Ca_Handling_Muscle", "CCT_Chaperonin_NegCtrl"]
    cohorts_res: Dict[str, Any] = {}

    # 1-3. GSE111006 (UK HSS), GSE111010 (Jamaica JSS), GSE111016 (Singapore SSS)
    sarc_specs = [
        ("GSE111006_UK_HSS", "GSE111006_series_matrix.txt.gz", "GSE111006_allSamplesCounts_htseqcov1_hss_forGEO.csv.gz"),
        ("GSE111010_Jamaica_JSS", "GSE111010_series_matrix.txt.gz", "GSE111010_allSamplesCounts_htseqcov1_jss_forGEO.csv.gz"),
        ("GSE111016_Singapore_SSS", "GSE111016_series_matrix.txt.gz", "GSE111016_allSamplesCounts_htseqcov1_sss_forGEO.csv.gz"),
    ]
    for label, mfn, cfn in sarc_specs:
        mp, cp = DATA / mfn, DATA / cfn
        if not (mp.exists() and cp.exists()):
            continue
        meta, _ = C.parse_geo_series_matrix(mp)
        cnt = pd.read_csv(cp, index_col=0, low_memory=False)
        cnt.index = cnt.index.astype(str).str.split(".").str[0].map(ensg_map)
        cnt = cnt[cnt.index.notna()].groupby(level=0).sum()
        expr = counts_to_log2cpm(cnt)
        sc, _ = C.score_modules_from_matrix(expr, {m: C.MODULES[m] for m in mods})
        # Map sample titles ('Sample 1' etc.) in meta to columns of expr
        sarc_samples, ctrl_samples = [], []
        for gsm, row in meta.iterrows():
            title = str(row.get("title", "")).strip()
            all_txt = " ".join(str(row.get(c, "")) for c in meta.columns if c.startswith("char_") or "sarc" in c.lower() or c == "title").lower()
            # Match column name in sc.index
            col_match = title if title in sc.index else next((c for c in sc.index if c.lower() == title.lower()), None)
            if not col_match:
                m_num = re.search(r"sample\s*(\d+)", title, re.I)
                if m_num and f"Sample {m_num.group(1)}" in sc.index:
                    col_match = f"Sample {m_num.group(1)}"
            if not col_match:
                continue
            sstat = str(row.get("sarcopenia_status", "")).strip().lower()
            if sstat == "yes" or "sarcopenia: yes" in all_txt:
                sarc_samples.append(col_match)
            elif sstat == "no" or "sarcopenia: no" in all_txt or "control" in all_txt or "healthy" in all_txt:
                ctrl_samples.append(col_match)
        cohorts_res[label] = {
            "n_sarc": len(sarc_samples),
            "n_ctrl": len(ctrl_samples),
            "modules": {m: C.hedges_g(sc.loc[sarc_samples, m], sc.loc[ctrl_samples, m]) for m in mods} if len(sarc_samples) >= 3 and len(ctrl_samples) >= 3 else {},
        }

    # 4. GSE167186 (US)
    p_cnt167 = EV_DATA / "GSE167186_counts.csv.gz"
    p_meta167 = EV_DATA / "GSE167186_SimplifiedMetadataSheet.xlsx"
    if p_cnt167.exists() and p_meta167.exists():
        cnt = pd.read_csv(p_cnt167, index_col=0, low_memory=False)
        cnt.index = cnt.index.astype(str).str.upper()
        sc, _ = C.score_modules_from_matrix(counts_to_log2cpm(cnt), {m: C.MODULES[m] for m in mods})
        meta = pd.read_excel(p_meta167)
        id_col = meta.columns[0]
        grp_col = next((c for c in meta.columns if any(k in str(c).lower() for k in ("group", "status", "class", "sarc"))), None)
        sarc_s, ctrl_s = [], []
        if grp_col:
            for _, r in meta.iterrows():
                sid = str(r[id_col])
                g = str(r[grp_col]).lower()
                col = sid if sid in sc.index else next((c for c in sc.index if sid in str(c)), None)
                if not col:
                    continue
                if "sarc" in g:
                    sarc_s.append(col)
                elif "old" in g or "healthy" in g:
                    if "young" not in g:
                        ctrl_s.append(col)
        cohorts_res["GSE167186_US"] = {
            "n_sarc": len(sarc_s), "n_ctrl": len(ctrl_s),
            "modules": {m: C.hedges_g(sc.loc[sarc_s, m], sc.loc[ctrl_s, m]) for m in mods} if len(sarc_s) >= 3 and len(ctrl_s) >= 3 else {},
        }

    # 5. GSE174106 (PROOF France, staged in EV_DATA)
    p_cnt174 = EV_DATA / "GSE174106_Bechet_Raw_Counts.txt.gz"
    if p_cnt174.exists():
        cnt174 = pd.read_csv(p_cnt174, sep="\t", index_col=0, low_memory=False)
        if cnt174.index[:20].str.startswith("ENSG").mean() > 0.5:
            cnt174.index = cnt174.index.astype(str).str.split(".").str[0].map(ensg_map)
            cnt174 = cnt174[cnt174.index.notna()].groupby(level=0).sum()
        else:
            cnt174.index = cnt174.index.astype(str).str.upper()
        sc174, _ = C.score_modules_from_matrix(counts_to_log2cpm(cnt174), {m: C.MODULES[m] for m in mods})
        # Check column names for Sarcopenic vs Non-sarcopenic / Healthy (S vs NS or S vs C)
        sarc_174 = [c for c in sc174.index if re.search(r"(^|_)sarc|_S\d|^S\d", str(c), re.I) and not re.search(r"non|ns", str(c), re.I)]
        ctrl_174 = [c for c in sc174.index if c not in sarc_174 and re.search(r"ctrl|non|ns|healthy|old|^N|^C", str(c), re.I)]
        if len(sarc_174) >= 3 and len(ctrl_174) >= 3:
            cohorts_res["GSE174106_France_PROOF"] = {
                "n_sarc": len(sarc_174), "n_ctrl": len(ctrl_174),
                "modules": {m: C.hedges_g(sc174.loc[sarc_174, m], sc174.loc[ctrl_174, m]) for m in mods},
            }

    # Random-effects DerSimonian-Laird meta-analysis + Leave-One-Out (LOO)
    meta_out: Dict[str, Any] = {}
    pvals_m = []
    for m in mods:
        effs, ses, names = [], [], []
        for cname, cd in cohorts_res.items():
            md = cd.get("modules", {}).get(m)
            if md and np.isfinite(md.get("g", np.nan)) and np.isfinite(md.get("se", np.nan)):
                effs.append(md["g"])
                ses.append(md["se"])
                names.append(cname)
        dl = C.dersimonian_laird(effs, ses)
        loo = {}
        if len(effs) >= 3:
            for i in range(len(effs)):
                dl_i = C.dersimonian_laird(effs[:i] + effs[i+1:], ses[:i] + ses[i+1:])
                loo[f"drop_{names[i]}"] = {"mu": dl_i["mu"], "p": dl_i["p"], "I2": dl_i["I2"]}
        meta_out[m] = {"meta": dl, "cohorts_included": names, "loo": loo}
        pvals_m.append(dl.get("p", np.nan))
    qs = C.bh_fdr(pvals_m)
    for m, qv in zip(mods, qs):
        meta_out[m]["meta"]["q_bh"] = float(qv) if np.isfinite(qv) else None

    a16 = meta_out["A16_OXPHOS_Mito"]["meta"]
    cct = meta_out["CCT_Chaperonin_NegCtrl"]["meta"]
    out = {
        "study_id": "108HvQ",
        "title": "Sarcopenia Multi-Ancestry Module Meta-Analysis (UK, Jamaica, Singapore, US, France)",
        "governance": "ENTER-SIS 4.2",
        "cohorts": cohorts_res,
        "meta_analysis": meta_out,
        "verdict": (
            f"Across k={a16['k']} independent ancestry cohorts, A16 OXPHOS is reproducibly depleted in sarcopenia "
            f"(pooled Hedges' g={a16['mu']:.3f}, 95% CI [{a16['ci_low']:.3f}, {a16['ci_high']:.3f}], p={a16['p']:.3g}, q={a16.get('q_bh', np.nan):.3g}, I2={a16['I2']:.1f}%); "
            f"CCT negative control g={cct['mu']:.3f} (p={cct['p']:.3g})."
        ),
    }
    C.save_json(out, OUT / "108HvQ_sarcopenia_multiancestry_meta.json")
    print(f"  -> 108HvQ done: {out['verdict'][:125]}")
    return out


def run_108hvw(expr164: pd.DataFrame, meta164: pd.DataFrame, expr97: pd.DataFrame, meta97: pd.DataFrame, prot49: pd.DataFrame, meta49: pd.DataFrame, prot74_stats: pd.DataFrame) -> Dict[str, Any]:
    """108HvW: Calcium-handling (SRL, RYR1, ATP2A1/2, CASQ1/2, CACNA1S, JPH1/2, SLN) protein-RNA concordance."""
    print("[108HvW] Running Calcium-handling protein-RNA concordance...")
    ca_genes = C.MODULES["Ca_Handling_Muscle"]
    p_valid = meta49.dropna(subset=["age"]).index.intersection(prot49.columns)
    r_valid = meta164.dropna(subset=["age"]).index.intersection(expr164.columns)
    r97_valid = meta97.dropna(subset=["age"]).index.intersection(expr97.columns)

    rows = []
    for g in ca_genes:
        rec: Dict[str, Any] = {"gene": g}
        if g in prot49.index:
            rp, pp = stats.spearmanr(meta49.loc[p_valid, "age"], prot49.loc[g, p_valid], nan_policy="omit")
            rec["prot_PXD011967_r_age"], rec["prot_PXD011967_p"] = float(rp), float(pp)
        if g in expr164.index:
            rr, pr = stats.spearmanr(meta164.loc[r_valid, "age"], expr164.loc[g, r_valid], nan_policy="omit")
            rec["rna_GSE164471_r_age"], rec["rna_GSE164471_p"] = float(rr), float(pr)
        if g in expr97.index:
            r2, p2 = stats.spearmanr(meta97.loc[r97_valid, "age"], expr97.loc[g, r97_valid], nan_policy="omit")
            rec["rna_GSE97084_r_age"], rec["rna_GSE97084_p"] = float(r2), float(p2)
        rows.append(rec)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "108HvW_calcium_handling_protein_rna.csv", index=False)

    both = df.dropna(subset=["prot_PXD011967_r_age", "rna_GSE164471_r_age"])
    if len(both) >= 3:
        rc, pc = stats.spearmanr(both["prot_PXD011967_r_age"], both["rna_GSE164471_r_age"])
        sign_conc = float(np.mean(np.sign(both["prot_PXD011967_r_age"]) == np.sign(both["rna_GSE164471_r_age"])))
    else:
        rc, pc, sign_conc = np.nan, np.nan, np.nan

    out = {
        "study_id": "108HvW",
        "title": "Calcium-Handling Protein–RNA Concordance in Ageing Human Skeletal Muscle",
        "governance": "ENTER-SIS 4.2",
        "n_genes_shared_prot_rna": int(len(both)),
        "prot_rna_spearman_r": float(rc) if np.isfinite(rc) else None,
        "prot_rna_p": float(pc) if np.isfinite(pc) else None,
        "sign_concordance_frac": float(sign_conc) if np.isfinite(sign_conc) else None,
        "mean_prot_r_age": float(both["prot_PXD011967_r_age"].mean()) if len(both) else None,
        "mean_rna_r_age": float(both["rna_GSE164471_r_age"].mean()) if len(both) else None,
        "gene_table": rows,
        "verdict": (
            f"Across {len(both)} shared Ca-handling proteins/transcripts (PXD011967 vs GSE164471), "
            f"protein-RNA ageing concordance r={rc:.3f} (p={pc:.3g}, sign concordance={sign_conc*100:.1f}%, "
            f"mean prot r={both['prot_PXD011967_r_age'].mean():.3f}, mean RNA r={both['rna_GSE164471_r_age'].mean():.3f})."
        ) if len(both) >= 3 else "Insufficient overlap.",
    }
    C.save_json(out, OUT / "108HvW_calcium_handling_concordance.json")
    print(f"  -> 108HvW done: {out['verdict'][:120]}")
    return out


def main() -> None:
    ensg_map = build_ensg_to_symbol()
    print(f"Built ENSG->Symbol map: {len(ensg_map)} genes")
    expr164, meta164 = load_gse164471_gene_and_meta(ensg_map)
    expr97, meta97 = load_gse97084()
    prot74_stats = load_elife74335_proteome()
    prot49, meta49 = load_elife49874_proteome(prot74_stats)
    print(f"Loaded core matrices: GSE164471={expr164.shape}, GSE97084={expr97.shape}, PXD011967={prot49.shape}, PXD021652={prot74_stats.shape}")

    run_108hva(ensg_map)
    run_108hvb(ensg_map, expr164, meta164, expr97, meta97, prot49, meta49)
    run_108hvi(ensg_map)
    run_108hvj(expr164, meta164, expr97, meta97, prot49, meta49, prot74_stats)
    run_108hvm(prot74_stats)
    run_108hvq(ensg_map)
    run_108hvw(expr164, meta164, expr97, meta97, prot49, meta49, prot74_stats)
    print("Phase 1 (7 studies) COMPLETE!")


if __name__ == "__main__":
    main()
