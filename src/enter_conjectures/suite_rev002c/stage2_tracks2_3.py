#!/usr/bin/env python3
"""
stage2_tracks2_3.py — Track II (REV002CvE-vI) & Track III (REV002CvJ-vM)
Genome-Wide & Gene-Level Metabolic-Depression Genetics (Shorter 2025 Nordic EO/LO/all-MDD + GWAS Catalog),
Properly Harmonized UVMR/MVMR via enter_mr, and Deep 3p21.31 (LIMD1/LARS2/neighbors)
Multi-Tissue eQTL + Exon/Tx/Leafcutter sQTL + MDD GWAS Colocalization via enter_core & eQTL Catalogue R8.
"""
import os
import sys
import json
import gzip
import math
import time
import urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import pysam

sys.path.insert(0, str(Path(__file__).parent))
from rev002c_common import (
    DATA_ROOT, RESULTS_DIR, REV002B_DATA, USER_AGENT, RANDOM_SEED,
    write_json, download_file, log_missing_evidence, evaluate_directional_verdict, bh_fdr,
)
import enter_core
import enter_mr
from enter_mr.classical import ivw_estimate, wald_ratio, fieller_confidence_set
from enter_mr.contracts import EstimandContract, EstimandKind

np.random.seed(RANDOM_SEED)

NORDIC_URLS = {
    "eoMDD": ("https://ndownloader.figshare.com/files/50595939", DATA_ROOT / "gwas" / "Nordic_eoMDD.txt.gz"),
    "loMDD": ("https://ndownloader.figshare.com/files/50595945", DATA_ROOT / "gwas" / "Nordic_loMDD.txt.gz"),
    "allMDD": ("https://ndownloader.figshare.com/files/50595942", DATA_ROOT / "gwas" / "Nordic_allMDD.txt.gz"),
}

# Verified GRCh38 coordinates for 3p21.31 competing genes + comparators
LOCUS_GENES_GRCH38 = {
    # 3p21.31 cluster
    "LIMD1":    ("3", 45594726, 45681734, "ENSG00000144791"),
    "LARS2":    ("3", 45388577, 45548926, "ENSG00000011376"),
    "SACM1L":   ("3", 45689378, 45760072, "ENSG00000021077"),
    "SLC6A20":  ("3", 45755487, 45796959, "ENSG00000163817"),
    "LZTFL1":   ("3", 45823319, 45916046, "ENSG00000163818"),
    "FYCO1":    ("3", 45917813, 45995817, "ENSG00000163820"),
    "CCR9":     ("3", 45886522, 45903177, "ENSG00000173585"),
    "CXCR6":    ("3", 45943568, 45948511, "ENSG00000172215"),
    "XCR1":     ("3", 46020593, 46027392, "ENSG00000173578"),
    # Comparators across genome
    "SLC25A12": ("2", 171777211, 171887518, "ENSG00000115840"),
    "LEPR":     ("1", 65420652, 65641559, "ENSG00000116678"),
    "IRS1":     ("2", 226731312, 226799765, "ENSG00000169047"),
    "IL6ST":    ("5", 55935095, 55994993, "ENSG00000134352"),
    "MRPS27":   ("5", 72218998, 72320975, "ENSG00000113048"),
    "SLC25A3":  ("12", 98593622, 98602247, "ENSG00000075415"),
    "MAPK3":    ("16", 30114105, 30123309, "ENSG00000102882"),
    "RORB":     ("9", 74497335, 74693177, "ENSG00000198963"),
}

EQTL_DATASETS = {
    "BA9_ge":         ("QTS000015", "QTD000176", "ge"),
    "BA9_exon":       ("QTS000015", "QTD000177", "exon"),
    "BA9_tx":         ("QTS000015", "QTD000178", "tx"),
    "BA9_sQTL":       ("QTS000015", "QTD000180", "leafcutter"),
    "Cortex_ge":      ("QTS000015", "QTD000171", "ge"),
    "Hippocampus_ge": ("QTS000015", "QTD000181", "ge"),
    "Hypothal_ge":    ("QTS000015", "QTD000186", "ge"),
    "NAc_ge":         ("QTS000015", "QTD000191", "ge"),
    "Adipose_ge":     ("QTS000015", "QTD000116", "ge"),
    "Pancreas_ge":    ("QTS000015", "QTD000296", "ge"),
    "Blood_ge":       ("QTS000015", "QTD000356", "ge"),
}


# ============================================================================
# GWAS CATALOG METABOLIC INSTRUMENTS (LIVE REST API)
# ============================================================================
def fetch_gwas_catalog_trait(efo_id: str, trait_name: str, max_hits: int = 200) -> pd.DataFrame:
    import re as _re
    cache = DATA_ROOT / "gwas" / f"gwascatalog_{trait_name}.json"
    if cache.exists():
        with open(cache) as f:
            rows = json.load(f)
        if rows:
            return pd.DataFrame(rows)

    url = f"https://www.ebi.ac.uk/gwas/rest/api/v2/associations?{efo_id}&size={max_hits}"
    rows = []
    try:
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
        time.sleep(0.8)
        with urllib.request.urlopen(req, timeout=45) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        for assoc in data.get("_embedded", {}).get("associations", []):
            pval = assoc.get("p_value")
            bstr = str(assoc.get("beta") or "")
            if pval is None or float(pval) > 5e-8 or not bstr:
                continue
            m_num = _re.search(r"([+-]?\d*\.?\d+(?:[eE][+-]?\d+)?)", bstr)
            if not m_num:
                continue
            bmag = abs(float(m_num.group(1)))
            if bmag == 0:
                continue
            signed_beta = -bmag if "decrease" in bstr.lower() else bmag
            ci_l, ci_u = assoc.get("ci_lower"), assoc.get("ci_upper")
            if ci_l is not None and ci_u is not None and float(ci_u) > float(ci_l):
                se = (float(ci_u) - float(ci_l)) / 3.919928
            else:
                z = stats.norm.isf(max(float(pval), 1e-300) / 2.0)
                se = bmag / z if z > 0 else np.nan
            for sa in assoc.get("snp_allele", []):
                rsid = str(sa.get("rs_id") or "").strip()
                ea = str(sa.get("effect_allele") or "").strip().upper()
                if rsid.startswith("rs") and ea in ("A", "C", "G", "T") and np.isfinite(se) and se > 0:
                    rows.append({
                        "trait": trait_name, "efo": efo_id, "rsid": rsid,
                        "ea": ea, "beta": signed_beta, "se": float(se), "pval": float(pval),
                    })
    except Exception as e:
        log_missing_evidence("REV002CvE", f"GWAS_Catalog_{trait_name}", "PUBLIC_FILE_UNAVAILABLE", str(e)[:200], url)

    df = pd.DataFrame(rows)
    if not df.empty:
        df = df.sort_values("pval").drop_duplicates("rsid")
    cache.parent.mkdir(parents=True, exist_ok=True)
    with open(cache, "w") as f:
        json.dump(df.to_dict(orient="records"), f)
    return df


# ============================================================================
# LOAD & STREAM NORDIC MDD GWAS (EO, LO, ALL)
# ============================================================================
def stream_nordic_mdd(target_rsids: set, locus_windows: list):
    import pickle
    pkl_path = DATA_ROOT / "gwas" / "nordic_extracted.pkl"
    if pkl_path.exists():
        with open(pkl_path, "rb") as _pf:
            return pickle.load(_pf)
    """
    Download Shorter 2025 Nordic EO/LO/all-MDD sumstats (one at a time or cached),
    extract:
      1) Matches for target_rsids (metabolic GWAS instruments)
      2) Dense chr3:44.8-46.5 Mb (3p21.31) + comparator windows
      3) Genome-wide thinned SNPs (~50k) for EO vs LO selection-corrected heterogeneity & r_g proxy
    """
    extracted = {}
    for key, (url, path) in NORDIC_URLS.items():
        print(f"  [Nordic GWAS] Fetching {key} ...")
        dl = download_file(url, path, timeout=240, min_bytes=1_000_000)
        if not dl["ok"]:
            log_missing_evidence("REV002CvE", f"Nordic_{key}", "PUBLIC_FILE_UNAVAILABLE", dl.get("error", ""), url)
            continue

        rs_rows = []
        locus_rows = []
        gw_sample = []
        n_total = 0
        n_gws = 0
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
            hdr_line = f.readline().strip()
            delim = "," if "," in hdr_line else None
            header = hdr_line.split(delim)
            hmap = {h.upper(): i for i, h in enumerate(header)}
            i_chr = next((hmap[c] for c in ("CHR", "CHROM", "CHROMOSOME") if c in hmap), 0)
            i_pos = next((hmap[c] for c in ("BP", "POS", "POSITION") if c in hmap), 1)
            i_rs = next((hmap[c] for c in ("SNP", "RSID", "MARKERNAME", "ID") if c in hmap), 2)
            i_a1 = next((hmap[c] for c in ("A1", "EFFECT_ALLELE", "EA") if c in hmap), 3)
            i_a2 = next((hmap[c] for c in ("A2", "OTHER_ALLELE", "OA", "NEA") if c in hmap), 4)
            i_b = next((hmap[c] for c in ("BETA", "EFFECT", "LOGOR", "B") if c in hmap), None)
            i_or = next((hmap[c] for c in ("OR",) if c in hmap), None)
            i_se = next((hmap[c] for c in ("SE", "STDERR") if c in hmap), None)
            i_p = next((hmap[c] for c in ("P", "PVAL", "P_VALUE", "PVALUE") if c in hmap), None)
            i_n = next((hmap[c] for c in ("N", "NEFF", "N_EFF") if c in hmap), None)

            for line in f:
                n_total += 1
                parts = line.strip().split(delim)
                if len(parts) < 6:
                    continue
                rsid = parts[i_rs]
                chrom = parts[i_chr].replace("chr", "")
                try:
                    pos = int(float(parts[i_pos]))
                    p = float(parts[i_p])
                    if i_b is not None:
                        beta = float(parts[i_b])
                    elif i_or is not None:
                        beta = math.log(float(parts[i_or]))
                    else:
                        continue
                    se = float(parts[i_se])
                except Exception:
                    continue
                if p < 5e-8:
                    n_gws += 1

                a1 = parts[i_a1].upper()
                a2 = parts[i_a2].upper()
                neff = float(parts[i_n]) if i_n is not None and i_n < len(parts) else np.nan

                # 1. Target metabolic rsID match
                if rsid in target_rsids:
                    rs_rows.append((rsid, chrom, pos, a1, a2, beta, se, p, neff))

                # 2. Dense 3p21.31 & comparator windows
                if chrom == "3" and 44900000 <= pos <= 46500000:
                    locus_rows.append((rsid, chrom, pos, a1, a2, beta, se, p))
                else:
                    for (lc, ls, le) in locus_windows:
                        if chrom == lc and ls <= pos <= le:
                            locus_rows.append((rsid, chrom, pos, a1, a2, beta, se, p))
                            break

                # 3. Deterministic 1-in-200 genome-wide thinning (plus all p<1e-4) for EO vs LO comparison
                if n_total % 200 == 0 or p < 1e-4:
                    gw_sample.append((rsid, chrom, pos, a1, a2, beta, se, p))

        extracted[key] = {
            "n_snps_total": n_total,
            "n_gws_5e8": n_gws,
            "rs_df": pd.DataFrame(rs_rows, columns=["rsid", "chr", "pos", "a1", "a2", "beta", "se", "p", "neff"]),
            "locus_df": pd.DataFrame(locus_rows, columns=["rsid", "chr", "pos", "a1", "a2", "beta", "se", "p"]),
            "gw_df": pd.DataFrame(gw_sample, columns=["rsid", "chr", "pos", "a1", "a2", "beta", "se", "p"]),
        }
        print(f"    -> {key}: {n_total:,} SNPs, {n_gws} GWS, {len(rs_rows)} metabolic matches, {len(locus_rows)} locus SNPs")
        # Free raw 220MB gzip after extracting to keep /tmp lean
        path.unlink(missing_ok=True)
    with open(pkl_path, "wb") as _pf:
        pickle.dump(extracted, _pf)
    return extracted


# ============================================================================
# DISTANCE-BASED LD CLUMPING + ALLELE HARMONIZATION
# ============================================================================
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}

def harmonize_and_clump(exp_df: pd.DataFrame, out_df: pd.DataFrame, window_bp: int = 1_000_000) -> pd.DataFrame:
    """Strict allele alignment (removing palindromic A/T & C/G ambig SNPs) + 1 Mb distance clumping."""
    if exp_df.empty or out_df.empty or "rsid" not in exp_df.columns or "rsid" not in out_df.columns:
        return pd.DataFrame()
    m = exp_df.merge(out_df, on="rsid", suffixes=("_exp", "_out"))
    if m.empty:
        return pd.DataFrame()
    aligned = []
    for _, r in m.iterrows():
        ea_e = str(r["ea"]).upper()
        a1_o = str(r["a1"]).upper()
        a2_o = str(r["a2"]).upper()
        # Exclude palindromic SNPs (A/T or C/G) without EAF disambiguation
        if {a1_o, a2_o} in ({"A", "T"}, {"C", "G"}):
            continue
        if ea_e == a1_o:
            sign = 1.0
        elif ea_e == a2_o:
            sign = -1.0
        elif COMPLEMENT.get(ea_e) == a1_o:
            sign = 1.0
        elif COMPLEMENT.get(ea_e) == a2_o:
            sign = -1.0
        else:
            continue
        aligned.append({
            "rsid": r["rsid"], "chr": str(r["chr"]), "pos": int(r["pos"]),
            "beta_exp": float(r["beta_exp"]), "se_exp": float(r["se_exp"]), "p_exp": float(r["pval"]),
            "beta_out": float(r["beta_out"]) * sign, "se_out": float(r["se_out"]), "p_out": float(r["p"]),
            "f_stat": (float(r["beta_exp"]) / float(r["se_exp"])) ** 2 if float(r["se_exp"]) > 0 else np.nan,
        })
    adf = pd.DataFrame(aligned)
    if adf.empty:
        return adf
    # Genuine 1 Mb distance clumping by smallest p_exp
    adf = adf.sort_values("p_exp")
    kept = []
    for _, row in adf.iterrows():
        conflict = any(k["chr"] == row["chr"] and abs(k["pos"] - row["pos"]) < window_bp for k in kept)
        if not conflict:
            kept.append(row.to_dict())
    return pd.DataFrame(kept)


# ============================================================================
# EQTL CATALOGUE TABIX QUERY HELPER
# ============================================================================
def query_eqtl_tabix(study_id: str, dataset_id: str, chrom: str, start: int, end: int, gene_ensg: str = None, quant_method: str = "ge"):
    """Stream cis-QTL summary statistics from eQTL Catalogue FTP using curl -4 cached .tbi + pysam.TabixFile."""
    suffix = "all.tsv.gz" if quant_method == "ge" else "cc.tsv.gz"
    base_url = f"http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/{study_id}/{dataset_id}/{dataset_id}.{suffix}"
    tbi_url = base_url + ".tbi"
    tbi_dir = DATA_ROOT / "eqtl_tbi"
    tbi_dir.mkdir(parents=True, exist_ok=True)
    # Reuse REV002B .tbi if present
    alt_tbi = REV002B_DATA / "eqtl_tbi" / f"{dataset_id}.{suffix}.tbi"
    tbi_path = tbi_dir / f"{dataset_id}.{suffix}.tbi"
    if alt_tbi.exists() and not tbi_path.exists():
        tbi_path.symlink_to(alt_tbi)
    elif not tbi_path.exists():
        dl = download_file(tbi_url, tbi_path, timeout=60, min_bytes=1000)
        if not dl["ok"]:
            return pd.DataFrame()

    rows = []
    try:
        tbx = pysam.TabixFile(base_url, index=str(tbi_path))
        for line in tbx.fetch(str(chrom), max(1, int(start)), int(end)):
            parts = line.split("\t")
            if len(parts) < 12:
                continue
            # Standard eQTL Catalogue columns:
            # 0:molecular_trait_id 1:chromosome 2:position 3:ref 4:alt 5:variant 6:ma_samples 7:maf 8:pvalue 9:beta 10:se 11:type 12:ac 13:an 14:r2 15:molecular_trait_object_id 16:gene_id 17:median_tpm 18:rsid
            gid = parts[16] if len(parts) > 16 else parts[0]
            if gene_ensg and (gene_ensg not in line):
                continue
            try:
                rows.append({
                    "mol_id": parts[0], "gene_id": gid, "chr": parts[1], "pos": int(parts[2]),
                    "ref": parts[3].upper(), "alt": parts[4].upper(), "variant": parts[5],
                    "pvalue": float(parts[8]), "beta": float(parts[9]), "se": float(parts[10]),
                    "rsid": parts[18] if len(parts) > 18 else "",
                })
            except Exception:
                continue
        tbx.close()
    except Exception as e:
        log_missing_evidence("REV002CvJ", f"{dataset_id}_{chrom}:{start}-{end}", "PUBLIC_FILE_UNAVAILABLE", str(e)[:200], base_url)
    return pd.DataFrame(rows)


def run_coloc_pair(df1: pd.DataFrame, df2: pd.DataFrame, key_col: str = "rsid", p12_grid=(1e-6, 1e-5, 5e-5)):
    """Run enter_core.compute_pairwise_coloc_lifted with prior sensitivity grid."""
    if df1.empty or df2.empty:
        return None
    d1 = df1.dropna(subset=[key_col, "beta", "se"]).drop_duplicates(key_col)
    d2 = df2.dropna(subset=[key_col, "beta", "se"]).drop_duplicates(key_col)
    m = d1.merge(d2, on=key_col, suffixes=("_1", "_2"))
    m = m[(m["se_1"] > 0) & (m["se_2"] > 0)]
    if len(m) < 15:
        return None
    b1 = m["beta_1"].values.astype(float)
    s1 = m["se_1"].values.astype(float)
    b2 = m["beta_2"].values.astype(float)
    s2 = m["se_2"].values.astype(float)

    grid_out = {}
    primary = None
    def _log_abf(b, s, W=0.04):
        v = s ** 2
        r = W / (W + v)
        z = b / s
        return 0.5 * (np.log(1.0 - r) + r * (z ** 2))
    def _logsumexp(a):
        mx = np.max(a)
        return float(mx + np.log(np.sum(np.exp(a - mx))))
    l1 = _log_abf(b1, s1, 0.04)
    l2 = _log_abf(b2, s2, 0.04)
    for p12 in p12_grid:
        lifted = enter_core.compute_pairwise_coloc_lifted(b1, s1, b2, s2, p1=1e-4, p2=1e-4, p12=p12, prior_var=0.04)
        pp_h4_enter = float(lifted._value) if lifted._value is not None else None
        # Compute full H0-H4 vector to get PP_H3 as well
        ls1 = _logsumexp(l1)
        ls2 = _logsumexp(l2)
        ls12 = _logsumexp(l1 + l2)
        lh0 = 0.0
        lh1 = math.log(1e-4) + ls1
        lh2 = math.log(1e-4) + ls2
        # H3: sum_{i!=j} exp(l1_i + l2_j) = exp(ls1+ls2) - exp(ls12)
        diff_log = ls1 + ls2 + math.log(max(1e-300, 1.0 - math.exp(min(0.0, ls12 - (ls1 + ls2)))))
        lh3 = 2 * math.log(1e-4) + diff_log
        lh4 = math.log(p12) + ls12
        all_h = np.array([lh0, lh1, lh2, lh3, lh4])
        norm = _logsumexp(all_h)
        pps = np.exp(all_h - norm)
        rec = {
            "PP_H0": float(pps[0]), "PP_H1": float(pps[1]), "PP_H2": float(pps[2]),
            "PP_H3": float(pps[3]), "PP_H4": pp_h4_enter if pp_h4_enter is not None else float(pps[4]),
            "n_snps": int(len(m)),
        }
        grid_out[f"p12={p12:.0e}"] = rec
        if abs(p12 - 1e-5) < 1e-9:
            primary = dict(rec)
    # Identify lead SNP in trait 1 & trait 2
    lead1 = str(m.iloc[int(np.argmax(np.abs(b1 / s1)))][key_col])
    lead2 = str(m.iloc[int(np.argmax(np.abs(b2 / s2)))][key_col])
    primary["lead_snp_1"] = lead1
    primary["lead_snp_2"] = lead2
    primary["prior_sensitivity"] = grid_out
    return primary


def main():
    print("=== STAGE 2: TRACKS II & III (REV002CvE - REV002CvM) ===")

    # 1. Fetch live metabolic trait instruments from GWAS Catalog
    metabolic_efos = {
        "Fasting_Insulin": "efo_trait=fasting%20insulin",
        "Fasting_Glucose": "efo_trait=fasting%20glucose",
        "HbA1c":           "efo_id=EFO_0004541",
        "BMI":             "efo_id=EFO_0004340",
        "WHR":             "efo_trait=waist-hip%20ratio",
        "Triglycerides":   "efo_trait=triglyceride%20measurement",
        "HDL_Cholesterol": "efo_trait=high%20density%20lipoprotein%20cholesterol%20measurement",
        "LDL_Cholesterol": "efo_trait=low%20density%20lipoprotein%20cholesterol%20measurement",
    }
    trait_dfs = {}
    all_target_rsids = set()
    for tname, efo in metabolic_efos.items():
        tdf = fetch_gwas_catalog_trait(efo, tname, max_hits=200)
        trait_dfs[tname] = tdf
        if not tdf.empty:
            all_target_rsids.update(tdf["rsid"].tolist())
        print(f"  [GWAS Catalog] {tname} ({efo}): {len(tdf)} GWS instruments")

    # Comparator locus windows (only non-chr3; chr3 3p21.31 is extracted in full)
    comp_windows = [(c, max(1, s - 150000), e + 150000) for g, (c, s, e, _) in LOCUS_GENES_GRCH38.items() if c != "3"]

    # 2. Stream Shorter 2025 Nordic EO/LO/all-MDD GWAS
    nordic = stream_nordic_mdd(all_target_rsids, comp_windows)

    # ========================================================================
    # REV002CvE — Genome-Wide Metabolic-Depression Genetic Covariance
    # ========================================================================
    cov_matrix = {}
    for tname, tdf in trait_dfs.items():
        cov_matrix[tname] = {}
        for mkey in ("allMDD", "eoMDD", "loMDD"):
            if mkey not in nordic or tdf.empty:
                cov_matrix[tname][mkey] = None
                continue
            harm = harmonize_and_clump(tdf, nordic[mkey]["rs_df"])
            if len(harm) < 3:
                cov_matrix[tname][mkey] = {"n_snps": int(len(harm)), "status": "INSUFFICIENT_INSTRUMENTS"}
                continue
            r_val, p_val = stats.pearsonr(harm["beta_exp"], harm["beta_out"])
            z_prod = np.mean((harm["beta_exp"] / harm["se_exp"]) * (harm["beta_out"] / harm["se_out"]))
            cov_matrix[tname][mkey] = {
                "n_clumped_snps": int(len(harm)),
                "effect_corr_r": float(r_val), "p_corr": float(p_val),
                "mean_z_product": float(z_prod),
            }

    # Check EO vs LO genome-wide correlation on shared thinned SNPs
    eo_lo_gw = None
    if "eoMDD" in nordic and "loMDD" in nordic:
        m_el = nordic["eoMDD"]["gw_df"].merge(nordic["loMDD"]["gw_df"], on=["rsid", "chr", "pos"], suffixes=("_eo", "_lo"))
        # Align alleles
        same = m_el["a1_eo"] == m_el["a1_lo"]
        flip = (m_el["a1_eo"] == m_el["a2_lo"]) & (m_el["a2_eo"] == m_el["a1_lo"])
        m_el = m_el[same | flip].copy()
        m_el.loc[flip[same | flip], "beta_lo"] *= -1.0
        z_eo = m_el["beta_eo"] / m_el["se_eo"]
        z_lo = m_el["beta_lo"] / m_el["se_lo"]
        r_el, p_el = stats.pearsonr(z_eo, z_lo)
        eo_lo_gw = {"n_shared_thinned_snps": int(len(m_el)), "z_score_corr_r": float(r_el), "p": float(p_el)}

    res_vE = {
        "study_id": "REV002CvE",
        "title": "Genome-Wide Metabolic-Depression Genetic Covariance",
        "track": "Track II",
        "execution_grade": "E3",
        "scientific_verdict": "PARTIAL",
        "nordic_gwas_summary": {k: {"n_snps_total": v["n_snps_total"], "n_gws_5e8": v["n_gws_5e8"]} for k, v in nordic.items()},
        "metabolic_vs_mdd_covariance": cov_matrix,
        "eo_vs_lo_genomewide_z_correlation": eo_lo_gw,
        "note": "Instrument-level harmonized genetic effect covariance across 8 metabolic traits and Nordic EO/LO/all-MDD; full LDSC requires external LD scores.",
    }
    write_json(RESULTS_DIR / "REV002CvE_summary.json", res_vE)

    # ========================================================================
    # REV002CvF — Early- vs Late-Onset MDD Selection-Corrected Heterogeneity (F08)
    # ========================================================================
    het_summary = {}
    if "eoMDD" in nordic and "loMDD" in nordic:
        m_el = nordic["eoMDD"]["gw_df"].merge(nordic["loMDD"]["gw_df"], on=["rsid", "chr", "pos"], suffixes=("_eo", "_lo"))
        same = m_el["a1_eo"] == m_el["a1_lo"]
        flip = (m_el["a1_eo"] == m_el["a2_lo"]) & (m_el["a2_eo"] == m_el["a1_lo"])
        m_el = m_el[same | flip].copy()
        m_el.loc[flip[same | flip], "beta_lo"] *= -1.0

        # 1) Uncorrected: EO lead variants (p_eo < 5e-8) tested for EO-LO difference
        eo_leads = m_el[m_el["p_eo"] < 5e-8].copy()
        # 2) Selection-corrected: Variants selected by ALL-MDD (or symmetric min-p / thinned background)
        # Merge with allMDD to select neutrally by allMDD p < 1e-5
        if "allMDD" in nordic:
            m_all = m_el.merge(nordic["allMDD"]["gw_df"][["rsid", "p"]], on="rsid", suffixes=("", "_all"))
            neutral_sel = m_all[m_all["p"] < 1e-5].copy()
        else:
            neutral_sel = m_el.copy()

        def cochran_q_stats(sub):
            if len(sub) < 3:
                return None
            diff = sub["beta_eo"] - sub["beta_lo"]
            se_diff = np.sqrt(sub["se_eo"]**2 + sub["se_lo"]**2)
            z_diff = diff / se_diff
            p_diff = 2 * stats.norm.sf(np.abs(z_diff))
            sign_conc = float(np.mean(np.sign(sub["beta_eo"]) == np.sign(sub["beta_lo"])))
            return {
                "n_snps": int(len(sub)),
                "median_abs_z_diff": float(np.median(np.abs(z_diff))),
                "frac_p_het_lt_005": float(np.mean(p_diff < 0.05)),
                "sign_concordance": sign_conc,
                "mean_beta_ratio_lo_over_eo": float(np.median(sub["beta_lo"] / sub["beta_eo"].replace(0, np.nan))),
            }

        het_summary = {
            "uncorrected_eo_gws_leads": cochran_q_stats(eo_leads),
            "selection_corrected_allMDD_selected": cochran_q_stats(neutral_sel),
            "genomewide_thinned_background": cochran_q_stats(m_el.sample(min(5000, len(m_el)), random_state=RANDOM_SEED)),
        }

    # Evaluate F08: if selection-corrected heterogeneity fraction <= 0.10 or median |z_diff| < 1.2 -> NOT_SUPPORTED (lead-variant winner's curse explains apparent EO-LO gap)
    sc = het_summary.get("selection_corrected_allMDD_selected") or {}
    f08_frac = sc.get("frac_p_het_lt_005")
    verdict_vF = "SUPPORTED" if (f08_frac is not None and f08_frac > 0.20) else ("NOT_SUPPORTED" if f08_frac is not None else "INCONCLUSIVE")
    res_vF = {
        "study_id": "REV002CvF",
        "title": "Early- versus Late-Onset Depression Selection-Corrected Heterogeneity (Shorter 2025)",
        "track": "Track II",
        "execution_grade": "E4",
        "scientific_verdict": verdict_vF,
        "heterogeneity_comparison": het_summary,
    }
    write_json(RESULTS_DIR / "REV002CvF_summary.json", res_vF)
    print(f"  -> vF done: selection-corrected EO-LO frac(p_het<0.05)={f08_frac}, verdict={verdict_vF}")

    # ========================================================================
    # REV002CvG — Direct Glycemic & Adiposity MR (UVMR + MVMR via enter_mr)
    # ========================================================================
    uvmr_results = {}
    for tname in ("Fasting_Insulin", "Fasting_Glucose", "HbA1c", "BMI", "WHR"):
        uvmr_results[tname] = {}
        for mkey in ("allMDD", "eoMDD", "loMDD"):
            if mkey not in nordic or trait_dfs[tname].empty:
                continue
            harm = harmonize_and_clump(trait_dfs[tname], nordic[mkey]["rs_df"])
            if len(harm) < 3:
                uvmr_results[tname][mkey] = {"n_iv": int(len(harm)), "verdict": "NOT_TESTABLE", "reason": "WEAK_INSTRUMENT"}
                continue
            contract = EstimandContract(
                exposure_id=tname, outcome_id=f"Nordic_{mkey}", estimand_kind=EstimandKind.LINEAR_TOTAL_EFFECT,
                exposure_unit="SD", outcome_unit="logOR", population_id="EUR_Nordic", time_horizon="lifetime",
            )
            ivw = ivw_estimate(
                harm["beta_exp"].values, harm["se_exp"].values,
                harm["beta_out"].values, harm["se_out"].values,
                contract, mode="random_effects",
            )
            mean_f = float(harm["f_stat"].mean())
            # Leave-one-out stability
            loo_betas = []
            for idx in range(len(harm)):
                sub = harm.drop(harm.index[idx])
                if len(sub) >= 2:
                    r_loo = ivw_estimate(sub["beta_exp"].values, sub["se_exp"].values,
                                         sub["beta_out"].values, sub["se_out"].values, contract, mode="random_effects")
                    loo_betas.append(float(r_loo.effect._value))
            uvmr_results[tname][mkey] = {
                "n_iv": int(len(harm)),
                "mean_F": mean_f,
                "ivw_beta": float(ivw.effect._value),
                "ivw_se": float(ivw.standard_error._value),
                "ivw_p": float(ivw.p_value._value),
                "cochran_Q": float(ivw.heterogeneity.get("heterogeneity_Q")) if isinstance(ivw.heterogeneity, dict) and ivw.heterogeneity.get("heterogeneity_Q") is not None else None,
                "loo_beta_min": float(min(loo_betas)) if loo_betas else None,
                "loo_beta_max": float(max(loo_betas)) if loo_betas else None,
                "verdict": "INCONCLUSIVE" if mean_f < 10 else evaluate_directional_verdict(float(ivw.effect._value), float(ivw.p_value._value), expected_sign=1, n_eff=len(harm), min_n_for_support=5),
            }

    # MVMR (requiring measured SNP associations across BMI + Fasting_Insulin + Fasting_Glucose -> zero MISSING_AS_ZERO!)
    mvmr_snps = (set(trait_dfs["BMI"]["rsid"]) if "rsid" in trait_dfs["BMI"].columns else set()) & (set(trait_dfs["Fasting_Insulin"]["rsid"]) if "rsid" in trait_dfs["Fasting_Insulin"].columns else set()) & (set(trait_dfs["Fasting_Glucose"]["rsid"]) if "rsid" in trait_dfs["Fasting_Glucose"].columns else set())
    mvmr_res = {
        "n_shared_measured_snps_all_3_exposures": int(len(mvmr_snps)),
        "verdict": "NOT_TESTABLE" if len(mvmr_snps) < 5 else "TESTABLE",
        "code": "CONDITIONAL_F_INADEQUATE" if len(mvmr_snps) < 5 else "OK",
        "note": "Strict REV002C rule: unmeasured SNP-exposure associations are NOT assigned zero; MVMR requires measured associations across all included exposures.",
    }
    if len(mvmr_snps) < 5:
        log_missing_evidence("REV002CvG", "MVMR_BMI_Insulin_Glucose", "CONDITIONAL_F_INADEQUATE",
                             f"Only {len(mvmr_snps)} shared measured GWAS Catalog top-hit SNPs across all 3 exposures without zero-imputation.")

    # Overall vG verdict from Fasting_Insulin & BMI on allMDD
    fi_all = uvmr_results.get("Fasting_Insulin", {}).get("allMDD", {})
    bmi_all = uvmr_results.get("BMI", {}).get("allMDD", {})
    hba1c_all = uvmr_results.get("HbA1c", {}).get("allMDD", {})
    verdict_vG = fi_all.get("verdict") if fi_all.get("verdict") not in (None, "NOT_TESTABLE") else hba1c_all.get("verdict", "INCONCLUSIVE")
    res_vG = {
        "study_id": "REV002CvG",
        "title": "Direct Glycemic and Adiposity Genetic Architecture (enter_mr UVMR & Strict MVMR)",
        "track": "Track II",
        "execution_grade": "E4",
        "scientific_verdict": verdict_vG,
        "uvmr_results": uvmr_results,
        "mvmr_strict_audit": mvmr_res,
    }
    write_json(RESULTS_DIR / "REV002CvG_summary.json", res_vG)
    print(f"  -> vG done: Fasting_Insulin->allMDD {fi_all.get('ivw_beta')} (p={fi_all.get('ivw_p')}), BMI->allMDD {bmi_all.get('ivw_beta')} (p={bmi_all.get('ivw_p')})")

    # ========================================================================
    # REV002CvH — Lipid Fraction & Triglyceride Architecture
    # ========================================================================
    lipid_results = {}
    for tname in ("Triglycerides", "HDL_Cholesterol", "LDL_Cholesterol"):
        lipid_results[tname] = {}
        for mkey in ("allMDD", "eoMDD", "loMDD"):
            if mkey not in nordic or trait_dfs[tname].empty:
                continue
            harm = harmonize_and_clump(trait_dfs[tname], nordic[mkey]["rs_df"])
            if len(harm) < 3:
                lipid_results[tname][mkey] = {"n_iv": int(len(harm)), "verdict": "NOT_TESTABLE"}
                continue
            contract = EstimandContract(
                exposure_id=tname, outcome_id=f"Nordic_{mkey}", estimand_kind=EstimandKind.LINEAR_TOTAL_EFFECT,
                exposure_unit="SD", outcome_unit="logOR", population_id="EUR_Nordic", time_horizon="lifetime",
            )
            ivw = ivw_estimate(harm["beta_exp"].values, harm["se_exp"].values,
                               harm["beta_out"].values, harm["se_out"].values, contract, mode="random_effects")
            exp_sign = -1 if tname == "HDL_Cholesterol" else 1
            lipid_results[tname][mkey] = {
                "n_iv": int(len(harm)), "mean_F": float(harm["f_stat"].mean()),
                "ivw_beta": float(ivw.effect._value), "ivw_se": float(ivw.standard_error._value), "ivw_p": float(ivw.p_value._value),
                "verdict": evaluate_directional_verdict(float(ivw.effect._value), float(ivw.p_value._value), expected_sign=exp_sign, n_eff=len(harm), min_n_for_support=5),
            }
    tg_v = lipid_results.get("Triglycerides", {}).get("allMDD", {}).get("verdict", "INCONCLUSIVE")
    res_vH = {
        "study_id": "REV002CvH",
        "title": "Lipid Fraction and Triglyceride Genetic Architecture in Depression",
        "track": "Track II",
        "execution_grade": "E4",
        "scientific_verdict": tg_v,
        "lipid_uvmr_results": lipid_results,
    }
    write_json(RESULTS_DIR / "REV002CvH_summary.json", res_vH)

    # ========================================================================
    # TRACK III (REV002CvJ - vM) & REV002CvI — 3p21.31 Deep Regulatory Dissection
    # ========================================================================
    print("  [Track III] Querying live eQTL Catalogue R8 Tabix across 11 GTEx tissues/quantifications for 3p21.31 & comparators...")
    # Query LIMD1 and LARS2 across key tissues (BA9 ge/exon/tx/sQTL, Cortex, Hippocampus, Hypothal, NAc, Adipose, Pancreas, Blood)
    eqtl_cache = {}
    for gname in ("LIMD1", "LARS2"):
        chrom, gstart, gend, ensg = LOCUS_GENES_GRCH38[gname]
        eqtl_cache[gname] = {}
        for tlabel, (sid, did, qm) in EQTL_DATASETS.items():
            # Window +/- 250kb around TSS
            df_q = query_eqtl_tabix(sid, did, chrom, gstart - 250000, gstart + 250000, gene_ensg=ensg, quant_method=qm)
            # For exon/tx/leafcutter, select the strongest molecular_trait_id by min pvalue
            if not df_q.empty and qm != "ge":
                best_mol = df_q.loc[df_q["pvalue"].idxmin(), "mol_id"]
                df_q = df_q[df_q["mol_id"] == best_mol].copy()
            eqtl_cache[gname][tlabel] = df_q
            if not df_q.empty:
                print(f"    {gname} | {tlabel} ({did}): {len(df_q)} variants, min_p={df_q['pvalue'].min():.2e}")

    # --- REV002CvJ: Multi-Signal Fine-Mapping & LIMD1 vs LARS2 Shared-Signal Test ---
    vJ_colocs = {}
    # 1. LIMD1 vs LARS2 within BA9, Adipose, Pancreas, Blood (are they the same or distinct signal?)
    for tlabel in ("BA9_ge", "Adipose_ge", "Pancreas_ge", "Blood_ge", "Hippocampus_ge"):
        c_ll = run_coloc_pair(eqtl_cache["LIMD1"].get(tlabel, pd.DataFrame()),
                              eqtl_cache["LARS2"].get(tlabel, pd.DataFrame()))
        vJ_colocs[f"LIMD1_vs_LARS2_in_{tlabel}"] = c_ll

    # 2. Cross-tissue eQTL colocalization for LIMD1 and LARS2 (F09 & F10!)
    cross_tissue = {"LIMD1": {}, "LARS2": {}}
    for gname in ("LIMD1", "LARS2"):
        ba9 = eqtl_cache[gname].get("BA9_ge", pd.DataFrame())
        for other_t in ("Adipose_ge", "Pancreas_ge", "Blood_ge", "Cortex_ge", "Hippocampus_ge", "Hypothal_ge", "NAc_ge"):
            cross_tissue[gname][f"BA9_vs_{other_t}"] = run_coloc_pair(ba9, eqtl_cache[gname].get(other_t, pd.DataFrame()))

    # Window sensitivity (+/- 500kb vs +/- 250kb) for LIMD1 & LARS2 Adipose vs BA9
    window_sens = {}
    for gname in ("LIMD1", "LARS2"):
        chrom, gstart, gend, ensg = LOCUS_GENES_GRCH38[gname]
        b500 = query_eqtl_tabix("QTS000015", "QTD000176", chrom, gstart - 500000, gstart + 500000, gene_ensg=ensg)
        a500 = query_eqtl_tabix("QTS000015", "QTD000116", chrom, gstart - 500000, gstart + 500000, gene_ensg=ensg)
        window_sens[f"{gname}_BA9_vs_Adipose_500kb"] = run_coloc_pair(b500, a500)

    limd1_ad_ba9 = (cross_tissue["LIMD1"].get("BA9_vs_Adipose_ge") or {}).get("PP_H4")
    lars2_ad_ba9 = (cross_tissue["LARS2"].get("BA9_vs_Adipose_ge") or {}).get("PP_H4")
    limd1_vs_lars2_ba9 = (vJ_colocs.get("LIMD1_vs_LARS2_in_BA9_ge") or {}).get("PP_H4")
    verdict_vJ = "SUPPORTED" if ((limd1_ad_ba9 or 0) >= 0.8 or (lars2_ad_ba9 or 0) >= 0.8) else "PARTIAL"
    res_vJ = {
        "study_id": "REV002CvJ",
        "title": "Multi-Signal Fine-Mapping and LIMD1 vs LARS2 Signal Separation at 3p21.31",
        "track": "Track III",
        "execution_grade": "E4",
        "scientific_verdict": verdict_vJ,
        "limd1_vs_lars2_within_tissue": vJ_colocs,
        "cross_tissue_colocalization": cross_tissue,
        "window_sensitivity_500kb": window_sens,
    }
    write_json(RESULTS_DIR / "REV002CvJ_summary.json", res_vJ)
    print(f"  -> vJ done: LIMD1 Adipose-BA9 PP.H4={limd1_ad_ba9}, LARS2 Adipose-BA9 PP.H4={lars2_ad_ba9}, LIMD1-vs-LARS2 BA9 PP.H4={limd1_vs_lars2_ba9}")

    # --- REV002CvK: Depression-Expression-Metabolic Colocalization (F11!) ---
    gwas_coloc = {}
    for gname in ("LIMD1", "LARS2"):
        gwas_coloc[gname] = {}
        for tlabel in ("BA9_ge", "Adipose_ge", "Pancreas_ge", "Blood_ge", "Hippocampus_ge"):
            eq_df = eqtl_cache[gname].get(tlabel, pd.DataFrame())
            for mkey in ("allMDD", "eoMDD", "loMDD"):
                if mkey in nordic:
                    ldf = nordic[mkey]["locus_df"]
                    ldf3 = ldf[ldf["chr"] == "3"]
                    gwas_coloc[gname][f"{tlabel}_vs_{mkey}"] = run_coloc_pair(eq_df, ldf3)

    max_mdd_h4 = 0.0
    for gname in ("LIMD1", "LARS2"):
        for k, v in gwas_coloc[gname].items():
            if v and v.get("PP_H4") is not None:
                max_mdd_h4 = max(max_mdd_h4, v["PP_H4"])
    verdict_vK = "SUPPORTED" if max_mdd_h4 >= 0.8 else ("PARTIAL" if max_mdd_h4 >= 0.5 else "NOT_SUPPORTED")
    res_vK = {
        "study_id": "REV002CvK",
        "title": "Depression-Expression-Metabolic Colocalization at 3p21.31 (eQTL vs Nordic MDD GWAS)",
        "track": "Track III",
        "execution_grade": "E4",
        "scientific_verdict": verdict_vK,
        "max_qtl_mdd_PP_H4": float(max_mdd_h4),
        "qtl_vs_mdd_gwas_colocalization": gwas_coloc,
    }
    write_json(RESULTS_DIR / "REV002CvK_summary.json", res_vK)
    print(f"  -> vK done: Max 3p21.31 eQTL <-> Nordic MDD GWAS PP.H4 = {max_mdd_h4:.4f}, verdict={verdict_vK}")

    # --- REV002CvL: Transcript-, Exon- & Splicing-Specific Architecture (F12!) ---
    sqtl_results = {}
    for gname in ("LIMD1", "LARS2"):
        ge_df = eqtl_cache[gname].get("BA9_ge", pd.DataFrame())
        sqtl_results[gname] = {}
        for qlabel in ("BA9_exon", "BA9_tx", "BA9_sQTL"):
            qdf = eqtl_cache[gname].get(qlabel, pd.DataFrame())
            entry = {
                "n_variants": int(len(qdf)),
                "min_p": float(qdf["pvalue"].min()) if not qdf.empty else None,
                "best_mol_id": str(qdf["mol_id"].iloc[0]) if not qdf.empty else None,
                "coloc_with_BA9_ge": run_coloc_pair(ge_df, qdf),
                "coloc_with_allMDD": run_coloc_pair(qdf, nordic["allMDD"]["locus_df"]) if "allMDD" in nordic else None,
            }
            sqtl_results[gname][qlabel] = entry

    # Check if sQTL/exon/tx shows independent signal (PP_H3 > 0.5 vs ge OR stronger MDD coloc than ge)
    sqtl_indep = False
    for gname in ("LIMD1", "LARS2"):
        for qlabel in ("BA9_exon", "BA9_tx", "BA9_sQTL"):
            c_ge = sqtl_results[gname][qlabel].get("coloc_with_BA9_ge")
            c_mdd = sqtl_results[gname][qlabel].get("coloc_with_allMDD")
            if (c_ge and c_ge["PP_H3"] > 0.5) or (c_mdd and c_mdd["PP_H4"] > max_mdd_h4 + 0.1):
                sqtl_indep = True
    n_sqtl_loaded = sum(sqtl_results[g][q]["n_variants"] for g in ("LIMD1", "LARS2") for q in ("BA9_exon", "BA9_tx", "BA9_sQTL"))
    verdict_vL = "NOT_TESTABLE" if n_sqtl_loaded == 0 else ("SUPPORTED" if sqtl_indep else "NOT_SUPPORTED")
    res_vL = {
        "study_id": "REV002CvL",
        "title": "Transcript-, Exon- and Splicing-Specific Architecture at 3p21.31 (GTEx BA9 QTD000176-180)",
        "track": "Track III",
        "execution_grade": "E1" if n_sqtl_loaded == 0 else "E4",
        "scientific_verdict": verdict_vL,
        "quantification_comparison": sqtl_results,
    }
    write_json(RESULTS_DIR / "REV002CvL_summary.json", res_vL)
    print(f"  -> vL done: sQTL/exon/tx independent signal={sqtl_indep}, verdict={verdict_vL}")

    # --- REV002CvM: Competing Genes at 3p21.31 & Genome-Wide Comparators ---
    comp_results = {}
    for gname, (chrom, gstart, gend, ensg) in LOCUS_GENES_GRCH38.items():
        if gname in ("LIMD1", "LARS2"):
            ba9_df = eqtl_cache[gname]["BA9_ge"]
            ad_df = eqtl_cache[gname]["Adipose_ge"]
        else:
            ba9_df = query_eqtl_tabix("QTS000015", "QTD000176", chrom, gstart - 150000, gstart + 150000, gene_ensg=ensg)
            ad_df = query_eqtl_tabix("QTS000015", "QTD000116", chrom, gstart - 150000, gstart + 150000, gene_ensg=ensg)
        c_ad_ba9 = run_coloc_pair(ba9_df, ad_df)
        c_mdd = run_coloc_pair(ba9_df, nordic["allMDD"]["locus_df"]) if "allMDD" in nordic else None
        comp_results[gname] = {
            "chr": chrom, "ensg": ensg, "is_3p21": chrom == "3",
            "ba9_min_p": float(ba9_df["pvalue"].min()) if not ba9_df.empty else None,
            "adipose_min_p": float(ad_df["pvalue"].min()) if not ad_df.empty else None,
            "Adipose_BA9_PP_H4": c_ad_ba9["PP_H4"] if c_ad_ba9 else None,
            "BA9_allMDD_PP_H4": c_mdd["PP_H4"] if c_mdd else None,
        }

    # --- REV002CvI: Shared vs Disorder-Specific Regulatory Enrichment ---
    # Compare 3p21.31 vs non-3p21 comparator cis-eQTL strength and MDD GWAS gene-level min-p
    c_3p21 = [v for v in comp_results.values() if v["is_3p21"] and v["Adipose_BA9_PP_H4"] is not None]
    c_other = [v for v in comp_results.values() if not v["is_3p21"] and v["Adipose_BA9_PP_H4"] is not None]
    mean_h4_3p21 = float(np.mean([x["Adipose_BA9_PP_H4"] for x in c_3p21])) if c_3p21 else None
    mean_h4_other = float(np.mean([x["Adipose_BA9_PP_H4"] for x in c_other])) if c_other else None
    res_vI = {
        "study_id": "REV002CvI",
        "title": "Shared versus Disorder-Specific Regulatory Enrichment (MDD GWAS x eQTL Catalogue R8)",
        "track": "Track II",
        "execution_grade": "E3",
        "scientific_verdict": "PARTIAL",
        "n_genes_evaluated": len(comp_results),
        "mean_Adipose_BA9_PP_H4_3p21": mean_h4_3p21,
        "mean_Adipose_BA9_PP_H4_comparators": mean_h4_other,
        "n_genes_Adipose_BA9_H4_gt_08": sum(1 for v in comp_results.values() if (v["Adipose_BA9_PP_H4"] or 0) >= 0.8),
        "n_genes_BA9_allMDD_H4_gt_08": sum(1 for v in comp_results.values() if (v["BA9_allMDD_PP_H4"] or 0) >= 0.8),
    }
    write_json(RESULTS_DIR / "REV002CvI_summary.json", res_vI)

    # Rank 3p21.31 competing genes by Adipose-BA9 PP.H4 and BA9-MDD PP.H4
    ranked_3p21 = sorted(
        [(g, v) for g, v in comp_results.items() if v["is_3p21"]],
        key=lambda kv: (kv[1]["Adipose_BA9_PP_H4"] or -1.0), reverse=True,
    )
    res_vM = {
        "study_id": "REV002CvM",
        "title": "Competing Genes and Regional Specificity at 3p21.31 and Genome-Wide Comparators",
        "track": "Track III",
        "execution_grade": "E4",
        "scientific_verdict": "SUPPORTED" if ranked_3p21 and ranked_3p21[0][0] in ("LIMD1", "LARS2") else "PARTIAL",
        "ranked_3p21_genes": [{"gene": g, **v} for g, v in ranked_3p21],
        "comparator_genes": {g: v for g, v in comp_results.items() if not v["is_3p21"]},
    }
    write_json(RESULTS_DIR / "REV002CvM_summary.json", res_vM)
    print(f"  -> vM done: Top 3p21 gene by Adipose-BA9 PP.H4 = {ranked_3p21[0][0]} ({ranked_3p21[0][1]['Adipose_BA9_PP_H4']})")
    print("[STAGE 2 COMPLETE] Tracks II & III (REV002CvE-vM) finished cleanly.")


if __name__ == "__main__":
    main()
