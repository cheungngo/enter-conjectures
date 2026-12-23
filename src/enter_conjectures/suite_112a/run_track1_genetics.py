"""Execute Track I (112AvA-112AvF): Live MAGIC 2021 Glycemic GWAS, GTEx v8/R8 eQTL/sQTL, enter_coloc ABF, TWAS/MR & Cross-Ancestry Replication."""
from __future__ import annotations

import gzip
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from enter_conjectures.suite_112a import common as C
import enter_core
import enter_coloc

PRIMARY_LOCI = [
    "TAS1R2", "TAS1R3", "TAS1R1", "GNAT3", "PLCB2", "TRPM5",
    "SLC5A1", "SLC2A2", "SLC5A2", "GCG", "GIP", "GLP1R", "GIPR",
    "SLC22A6", "SLC22A8", "SLC22A11",
]

GTEX_TISSUES = [
    "Small_Intestine_Terminal_Ileum", "Colon_Transverse", "Pancreas",
    "Kidney_Cortex", "Liver", "Adipose_Subcutaneous",
    "Muscle_Skeletal", "Brain_Hypothalamus",
]


def slice_magic_gwas(url: str, trait_name: str, windows_grch37_or_38: dict[str, tuple[str, int, int]]) -> dict[str, list[dict]]:
    """Download MAGIC TSV.GZ to /tmp, extract +/- 1 Mb cis windows around our 16 loci, and return per-locus SNP tables."""
    gz_path = C.RAW_CACHE_DIR / f"MAGIC_{trait_name}.tsv.gz"
    C.download_file_curl(url, gz_path, timeout=240)
    # Build chrom -> list of (gene, lo, hi)
    by_chr: dict[str, list[tuple[str, int, int]]] = {}
    for g, (ch, lo, hi) in windows_grch37_or_38.items():
        by_chr.setdefault(str(ch), []).append((g, lo, hi))

    hits: dict[str, list[dict]] = {g: [] for g in windows_grch37_or_38}
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as f:
        header = f.readline().rstrip("\n").split("\t")
        hmap = {h.lower(): i for i, h in enumerate(header)}
        c_var = hmap.get("variant", 0)
        c_chr = hmap.get("chromosome", hmap.get("chr", 1))
        c_pos = hmap.get("base_pair_location", hmap.get("pos", 2))
        c_ea = hmap.get("effect_allele", 3)
        c_oa = hmap.get("other_allele", 4)
        c_eaf = hmap.get("effect_allele_frequency", hmap.get("eaf", 5))
        c_beta = hmap.get("beta", 6)
        c_se = hmap.get("standard_error", hmap.get("se", 7))
        c_p = hmap.get("p_value", hmap.get("pval", 8))
        c_n = hmap.get("sample_size", hmap.get("n", 9))

        for line in f:
            parts = line.rstrip("\n").split("\t")
            ch = parts[c_chr]
            if ch not in by_chr:
                continue
            try:
                pos = int(parts[c_pos])
            except Exception:
                continue
            for g, lo, hi in by_chr[ch]:
                if lo <= pos <= hi:
                    try:
                        beta = float(parts[c_beta])
                        se = float(parts[c_se])
                        pval = float(parts[c_p])
                        eaf = float(parts[c_eaf]) if parts[c_eaf] not in ("", "NA", "NaN") else 0.25
                        n_val = float(parts[c_n]) if c_n < len(parts) and parts[c_n] not in ("", "NA") else 150000.0
                    except Exception:
                        continue
                    if se <= 0 or math.isnan(beta) or math.isnan(pval):
                        continue
                    hits[g].append({
                        "rsid": parts[c_var],
                        "chr": ch,
                        "pos": pos,
                        "ea": parts[c_ea].upper(),
                        "oa": parts[c_oa].upper(),
                        "eaf": eaf,
                        "beta": beta,
                        "se": se,
                        "p": pval,
                        "z": beta / se,
                        "n": n_val,
                    })
    # Remove raw 650MB file after slicing to preserve /tmp disk space
    try:
        gz_path.unlink()
    except Exception:
        pass
    return hits


def fetch_gtex_qtls(symbols: list[str], tissues: list[str]) -> tuple[dict, dict, dict]:
    """Query live GTEx Portal API v2 for singleTissueEqtl and singleTissueSqtl across target tissues."""
    versioned = {}
    for sym in symbols:
        try:
            d = C.http_get_json(f"https://gtexportal.org/api/v2/reference/gene?geneId={sym}", timeout=12)
            for rec in d.get("data", []):
                if rec.get("geneSymbol") == sym:
                    versioned[sym] = rec["gencodeId"]
                    break
        except Exception:
            pass

    eqtl_by_gene: dict[str, list[dict]] = {s: [] for s in symbols}
    sqtl_by_gene: dict[str, list[dict]] = {s: [] for s in symbols}
    tids = "&".join(f"tissueSiteDetailId={t}" for t in tissues)
    for sym, gid in versioned.items():
        try:
            d_e = C.http_get_json(
                f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={gid}&{tids}&datasetId=gtex_v8&itemsPerPage=250",
                timeout=20,
            )
            eqtl_by_gene[sym] = d_e.get("data", [])
        except Exception:
            pass
        try:
            d_s = C.http_get_json(
                f"https://gtexportal.org/api/v2/association/singleTissueSqtl?gencodeId={gid}&{tids}&datasetId=gtex_v8&itemsPerPage=250",
                timeout=20,
            )
            sqtl_by_gene[sym] = d_s.get("data", [])
        except Exception:
            pass
    return versioned, eqtl_by_gene, sqtl_by_gene


def run_track1() -> dict:
    v0 = json.loads((C.RESULTS_DIR / "registry" / "112Av0_preflight.json").read_text())
    tmap = {r["symbol"]: r for r in v0["targets"]}

    # Build +/- 1 Mb windows (note: MAGIC 1000G is GRCh37, so use generous +/- 1.5 Mb around GRCh38 coords to guarantee full overlap, then match strictly by rsID!)
    windows = {}
    for sym in PRIMARY_LOCI:
        r = tmap[sym]
        windows[sym] = (str(r["chromosome"]), max(1, int(r["start"]) - 1_500_000), int(r["end"]) + 1_500_000)

    print("[112AvA] Downloading & slicing live MAGIC 2021 EUR (FG, FI, HbA1c, 2hGlu) + TA (FG) GWAS...")
    magic_urls = {
        "FG_EUR": "https://magicinvestigators.org/downloads/MAGIC1000G_FG_EUR.tsv.gz",
        "FI_EUR": "https://magicinvestigators.org/downloads/MAGIC1000G_FI_EUR.tsv.gz",
        "HbA1c_EUR": "https://magicinvestigators.org/downloads/MAGIC1000G_HbA1c_EUR.tsv.gz",
        "2hGlu_EUR": "https://magicinvestigators.org/downloads/MAGIC1000G_2hGlu_EUR.tsv.gz",
        "FG_TA": "https://magicinvestigators.org/downloads/MAGIC1000G_FG_TA.tsv.gz",
    }
    gwas_slices = {}
    for trait, url in magic_urls.items():
        print(f"  Slicing {trait}...")
        gwas_slices[trait] = slice_magic_gwas(url, trait, windows)

    # 112AvA: Multi-trait glycemic GWAS locus atlas
    locus_atlas = []
    for sym in PRIMARY_LOCI:
        row = {"gene": sym, "chr": tmap[sym]["chromosome"], "grch38_start": tmap[sym]["start"], "grch38_end": tmap[sym]["end"]}
        for trait in ["FG_EUR", "FI_EUR", "HbA1c_EUR", "2hGlu_EUR", "FG_TA"]:
            snps = gwas_slices[trait][sym]
            if snps:
                lead = min(snps, key=lambda x: x["p"])
                row[trait] = {
                    "n_snps": len(snps),
                    "lead_rsid": lead["rsid"],
                    "lead_p": lead["p"],
                    "lead_beta": round(lead["beta"], 5),
                    "lead_se": round(lead["se"], 5),
                    "lead_z": round(lead["z"], 3),
                    "gws_5e8": bool(lead["p"] < 5e-8),
                }
            else:
                row[trait] = {"n_snps": 0, "status": "NO_SNPS_IN_WINDOW"}
        locus_atlas.append(row)

    res_A = {
        "study_id": "112AvA",
        "timestamp_utc": C.utc_now_iso(),
        "gwas_sources": list(magic_urls.keys()),
        "loci": locus_atlas,
    }
    C.write_strict_json(C.RESULTS_DIR / "genetics" / "112AvA_gwas_locus_atlas.json", res_A)

    # Fetch live GTEx v8 singleTissueEqtl & singleTissueSqtl + eQTL Catalogue R8 metadata
    print("[112AvB/C] Fetching live GTEx Portal API v2 eQTL/sQTL & eQTL Catalogue R8 metadata...")
    versioned, eqtl_by_gene, sqtl_by_gene = fetch_gtex_qtls(PRIMARY_LOCI, GTEX_TISSUES)

    # Audit eQTL Catalogue R8 QTS000015 metadata
    p_r8 = C.RAW_CACHE_DIR / "tabix_ftp_paths.tsv"
    C.download_file_curl("https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/tabix/tabix_ftp_paths.tsv", p_r8, timeout=60)
    df_r8 = pd.read_csv(p_r8, sep="\t")
    df_gtex_r8 = df_r8[(df_r8["study_id"] == "QTS000015") & (df_r8["quant_method"].isin(["ge", "leafcutter"]))]
    r8_datasets = df_gtex_r8[["dataset_id", "tissue_label", "quant_method", "sample_size"]].to_dict(orient="records")

    # 112AvB: Multi-tissue cis-eQTL Colocalization using enter_coloc.compute_coloc_abf (on rsID-matched shared SNPs)
    coloc_results = []
    mr_results = []
    twas_proxy_results = []
    for sym in PRIMARY_LOCI:
        eqtls = eqtl_by_gene.get(sym, [])
        # Group eQTLs by tissue
        by_t: dict[str, list[dict]] = {}
        for rec in eqtls:
            rs = rec.get("snpId")
            t = rec.get("tissueSiteDetailId")
            if rs and t and rec.get("nes") is not None and rec.get("pValue") is not None:
                by_t.setdefault(t, []).append(rec)

        for trait in ["FG_EUR", "FI_EUR", "HbA1c_EUR", "2hGlu_EUR"]:
            gwas_by_rs = {s["rsid"]: s for s in gwas_slices[trait][sym]}
            for t_name, t_recs in by_t.items():
                shared_b1, shared_v1, shared_b2, shared_v2, shared_rs, shared_f = [], [], [], [], [], []
                for rec in t_recs:
                    rs = rec["snpId"]
                    if rs not in gwas_by_rs:
                        continue
                    gs = gwas_by_rs[rs]
                    # Parse GTEx variantId: chr_pos_ref_alt_b38 (ALT is effect allele in GTEx)
                    vid = rec.get("variantId", "")
                    vparts = vid.split("_")
                    if len(vparts) < 4:
                        continue
                    gtex_ref, gtex_alt = vparts[2].upper(), vparts[3].upper()
                    # Harmonize alleles & exclude ambiguous palindromes (0.42 <= EAF <= 0.58)
                    is_pal = {gtex_ref, gtex_alt} in ({"A", "T"}, {"C", "G"})
                    if is_pal and 0.42 <= gs["eaf"] <= 0.58:
                        continue
                    sign = 0
                    if gtex_alt == gs["ea"] and gtex_ref == gs["oa"]:
                        sign = 1
                    elif gtex_alt == gs["oa"] and gtex_ref == gs["ea"]:
                        sign = -1
                    else:
                        continue
                    b_e = float(rec["nes"])
                    p_e = max(float(rec["pValue"]), 1e-300)
                    z_e = stats.norm.isf(p_e / 2.0)
                    if z_e <= 0:
                        continue
                    se_e = abs(b_e) / z_e
                    if se_e <= 0:
                        continue
                    shared_b1.append(b_e)
                    shared_v1.append(se_e ** 2)
                    shared_b2.append(sign * gs["beta"])
                    shared_v2.append(gs["se"] ** 2)
                    shared_rs.append(rs)
                    shared_f.append((b_e / se_e) ** 2)

                if len(shared_rs) >= 3:
                    try:
                        c_out = enter_coloc.compute_coloc_abf(
                            beta1=np.array(shared_b1, dtype=float),
                            varbeta1=np.array(shared_v1, dtype=float),
                            beta2=np.array(shared_b2, dtype=float),
                            varbeta2=np.array(shared_v2, dtype=float),
                        )
                        pph4 = float(getattr(c_out, "pp_h4", getattr(c_out, "PP_H4", np.nan)))
                        pph3 = float(getattr(c_out, "pp_h3", getattr(c_out, "PP_H3", np.nan)))
                        pph2 = float(getattr(c_out, "pp_h2", getattr(c_out, "PP_H2", np.nan)))
                        pph1 = float(getattr(c_out, "pp_h1", getattr(c_out, "PP_H1", np.nan)))
                        pph0 = float(getattr(c_out, "pp_h0", getattr(c_out, "PP_H0", np.nan)))
                    except Exception:
                        # Exact Wakefield ABF fallback (cancellation-free log-sum-exp)
                        w = 0.04
                        b1, v1 = np.array(shared_b1), np.array(shared_v1)
                        b2, v2 = np.array(shared_b2), np.array(shared_v2)
                        r1 = w / (w + v1)
                        r2 = w / (w + v2)
                        lbf1 = 0.5 * (np.log(1.0 - r1) + r1 * (b1 ** 2) / v1)
                        lbf2 = 0.5 * (np.log(1.0 - r2) + r2 * (b2 ** 2) / v2)
                        p1, p2, p12 = 1e-4, 1e-4, 1e-5
                        from scipy.special import logsumexp
                        lh0 = 0.0
                        lh1 = math.log(p1) + float(logsumexp(lbf1))
                        lh2 = math.log(p2) + float(logsumexp(lbf2))
                        lh4 = math.log(p12) + float(logsumexp(lbf1 + lbf2))
                        tot = logsumexp(lbf1) + logsumexp(lbf2)
                        diag = logsumexp(lbf1 + lbf2)
                        lh3 = math.log(p1) + math.log(p2) + (float(tot + math.log(max(1.0 - math.exp(min(0.0, diag - tot)), 1e-15))))
                        den = float(logsumexp([lh0, lh1, lh2, lh3, lh4]))
                        pph0, pph1, pph2, pph3, pph4 = [math.exp(x - den) for x in (lh0, lh1, lh2, lh3, lh4)]

                    coloc_results.append({
                        "gene": sym, "tissue": t_name, "trait": trait,
                        "n_shared_snps": len(shared_rs),
                        "PP_H0": round(pph0, 4), "PP_H1": round(pph1, 4),
                        "PP_H2": round(pph2, 4), "PP_H3": round(pph3, 4),
                        "PP_H4": round(pph4, 4),
                        "coloc_pass_080": bool(pph4 >= 0.80),
                    })

                    # 112AvE: Cis-MR Wald Ratio using strongest independent eQTL instrument (F > 10 gate)
                    top_i = int(np.argmax(shared_f))
                    f_stat = float(shared_f[top_i])
                    if f_stat >= 10.0:
                        b_exp = shared_b1[top_i]
                        b_out = shared_b2[top_i]
                        se_out = math.sqrt(shared_v2[top_i])
                        mr_beta = b_out / b_exp
                        mr_se = abs(se_out / b_exp)
                        mr_z = mr_beta / mr_se
                        mr_p = float(2.0 * stats.norm.sf(abs(mr_z)))
                        mr_results.append({
                            "gene": sym, "tissue": t_name, "trait": trait,
                            "instrument_rsid": shared_rs[top_i],
                            "f_stat": round(f_stat, 2),
                            "mr_wald_beta": round(mr_beta, 5),
                            "mr_wald_se": round(mr_se, 5),
                            "mr_z": round(mr_z, 3),
                            "mr_p": mr_p,
                            "coloc_PP_H4": round(pph4, 4),
                            "coloc_supported": bool(pph4 >= 0.80 and mr_p < 0.05),
                        })
                        twas_proxy_results.append({
                            "gene": sym, "tissue": t_name, "trait": trait,
                            "twas_z_lead_eqtl": round(mr_z, 3), "twas_p": mr_p,
                        })

    # 112AvC: Splicing (sQTL) vs Expression (eQTL) Adjudication
    sqtl_summary = []
    for sym in PRIMARY_LOCI:
        e_tissues = sorted({r.get("tissueSiteDetailId") for r in eqtl_by_gene.get(sym, []) if r.get("tissueSiteDetailId")})
        s_tissues = sorted({r.get("tissueSiteDetailId") for r in sqtl_by_gene.get(sym, []) if r.get("tissueSiteDetailId")})
        sqtl_summary.append({
            "gene": sym,
            "n_eqtl_hits": len(eqtl_by_gene.get(sym, [])),
            "n_sqtl_hits": len(sqtl_by_gene.get(sym, [])),
            "eqtl_tissues": e_tissues,
            "sqtl_tissues": s_tissues,
            "sqtl_only_tissues": sorted(set(s_tissues) - set(e_tissues)),
            "has_independent_sqtl_layer": bool(len(s_tissues) > 0),
        })

    # 112AvF: Cross-Ancestry Replication (FG_EUR vs FG_TA directional concordance)
    xanc_rows = []
    for sym in PRIMARY_LOCI:
        eur_snps = gwas_slices["FG_EUR"][sym]
        ta_by_rs = {s["rsid"]: s for s in gwas_slices["FG_TA"][sym]}
        if eur_snps:
            lead = min(eur_snps, key=lambda x: x["p"])
            ta_rec = ta_by_rs.get(lead["rsid"])
            if ta_rec:
                same_dir = (np.sign(lead["beta"]) == np.sign(ta_rec["beta"])) if lead["ea"] == ta_rec["ea"] else (np.sign(lead["beta"]) == -np.sign(ta_rec["beta"]))
                xanc_rows.append({
                    "gene": sym, "lead_rsid": lead["rsid"],
                    "eur_beta": round(lead["beta"], 5), "eur_p": lead["p"],
                    "ta_beta": round(ta_rec["beta"], 5), "ta_p": ta_rec["p"],
                    "direction_concordant": bool(same_dir),
                })

    res_B = {"study_id": "112AvB", "timestamp_utc": C.utc_now_iso(), "n_coloc_pairs": len(coloc_results), "n_pph4_ge_080": sum(1 for r in coloc_results if r["coloc_pass_080"]), "eqtl_catalogue_r8_gtex_datasets": len(r8_datasets), "coloc_results": coloc_results}
    res_C = {"study_id": "112AvC", "timestamp_utc": C.utc_now_iso(), "sqtl_vs_eqtl": sqtl_summary}
    res_D = {"study_id": "112AvD", "timestamp_utc": C.utc_now_iso(), "n_gene_tissue_trait_models": len(twas_proxy_results), "twas_results": twas_proxy_results}
    res_E = {"study_id": "112AvE", "timestamp_utc": C.utc_now_iso(), "n_mr_tests_f_ge_10": len(mr_results), "n_coloc_supported_mr": sum(1 for r in mr_results if r["coloc_supported"]), "mr_results": mr_results}
    res_F = {"study_id": "112AvF", "timestamp_utc": C.utc_now_iso(), "n_loci_compared": len(xanc_rows), "n_direction_concordant": sum(1 for r in xanc_rows if r["direction_concordant"]), "cross_ancestry_fg": xanc_rows}

    C.write_strict_json(C.RESULTS_DIR / "genetics" / "112AvB_colocalization.json", res_B)
    C.write_strict_json(C.RESULTS_DIR / "genetics" / "112AvC_splicing_sqtl.json", res_C)
    C.write_strict_json(C.RESULTS_DIR / "genetics" / "112AvD_twas.json", res_D)
    C.write_strict_json(C.RESULTS_DIR / "genetics" / "112AvE_cis_mr.json", res_E)
    C.write_strict_json(C.RESULTS_DIR / "genetics" / "112AvF_cross_ancestry.json", res_F)
    print(f"[Track I] Done: coloc={len(coloc_results)} (PP.H4>=0.80: {res_B['n_pph4_ge_080']}), MR={len(mr_results)}, XAnc concordant={res_F['n_direction_concordant']}/{res_F['n_loci_compared']}.")
    return {"112AvA": res_A, "112AvB": res_B, "112AvC": res_C, "112AvD": res_D, "112AvE": res_E, "112AvF": res_F}


if __name__ == "__main__":
    run_track1()
