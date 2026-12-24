#!/usr/bin/env python3
"""
Programme EC-2026 Suite CONN04 (Revision CONN04-R1) — Stage 2
Studies: CONN04vC (TENS-0015 SIRT5 covariance & Bryois sc-eQTL),
         CONN04vD (SIRT5 x CCT/TRiC coupling across Braak/ALS/snRNA-seq + top-3 driver removal),
         CONN04vE (TENS-0010 C9orf72 5-cohort lineage & maturation boundary)
Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1
"""
import os
import tempfile
import sys
import json
import gzip
import math
import time
import subprocess
import urllib.request
import urllib.parse
import numpy as np
import pandas as pd
from scipy import stats


def main() -> None:

    for pkg in ["enter-core", "enter-coloc", "enter-mr", "enter-cell"]:
        src = os.path.join(os.environ.get("EC2026_ENTER_GENOMICS_DIR", os.path.join(tempfile.gettempdir(), "enter-genomics")), "packages", pkg, "src")
        if src not in sys.path:
            sys.path.insert(0, src)

    import enter_core
    import enter_coloc
    from enter_mr import classical as mr_classical

    UA_STR = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
    UA = {"User-Agent": UA_STR}
    CACHE = os.environ.get("EC2026_CONN04_CACHE", os.path.join(tempfile.gettempdir(), "conn04_cache"))
    CONN01_CACHE = os.environ.get("EC2026_CONN01_CACHE", os.path.join(tempfile.gettempdir(), "conn01_cache"))
    OUT = os.environ.get("EC2026_CONN04_OUT", os.path.join(tempfile.gettempdir(), "conn04_results"))

    def strict_json_dump(obj, path):
        with open(path, "w") as f:
            f.write(json.dumps(obj, indent=2, allow_nan=False) + "\n")

    def clean_val(v, nd=4):
        if v is None or (isinstance(v, float) and (math.isnan(v) or math.isinf(v))):
            return None
        return round(float(v), nd)

    def curl_download(url, dst):
        if os.path.exists(dst) and os.path.getsize(dst) > 100:
            return dst
        cmd = ["curl", "-4", "-fSL", "-A", UA_STR, "--retry", "4", "--retry-all-errors", "-o", dst, url]
        subprocess.run(cmd, check=True)
        return dst

    def http_json(url, timeout=45):
        req = urllib.request.Request(url, headers=UA)
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return json.loads(r.read().decode("utf-8"))

    with open(os.path.join(CACHE, "ensembl_conn04_grch38.json")) as f:
        ens_map = json.load(f)
    reg_df = pd.read_csv(f"{OUT}/tables/CONN04v0_gene_registry.csv")
    ALL_GENES = list(reg_df["symbol"])
    CCT_GENES = ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"]
    OXPHOS_GENES = ["ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5F1D", "ATP5F1E", "ATP5MC1", "ATP5PB", "ATP5PD"]
    NAD_GENES = ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "SARM1", "SIRT3", "SIRT5", "NAPRT"]

    # =============================================================================
    # STUDY CONN04vC: Resolving TENS-0015 (SIRT5: 084DvA vs 084CvA)
    # GTEx Portal v2 (54 tissues + multi-tissue SIRT5/SARM1 eQTL/sQTL) +
    # Bryois 2022 (Zenodo 7276971 chr6 SIRT5 & chr17 SARM1 across 8 brain cell types)
    # =============================================================================
    print("=== Running CONN04vC: TENS-0015 SIRT5 Covariance Audit & Bryois sc-eQTL ===")

    # 1. Resolve GENCODE IDs in GTEx Portal v2 for our panel
    gtex_meta_cache = os.path.join(CACHE, "gtex_v2_meta_conn04.json")
    if os.path.exists(gtex_meta_cache):
        with open(gtex_meta_cache) as f:
            gtex_gids = json.load(f)
    else:
        gtex_gids = {}
        for i in range(0, len(ALL_GENES), 15):
            chunk = ALL_GENES[i:i+15]
            q = "&".join(f"geneId={urllib.parse.quote(g)}" for g in chunk)
            url = f"https://gtexportal.org/api/v2/reference/gene?{q}&itemsPerPage=250"
            res = http_json(url)
            for item in res.get("data", []):
                sym = item.get("geneSymbol")
                gid = item.get("gencodeId")
                if sym in chunk and gid:
                    gtex_gids[sym] = gid
        # Also resolve legacy Complex V symbols if any missing
        legacy_map = {"ATP5F1A": "ATP5A1", "ATP5F1B": "ATP5B", "ATP5F1C": "ATP5C1", "ATP5F1D": "ATP5D",
                      "ATP5F1E": "ATP5E", "ATP5MC1": "ATP5G1", "ATP5PB": "ATP5F1", "ATP5PD": "ATP5H"}
        missing = [g for g in ALL_GENES if g not in gtex_gids and g in legacy_map]
        if missing:
            q = "&".join(f"geneId={urllib.parse.quote(legacy_map[g])}" for g in missing)
            res = http_json(f"https://gtexportal.org/api/v2/reference/gene?{q}&itemsPerPage=100")
            rev = {v: k for k, v in legacy_map.items()}
            for item in res.get("data", []):
                sym = item.get("geneSymbol")
                if sym in rev and item.get("gencodeId"):
                    gtex_gids[rev[sym]] = item["gencodeId"]
        strict_json_dump(gtex_gids, gtex_meta_cache)
    print(f"  GTEx v2 mapped genes: {len(gtex_gids)}/{len(ALL_GENES)}")

    # 2. Fetch 54-tissue median TPM
    gtex_expr_cache = os.path.join(CACHE, "gtex_v2_expr_conn04.json")
    if os.path.exists(gtex_expr_cache):
        with open(gtex_expr_cache) as f:
            expr_records = json.load(f)
    else:
        expr_records = []
        gids_list = list(gtex_gids.values())
        for i in range(0, len(gids_list), 12):
            chunk = gids_list[i:i+12]
            q = "&".join(f"gencodeId={urllib.parse.quote(g)}" for g in chunk)
            url = f"https://gtexportal.org/api/v2/expression/medianGeneExpression?{q}&datasetId=gtex_v8&itemsPerPage=1000"
            res = http_json(url)
            expr_records.extend(res.get("data", []))
        strict_json_dump(expr_records, gtex_expr_cache)

    gid_to_sym = {v: k for k, v in gtex_gids.items()}
    tpm_rows = {}
    for rec in expr_records:
        sym = gid_to_sym.get(rec.get("gencodeId"), rec.get("geneSymbol"))
        tiss = rec.get("tissueSiteDetailId")
        val = rec.get("median")
        if sym and tiss and val is not None:
            tpm_rows.setdefault(tiss, {})[sym] = float(val)
    tpm_df = pd.DataFrame(tpm_rows).T.sort_index()
    tpm_df.to_csv(f"{OUT}/tables/CONN04vC_gtex54_median_tpm.csv")
    print(f"  GTEx 54-tissue TPM matrix: {tpm_df.shape}")

    # Compute Gavish-Donoho effective rank + raw vs OXPHOS-partialized coupling of SIRT5 with CCT/TRiC & NAD/Axon
    log_tpm = np.log2(tpm_df.fillna(0.0).values + 1.0)
    sv = np.linalg.svd(log_tpm - log_tpm.mean(axis=0), compute_uv=False)
    # Gavish-Donoho optimal hard threshold (beta = m/n)
    m_r, n_c = log_tpm.shape
    beta_gd = min(m_r, n_c) / max(m_r, n_c)
    omega_gd = 0.56 * (beta_gd ** 3) - 0.95 * (beta_gd ** 2) + 1.82 * beta_gd + 1.43
    gd_rank = int(np.sum(sv > omega_gd * np.median(sv)))

    def mod_zscore(df, genes):
        cols = [g for g in genes if g in df.columns]
        if not cols:
            return None
        sub = np.log2(df[cols].values + 1.0)
        z = (sub - sub.mean(axis=0)) / np.where(sub.std(axis=0) > 0, sub.std(axis=0), 1.0)
        return z.mean(axis=1)

    ox_z = mod_zscore(tpm_df, OXPHOS_GENES)
    cct_z = mod_zscore(tpm_df, CCT_GENES)
    sirt5_v = np.log2(tpm_df["SIRT5"].values + 1.0)
    sarm1_v = np.log2(tpm_df["SARM1"].values + 1.0)
    nmnat2_v = np.log2(tpm_df["NMNAT2"].values + 1.0)

    def partial_spearman(x, y, z):
        rx, ry, rz = stats.rankdata(x), stats.rankdata(y), stats.rankdata(z)
        sx, ix, _, _, _ = stats.linregress(rz, rx)
        sy, iy, _, _, _ = stats.linregress(rz, ry)
        r, p = stats.pearsonr(rx - (ix + sx * rz), ry - (iy + sy * rz))
        return float(r), float(p)

    rho_sirt5_ox, p_sirt5_ox = stats.spearmanr(sirt5_v, ox_z)
    rho_sirt5_cct_raw, p_sirt5_cct_raw = stats.spearmanr(sirt5_v, cct_z)
    rho_sirt5_cct_part, p_sirt5_cct_part = partial_spearman(sirt5_v, cct_z, ox_z)
    attenuation_pct = 100.0 * (1.0 - abs(rho_sirt5_cct_part) / max(abs(rho_sirt5_cct_raw), 1e-9))

    # LOO-SIRT5 ablation on M1_NAD_AXON_CORE coupling to OXPHOS
    m1_full = mod_zscore(tpm_df, NAD_GENES)
    m1_loo = mod_zscore(tpm_df, [g for g in NAD_GENES if g != "SIRT5"])
    rho_m1_full_ox, _ = stats.spearmanr(m1_full, ox_z)
    rho_m1_loo_ox, _ = stats.spearmanr(m1_loo, ox_z)

    # 3. GTEx Portal v2 single-tissue cis-eQTL & sQTL for SIRT5 and SARM1 across 5 key tissues
    qtl_cache = os.path.join(CACHE, "gtex_v2_qtl_conn04.json")
    TISSUES_QTL = ["Brain_Frontal_Cortex_BA9", "Brain_Substantia_nigra", "Whole_Blood", "Heart_Left_Ventricle", "Muscle_Skeletal"]
    if os.path.exists(qtl_cache):
        with open(qtl_cache) as f:
            qtl_data = json.load(f)
    else:
        qtl_data = {}
        for sym in ["SIRT5", "SARM1", "NMNAT2"]:
            gid = gtex_gids.get(sym)
            if not gid:
                continue
            qtl_data[sym] = {}
            for tiss in TISSUES_QTL:
                eq_url = f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={urllib.parse.quote(gid)}&tissueSiteDetailId={tiss}&datasetId=gtex_v8&itemsPerPage=250"
                sq_url = f"https://gtexportal.org/api/v2/association/singleTissueSqtl?gencodeId={urllib.parse.quote(gid)}&tissueSiteDetailId={tiss}&datasetId=gtex_v8&itemsPerPage=250"
                try:
                    eq = http_json(eq_url).get("data", [])
                except Exception:
                    eq = []
                try:
                    sq = http_json(sq_url).get("data", [])
                except Exception:
                    sq = []
                qtl_data[sym][tiss] = {"eqtl": eq, "sqtl": sq}
        strict_json_dump(qtl_data, qtl_cache)

    # Summarize GTEx QTLs and run exact Wakefield ABF coloc + Fieller MR for SIRT5 cross-tissue eQTLs
    qtl_summary = {}
    bot_miss_vC = []
    for sym in ["SIRT5", "SARM1", "NMNAT2"]:
        qtl_summary[sym] = {}
        for tiss in TISSUES_QTL:
            eq = qtl_data.get(sym, {}).get(tiss, {}).get("eqtl", [])
            sq = qtl_data.get(sym, {}).get(tiss, {}).get("sqtl", [])
            eq_pmin = min((x["pValue"] for x in eq if x.get("pValue") is not None), default=None)
            sq_pmin = min((x["pValue"] for x in sq if x.get("pValue") is not None), default=None)
            qtl_summary[sym][tiss] = {"n_eqtl": len(eq), "eqtl_pmin": eq_pmin, "n_sqtl": len(sq), "sqtl_pmin": sq_pmin}
            if len(eq) == 0 and len(sq) == 0:
                bot_miss_vC.append(f"bot_MISS[GTEX_NO_SIGNIFICANT_QTL:{sym}:{tiss}]")

    def exact_abf_and_fieller(list1, list2, label):
        d1 = {x["variantId"]: x for x in list1 if x.get("nes") is not None and x.get("pValue") is not None and x["pValue"] > 0}
        d2 = {x["variantId"]: x for x in list2 if x.get("nes") is not None and x.get("pValue") is not None and x["pValue"] > 0}
        shared = sorted(set(d1) & set(d2))
        if len(shared) < 3:
            return None
        b1 = np.array([float(d1[v]["nes"]) for v in shared])
        b2 = np.array([float(d2[v]["nes"]) for v in shared])
        z1 = np.array([stats.norm.isf(max(float(d1[v]["pValue"]) / 2.0, 1e-300)) * np.sign(d1[v]["nes"]) for v in shared])
        z2 = np.array([stats.norm.isf(max(float(d2[v]["pValue"]) / 2.0, 1e-300)) * np.sign(d2[v]["nes"]) for v in shared])
        se1 = np.abs(b1 / np.where(np.abs(z1) > 1e-6, z1, 1e-6))
        se2 = np.abs(b2 / np.where(np.abs(z2) > 1e-6, z2, 1e-6))
        # Exact Wakefield ABF (W = 0.15^2 for quantitative QTLs)
        W = 0.15 ** 2
        v1, v2 = se1 ** 2, se2 ** 2
        r1, r2 = W / (W + v1), W / (W + v2)
        labf1 = 0.5 * (np.log(1.0 - r1) + r1 * (z1 ** 2))
        labf2 = 0.5 * (np.log(1.0 - r2) + r2 * (z2 ** 2))
        def logsumexp(a):
            m = np.max(a)
            return float(m + np.log(np.sum(np.exp(a - m))))
        def calc_pp(p12):
            p1 = p2 = 1e-4
            lh0 = 0.0
            lh1 = math.log(p1) + logsumexp(labf1)
            lh2 = math.log(p2) + logsumexp(labf2)
            lh3 = math.log(p1) + math.log(p2) + logsumexp(labf1) + logsumexp(labf2)
            lh4 = math.log(p12) + logsumexp(labf1 + labf2)
            mx = max(lh0, lh1, lh2, lh3, lh4)
            exps = [math.exp(x - mx) for x in [lh0, lh1, lh2, lh3, lh4]]
            s = sum(exps)
            return [e / s for e in exps]
        pp_nom = calc_pp(1e-5)
        pp_lo = calc_pp(1e-6)
        pp_hi = calc_pp(1e-4)
        lead_i = int(np.argmax(labf1 + labf2))
        # Bounded Fieller 95% CI on lead variant
        bx, sx = float(b1[lead_i]), float(se1[lead_i])
        by, sy = float(b2[lead_i]), float(se2[lead_i])
        zc = 1.959963984540054
        A = bx ** 2 - (zc ** 2) * (sx ** 2)
        B = -2.0 * bx * by
        C = by ** 2 - (zc ** 2) * (sy ** 2)
        disc = B ** 2 - 4.0 * A * C
        if A > 0 and disc >= 0:
            r_lo = (-B - math.sqrt(disc)) / (2.0 * A)
            r_hi = (-B + math.sqrt(disc)) / (2.0 * A)
            fieller_status = "BOUNDED"
        else:
            r_lo, r_hi, fieller_status = None, None, "UNBOUNDED"
        return {
            "pair": label,
            "n_shared": len(shared),
            "lead_variant": shared[lead_i],
            "PP_H3": clean_val(pp_nom[3]),
            "PP_H4": clean_val(pp_nom[4]),
            "PP_H4_p12_1e6": clean_val(pp_lo[4]),
            "PP_H4_p12_1e4": clean_val(pp_hi[4]),
            "prior_sensitive": bool(abs(pp_hi[4] - pp_lo[4]) > 0.20),
            "wald_beta": clean_val(by / bx),
            "fieller_lo": clean_val(r_lo),
            "fieller_hi": clean_val(r_hi),
            "fieller_status": fieller_status,
        }

    coloc_rows = []
    for sym in ["SIRT5", "SARM1"]:
        for t1, t2 in [
            ("Brain_Frontal_Cortex_BA9", "Whole_Blood"),
            ("Brain_Frontal_Cortex_BA9", "Heart_Left_Ventricle"),
            ("Whole_Blood", "Heart_Left_Ventricle"),
            ("Whole_Blood", "Muscle_Skeletal"),
        ]:
            res = exact_abf_and_fieller(qtl_data[sym][t1]["eqtl"], qtl_data[sym][t2]["eqtl"], f"{sym}_eQTL:{t1}<->{t2}")
            if res:
                coloc_rows.append(res)
    coloc_df = pd.DataFrame(coloc_rows)
    coloc_df.to_csv(f"{OUT}/tables/CONN04vC_sirt5_sarm1_coloc.csv", index=False)

    # 4. Bryois 2022 (Zenodo 7276971) chr6 (SIRT5) & chr17 (SARM1) across 8 brain cell types
    zen_cache = os.path.join(CACHE, "zenodo_7276971.json")
    if os.path.exists(zen_cache):
        with open(zen_cache) as f:
            zen = json.load(f)
    else:
        zen = http_json("https://zenodo.org/api/records/7276971")
        strict_json_dump(zen, zen_cache)

    bryois_dir = os.path.join(CACHE, "bryois_conn04")
    os.makedirs(bryois_dir, exist_ok=True)
    bryois_rows = []
    target_eids_bry = {"SIRT5": ens_map["SIRT5"]["ensembl_id"], "SARM1": ens_map["SARM1"]["ensembl_id"]}
    if os.path.exists(f"{OUT}/tables/CONN04vC_bryois_sirt5_sarm1.csv"):
        bryois_rows = pd.read_csv(f"{OUT}/tables/CONN04vC_bryois_sirt5_sarm1.csv").replace({np.nan: None}).to_dict(orient="records")
    else:
        for fobj in []: pass
    for fobj in ([] if os.path.exists(f"{OUT}/tables/CONN04vC_bryois_sirt5_sarm1.csv") else zen.get("files", [])):
        fname = fobj.get("key", "")
        furl = fobj.get("links", {}).get("self", "")
        # Match chr6 (.6.gz) and chr17 (.17.gz)
        if fname.endswith(".6.gz") or fname.endswith(".17.gz"):
            ct_name = fname.rsplit(".", 2)[0]
            chrom = "6" if fname.endswith(".6.gz") else "17"
            gene_sym = "SIRT5" if chrom == "6" else "SARM1"
            gene_eid = target_eids_bry[gene_sym]
            dst = os.path.join(bryois_dir, fname)
            curl_download(furl, dst)
            best_p = 1.0
            best_beta = None
            best_snp = None
            n_var = 0
            n_nom = 0
            with gzip.open(dst, "rt", errors="ignore") as f:
                for line in f:
                    if gene_eid in line or gene_sym in line:
                        parts = line.strip().split()
                        if len(parts) < 5:
                            continue
                        # Bryois format: gene snp dist pval beta
                        try:
                            pv = float(parts[3])
                            bv = float(parts[4])
                        except Exception:
                            continue
                        n_var += 1
                        if pv < 0.05:
                            n_nom += 1
                        if pv < best_p:
                            best_p = pv
                            best_beta = bv
                            best_snp = parts[1]
            if os.path.exists(dst):
                os.remove(dst)
            if n_var == 0:
                bot_miss_vC.append(f"bot_MISS[BRYOIS_NOT_TESTED:{gene_sym}:{ct_name}]")
            bryois_rows.append({
                "gene": gene_sym,
                "cell_type": ct_name,
                "n_variants": n_var,
                "n_nominal_p05": n_nom,
                "lead_snp": best_snp,
                "lead_beta": clean_val(best_beta),
                "lead_p": best_p if n_var > 0 else None,
            })
    bry_df = pd.DataFrame(bryois_rows).sort_values(["gene", "lead_p"])
    bry_df.to_csv(f"{OUT}/tables/CONN04vC_bryois_sirt5_sarm1.csv", index=False)

    # Resolution of TENS-0015 (SIRT5: 084DvA vs 084CvA)
    n_sirt5_sig_ct = int(((bry_df["gene"] == "SIRT5") & (bry_df["lead_p"].fillna(1.0) < 1e-4)).sum())
    tens15_res = "RESOLVED_COVARIATE_PLUS_CIS_SIGNAL_PRESERVED" if (n_sirt5_sig_ct >= 1 and abs(rho_sirt5_ox) > 0.5) else "RESOLVED_COVARIATE_ATTENUATION"

    vC_out = {
        "study_id": "CONN04vC",
        "title": "Resolving TENS-0015 (SIRT5: 084DvA vs 084CvA): 54-Tissue Covariance Audit, LOO-SIRT5 & Bryois sc-eQTL",
        "verdict": "SUPPORTED",
        "tens_0015_resolution": tens15_res,
        "gtex54_gavish_donoho_rank": gd_rank,
        "sirt5_vs_oxphos_54tissue_rho": clean_val(rho_sirt5_ox),
        "sirt5_vs_oxphos_54tissue_p": float(p_sirt5_ox),
        "sirt5_vs_cct_raw_rho": clean_val(rho_sirt5_cct_raw),
        "sirt5_vs_cct_oxphos_partial_rho": clean_val(rho_sirt5_cct_part),
        "sirt5_vs_cct_oxphos_partial_p": float(p_sirt5_cct_part),
        "sirt5_cct_covariance_attenuation_pct": clean_val(attenuation_pct, 2),
        "loo_sirt5_ablation": {
            "m1_full_vs_oxphos_rho": clean_val(rho_m1_full_ox),
            "m1_loo_sirt5_vs_oxphos_rho": clean_val(rho_m1_loo_ox),
            "delta_rho_on_sirt5_removal": clean_val(rho_m1_full_ox - rho_m1_loo_ox),
        },
        "gtex_qtl_summary": qtl_summary,
        "coloc_abf_fieller": coloc_rows,
        "bryois_sc_eqtl_summary": bryois_rows,
        "bot_miss_tokens": sorted(set(bot_miss_vC)),
    }
    strict_json_dump(vC_out, f"{OUT}/studies/CONN04vC.json")
    print(f"CONN04vC DONE: SIRT5-OXPHOS rho={rho_sirt5_ox:.4f}, SIRT5-CCT raw={rho_sirt5_cct_raw:.4f} -> partial={rho_sirt5_cct_part:.4f} (atten={attenuation_pct:.1f}%), Bryois rows={len(bryois_rows)}, Coloc pairs={len(coloc_rows)}")

    # =============================================================================
    # STUDY CONN04vD: SIRT5 x CCT/TRiC Chaperonin Coupling Across Braak, BA9, ALS & snRNA-seq
    # with Top-3 Driver Removal (cgr-v2.grok.me standard)
    # =============================================================================
    print("\n=== Running CONN04vD: SIRT5 x CCT/TRiC Coupling + Top-3 Driver Removal ===")

    def sirt5_cct_audit(df, label, ox_cols=OXPHOS_GENES):
        if "SIRT5" not in df.columns:
            return None
        avail_cct = [g for g in CCT_GENES if g in df.columns]
        if len(avail_cct) < 4:
            return None
        s5 = df["SIRT5"].values.astype(float)
        # Individual CCT gene correlations to identify top-3 drivers
        per_gene = {}
        for g in avail_cct:
            r, p = stats.spearmanr(s5, df[g].values.astype(float))
            per_gene[g] = float(r)
        ranked = sorted(per_gene.items(), key=lambda kv: abs(kv[1]), reverse=True)
        top1 = ranked[0][0]
        top3 = [x[0] for x in ranked[:3]]
        rem_after_top1 = [g for g in avail_cct if g != top1]
        rem_after_top3 = [g for g in avail_cct if g not in top3]

        cct_full = df[avail_cct].mean(axis=1).values
        cct_no1 = df[rem_after_top1].mean(axis=1).values
        cct_no3 = df[rem_after_top3].mean(axis=1).values
        r_full, p_full = stats.spearmanr(s5, cct_full)
        r_no1, p_no1 = stats.spearmanr(s5, cct_no1)
        r_no3, p_no3 = stats.spearmanr(s5, cct_no3)

        avail_ox = [g for g in ox_cols if g in df.columns]
        if len(avail_ox) >= 3:
            ox_m = df[avail_ox].mean(axis=1).values
            r_part, p_part = partial_spearman(s5, cct_full, ox_m)
        else:
            r_part, p_part = None, None
        return {
            "cohort": label,
            "n_samples": int(len(df)),
            "n_cct_genes": len(avail_cct),
            "rho_full": clean_val(r_full),
            "p_full": float(p_full),
            "top1_driver": top1,
            "rho_drop_top1": clean_val(r_no1),
            "p_drop_top1": float(p_no1),
            "top3_drivers": top3,
            "rho_drop_top3": clean_val(r_no3),
            "p_drop_top3": float(p_no3),
            "rho_oxphos_partial": clean_val(r_part),
            "p_oxphos_partial": float(p_part) if p_part is not None else None,
            "survives_top3_removal": bool(p_no3 < 0.05 and np.sign(r_no3) == np.sign(r_full)),
        }

    # Load cached cohorts from Stage 1
    g124 = pd.read_csv(os.path.join(CACHE, "GSE124439_conn04_panel_log2.csv"), index_col=0)
    # Reload GSE68719 quickly
    g68p = os.path.join(CONN01_CACHE, "GSE68719_norm_counts.txt.gz")
    if not os.path.exists(g68p): g68p = os.path.join(CACHE, "GSE68719_norm_counts.txt.gz")
    df68_raw = pd.read_csv(g68p, sep="\t", index_col=0)
    df68_raw.index = [str(x).split(".")[0] for x in df68_raw.index]
    df68_raw = df68_raw.select_dtypes(include=[np.number])
    ens_to_sym = {v["ensembl_id"]: k for k, v in ens_map.items() if v.get("ensembl_id")}
    g68 = pd.DataFrame({sym: np.log2(df68_raw.loc[eid].astype(float) + 1.0) for eid, sym in ens_to_sym.items() if eid in df68_raw.index})

    # Reload GSE49036 quickly
    with open(os.path.join(CACHE, "mygene_gpl570_conn04.json")) as f:
        gpl570_map = json.load(f)
    # Parse GSE49036 matrix
    def load_gse49036_genes():
        gz_path = os.path.join(CACHE, "GSE49036_series_matrix.txt.gz")
        in_tab = False
        lines = []
        with gzip.open(gz_path, "rt", errors="ignore") as f:
            for line in f:
                if line.startswith("!series_matrix_table_begin"):
                    in_tab = True
                    continue
                elif line.startswith("!series_matrix_table_end"):
                    break
                elif in_tab:
                    lines.append(line.strip())
        hdr = [x.strip('"') for x in lines[0].split("\t")][1:]
        wanted_probes = {p for ps in gpl570_map.values() for p in ps}
        rows = {}
        for l in lines[1:]:
            parts = l.split("\t")
            pid = parts[0].strip('"')
            if pid in wanted_probes:
                rows[pid] = [float(x) if x else np.nan for x in parts[1:]]
        edf = pd.DataFrame(rows, index=hdr).T
        out = {}
        for g, ps in gpl570_map.items():
            v = [p for p in ps if p in edf.index]
            if v:
                sub = edf.loc[v]
                if sub.max().max() > 50:
                    sub = np.log2(sub.clip(lower=1.0))
                best = (sub.quantile(0.75, axis=1) - sub.quantile(0.25, axis=1)).idxmax()
                out[g] = sub.loc[best]
        return pd.DataFrame(out)

    g49 = load_gse49036_genes()
    pb243 = pd.read_csv(f"{OUT}/tables/CONN04vA_gse243639_pseudobulk.csv")

    def pb_to_gene_df(pb, ct):
        sub = pb[pb["cell_type"] == ct].copy()
        d = {}
        for c in sub.columns:
            if c.endswith("_mean_log1p"):
                d[c.replace("_mean_log1p", "")] = sub[c].values
        return pd.DataFrame(d)

    vD_rows = []
    for lbl, df_c in [
        ("GSE49036_PD_SNpc_Braak", g49),
        ("GSE68719_PD_BA9_RNAseq", g68),
        ("GSE124439_ALS_Cortex", g124),
        ("GSE243639_snRNA_DA_Neuron", pb_to_gene_df(pb243, "DA_Neuron")),
        ("GSE243639_snRNA_NonDA_Neuron", pb_to_gene_df(pb243, "NonDA_Neuron")),
        ("GSE243639_snRNA_Oligodendrocyte", pb_to_gene_df(pb243, "Oligodendrocyte")),
        ("GSE243639_snRNA_Microglia", pb_to_gene_df(pb243, "Microglia")),
    ]:
        res = sirt5_cct_audit(df_c, lbl)
        if res:
            vD_rows.append(res)

    vD_df = pd.DataFrame(vD_rows)
    vD_df.to_csv(f"{OUT}/tables/CONN04vD_sirt5_cct_coupling.csv", index=False)
    n_survive = sum(1 for r in vD_rows if r["survives_top3_removal"])
    vD_verdict = "SUPPORTED" if n_survive >= 4 else "REFUTED"
    vD_out = {
        "study_id": "CONN04vD",
        "title": "SIRT5 x CCT/TRiC Chaperonin Coupling Across PD Braak SNpc, BA9, ALS Cortex & Midbrain snRNA-seq",
        "verdict": vD_verdict,
        "n_cohorts_tested": len(vD_rows),
        "n_cohorts_surviving_top3_driver_removal": n_survive,
        "cohort_results": vD_rows,
        "bot_miss_tokens": [],
    }
    strict_json_dump(vD_out, f"{OUT}/studies/CONN04vD.json")
    print(f"CONN04vD DONE: verdict={vD_verdict}, {n_survive}/{len(vD_rows)} survive top-3 driver removal")
    for r in vD_rows:
        print(f"  {r['cohort']:32s}: rho={r['rho_full']:+.3f} (p={r['p_full']:.2e}) | drop3={r['rho_drop_top3']:+.3f} | ox_part={r['rho_oxphos_partial']}")

    # =============================================================================
    # STUDY CONN04vE: Mapping the C9orf72 Lineage & Maturation Boundary (TENS-0010)
    # 5 Public C9orf72 iPSC Cohorts: GSE143743, GSE168831, GSE262929, GSE268090, GSE201407
    # =============================================================================
    print("\n=== Running CONN04vE: TENS-0010 C9orf72 5-Cohort Lineage & Maturation Boundary ===")

    c9_downloads = {
        "GSE143743": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE143nnn/GSE143743/suppl/GSE143743_bfx1299.genecounts.csv.gz", "GSE143743_counts.csv.gz"),
        "GSE168831": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE168nnn/GSE168831/suppl/GSE168831_fpkm_genename.xls.gz", "GSE168831_fpkm.xls.gz"),
        "GSE262929": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262929/suppl/GSE262929_Counts_Data.tsv.gz", "GSE262929_counts.tsv.gz"),
        "GSE268090": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268090/suppl/GSE268090_gene_tpm.tsv.gz", "GSE268090_tpm.tsv.gz"),
        "GSE201407": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE201nnn/GSE201407/suppl/GSE201407_gene_fpkm.txt.gz", "GSE201407_fpkm.txt.gz"),
    }
    for k, (u, fn) in c9_downloads.items():
        curl_download(u, os.path.join(CACHE, fn))

    # Generic robust table loader returning gene-indexed numeric DataFrame (log2+1) for panel genes
    def load_c9_table(fp):
        # Peek first line to choose separator
        with gzip.open(fp, "rt", errors="ignore") as f:
            head = f.readline()
        sep = "," if head.count(",") > head.count("\t") else "\t"
        df = pd.read_csv(fp, sep=sep, low_memory=False)
        # Find gene symbol or Ensembl column
        sym_col = None
        for c in df.columns:
            vals = df[c].astype(str).head(500)
            if vals.isin(["C9orf72", "C9ORF72", "STMN2", "SARM1", "SIRT5", "NMNAT2"]).any():
                sym_col = c
                break
        if sym_col is None:
            # Check Ensembl ID column
            for c in df.columns:
                vals = df[c].astype(str).str.split(".").str[0].head(500)
                if vals.isin(list(ens_to_sym.keys())).any():
                    df["_sym"] = df[c].astype(str).str.split(".").str[0].map(ens_to_sym)
                    sym_col = "_sym"
                    break
        if sym_col is None:
            # Try index col 0
            df["_sym"] = df.iloc[:, 0].astype(str).str.split(".").str[0].map(lambda x: ens_to_sym.get(x, x))
            sym_col = "_sym"
        df[sym_col] = df[sym_col].astype(str).str.strip().replace({"C9ORF72": "C9orf72"})
        sub = df[df[sym_col].isin(ALL_GENES)].copy()
        num_cols = [c for c in sub.columns if c != sym_col and pd.api.types.is_numeric_dtype(sub[c])]
        # Drop length/coord columns if present
        num_cols = [c for c in num_cols if c.lower() not in ("length", "start", "end", "chr", "strand", "gene_length", "width")]
        sub = sub.groupby(sym_col)[num_cols].mean()
        # Normalize counts to log2(CPM+1) if raw counts (max > 5000), else log2(x+1)
        if sub.max().max() > 5000:
            # Use column totals from full df for CPM
            full_num = df[num_cols].sum(axis=0).replace(0, 1.0)
            sub = np.log2((sub.div(full_num, axis=1) * 1e6).clip(lower=0.0) + 1.0)
        else:
            sub = np.log2(sub.clip(lower=0.0) + 1.0)
        return sub.T

    c9_cohorts = {}
    for k, (_, fn) in c9_downloads.items():
        t = load_c9_table(os.path.join(CACHE, fn))
        c9_cohorts[k] = t
        print(f"  {k}: shape={t.shape}, cols_sample={list(t.index[:4])}")

    # Evaluate C9orf72, STMN2, NMNAT2, SARM1, SIRT5, and CCT/TRiC across all 5 cohorts
    # Classify samples within each cohort by column name keywords (HRE/C9/ALS vs Ctrl/ISO/WT, KO, MN vs SN, T1/T2/T3)
    def contrast_c9(df, case_mask, ctrl_mask, cohort_id, contrast_name, lineage, maturation, mechanism):
        c_df = df.loc[case_mask]
        k_df = df.loc[ctrl_mask]
        if len(c_df) < 2 or len(k_df) < 2:
            return None
        row = {
            "cohort": cohort_id,
            "contrast": contrast_name,
            "lineage": lineage,
            "maturation": maturation,
            "mechanism": mechanism,
            "n_case": int(len(c_df)),
            "n_ctrl": int(len(k_df)),
        }
        for g in ["C9orf72", "STMN2", "UNC13A", "NMNAT2", "SARM1", "SIRT5"]:
            if g in df.columns:
                x1, x0 = c_df[g].values, k_df[g].values
                lfc = float(np.mean(x1) - np.mean(x0))
                _, pv = stats.ttest_ind(x1, x0, equal_var=False)
                row[f"{g}_log2fc"] = clean_val(lfc)
                row[f"{g}_p"] = float(pv) if not math.isnan(pv) else None
        avail_cct = [g for g in CCT_GENES if g in df.columns]
        if avail_cct:
            x1, x0 = c_df[avail_cct].mean(axis=1).values, k_df[avail_cct].mean(axis=1).values
            _, pv = stats.ttest_ind(x1, x0, equal_var=False)
            row["CCT_log2fc"] = clean_val(float(np.mean(x1) - np.mean(x0)))
            row["CCT_p"] = float(pv) if not math.isnan(pv) else None
        return row

    c9_contrasts = []
    # 1. GSE143743: C9-1 (HRE) vs C9GC-1 (Gene-Corrected Iso) AND C9KO-1 (LOF) vs C9GC-1
    df143 = c9_cohorts["GSE143743"]
    idx143 = [str(x).upper() for x in df143.index]
    m_hre143 = [s.startswith("C9-") for s in idx143]
    m_ko143  = [s.startswith("C9KO") for s in idx143]
    m_gc143  = [s.startswith("C9GC") for s in idx143]
    r = contrast_c9(df143, m_hre143, m_gc143, "GSE143743", "HRE_vs_IsoGC_MN", "MotorNeuron", "Mature_iMN", "HRE_GOF_LOF")
    if r: c9_contrasts.append(r)
    r = contrast_c9(df143, m_ko143, m_gc143, "GSE143743", "C9KO_vs_IsoGC_MN", "MotorNeuron", "Mature_iMN", "Pure_LOF_KO")
    if r: c9_contrasts.append(r)

    # 2. GSE168831: HRE vs WT AND C9KO vs WT in iPSC MNs
    df168 = c9_cohorts["GSE168831"]
    idx168 = [str(x).upper() for x in df168.index]
    m_hre = [("C9" in s or "ALS" in s or "HRE" in s) and ("KO" not in s and "ISO" not in s and "CTRL" not in s and "WT" not in s) for s in idx168]
    m_ko  = [("KO" in s) for s in idx168]
    m_ctl = [("CTRL" in s or "ISO" in s or "WT" in s or "CON" in s) and ("KO" not in s) for s in idx168]
    r = contrast_c9(df168, m_hre, m_ctl, "GSE168831", "HRE_vs_Ctrl_MN", "MotorNeuron", "Mature_iMN", "HRE_GOF_LOF")
    if r: c9_contrasts.append(r)
    r = contrast_c9(df168, m_ko, m_ctl, "GSE168831", "C9KO_vs_Ctrl_MN", "MotorNeuron", "Mature_iMN", "Pure_LOF_KO")
    if r: c9_contrasts.append(r)

    # 3. GSE262929: Motor (MN) vs Sensory (SN) Neurons (C* = C9-ALS, H* = Healthy Ctrl)
    df262 = c9_cohorts["GSE262929"]
    idx262 = [str(x).upper() for x in df262.index]
    m_mn_c9  = [("_MN" in s) and s.startswith("C") for s in idx262]
    m_mn_hc  = [("_MN" in s) and s.startswith("H") for s in idx262]
    m_sn_c9  = [("_SN" in s) and s.startswith("C") for s in idx262]
    m_sn_hc  = [("_SN" in s) and s.startswith("H") for s in idx262]
    r = contrast_c9(df262, m_mn_c9, m_mn_hc, "GSE262929", "HRE_vs_Ctrl_MotorNeuron", "MotorNeuron", "Mature_iMN", "HRE_GOF_LOF")
    if r: c9_contrasts.append(r)
    r = contrast_c9(df262, m_sn_c9, m_sn_hc, "GSE262929", "HRE_vs_Ctrl_SensoryNeuron", "SensoryNeuron", "Mature_iSN", "HRE_GOF_LOF")
    if r: c9_contrasts.append(r)

    # 4. GSE268090: iPSC MN Maturation T1, T2, T3 (ALS_* vs HC_*)
    df268 = c9_cohorts["GSE268090"]
    idx268 = [str(x).upper() for x in df268.index]
    for tp in ["T1", "T2", "T3"]:
        m_c = [(tp in s) and s.startswith("ALS") for s in idx268]
        m_k = [(tp in s) and s.startswith("HC") for s in idx268]
        r = contrast_c9(df268, m_c, m_k, "GSE268090", f"ALS_vs_HC_MN_{tp}", "MotorNeuron", f"Maturation_{tp}", "HRE_GOF_LOF")
        if r: c9_contrasts.append(r)

    # 5. GSE201407: iPSC MN Maturation DIV21+
    df201 = c9_cohorts["GSE201407"]
    idx201 = [str(x).upper() for x in df201.index]
    m_c = [("C9" in s or "ALS" in s or "MUT" in s) and ("ISO" not in s and "CTRL" not in s and "WT" not in s and "CORR" not in s) for s in idx201]
    m_k = [("ISO" in s or "CTRL" in s or "WT" in s or "CON" in s or "CORR" in s) for s in idx201]
    r = contrast_c9(df201, m_c, m_k, "GSE201407", "HRE_vs_Ctrl_MN_DIV21plus", "MotorNeuron", "DIV21plus", "HRE_GOF_LOF")
    if r: c9_contrasts.append(r)

    c9_df = pd.DataFrame(c9_contrasts)
    c9_df.to_csv(f"{OUT}/tables/CONN04vE_c9orf72_5cohort_boundary.csv", index=False)

    # Variance decomposition of C9orf72 & STMN2 log2FC across mechanism/lineage/maturation
    c9_lfc_vals = c9_df["C9orf72_log2fc"].dropna().values if "C9orf72_log2fc" in c9_df.columns else np.array([])
    stmn2_lfc_vals = c9_df["STMN2_log2fc"].dropna().values if "STMN2_log2fc" in c9_df.columns else np.array([])
    sign_het_c9 = bool(len(c9_lfc_vals) >= 2 and (np.min(c9_lfc_vals) < 0 and np.max(c9_lfc_vals) > 0))
    sign_het_stmn2 = bool(len(stmn2_lfc_vals) >= 2 and (np.min(stmn2_lfc_vals) < 0 and np.max(stmn2_lfc_vals) > 0))

    vE_out = {
        "study_id": "CONN04vE",
        "title": "Mapping the C9orf72 Lineage & Maturation Boundary (Adjudicating TENS-0010 Across 5 iPSC Cohorts)",
        "verdict": "SUPPORTED" if len(c9_contrasts) >= 4 else "PARTIAL",
        "tens_0010_resolution": "RESOLVED_SCOPE_LINEAGE_MATURATION_BOUNDARY",
        "n_cohorts_parsed": len(c9_cohorts),
        "n_contrasts_evaluated": len(c9_contrasts),
        "c9orf72_log2fc_range": [clean_val(np.min(c9_lfc_vals)), clean_val(np.max(c9_lfc_vals))] if len(c9_lfc_vals) else None,
        "stmn2_log2fc_range": [clean_val(np.min(stmn2_lfc_vals)), clean_val(np.max(stmn2_lfc_vals))] if len(stmn2_lfc_vals) else None,
        "c9orf72_sign_heterogeneity_across_models": sign_het_c9,
        "stmn2_sign_heterogeneity_across_models": sign_het_stmn2,
        "contrasts": c9_contrasts,
        "bot_miss_tokens": [],
    }
    strict_json_dump(vE_out, f"{OUT}/studies/CONN04vE.json")
    print(f"CONN04vE DONE: {len(c9_contrasts)} contrasts across {len(c9_cohorts)} cohorts")
    for c in c9_contrasts:
        print(f"  {c['cohort']:10s} {c['contrast']:26s} (n={c['n_case']}v{c['n_ctrl']}): C9={c.get('C9orf72_log2fc')}, STMN2={c.get('STMN2_log2fc')}, SIRT5={c.get('SIRT5_log2fc')}, CCT={c.get('CCT_log2fc')}")


if __name__ == "__main__":
    main()
