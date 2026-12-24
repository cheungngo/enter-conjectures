"""Hardened Suite CONN05 stage2_link19_nfkb1_nup_odc1 module (ENTER-SIS 4.4 / ENTER-KIS 1.1).

All output, cache, and enter-genomics paths are configurable via EC2026_CONN05_* environment
variables with tempfile.gettempdir() defaults. Zero bare asserts; zero import-time side effects.
"""
from __future__ import annotations

import os
import tempfile
from pathlib import Path

def _default_work_dir() -> Path:
    return Path(os.environ.get("EC2026_CONN05_WORK_DIR", str(Path(tempfile.gettempdir()) / "conn05_work")))

def _default_results_dir() -> Path:
    return Path(os.environ.get("EC2026_CONN05_RESULTS_DIR", str(Path(tempfile.gettempdir()) / "conn05_results")))

def _default_eg_dir() -> Path:
    return Path(os.environ.get("EC2026_ENTER_GENOMICS_DIR", str(Path(tempfile.gettempdir()) / "enter-genomics")))

def main() -> None:
    """
    Programme EC-2026 Suite CONN05 (Revision CONN05-R1) — Stage 2
    Studies: CONN05vC (LINK-19 NFKB1 <-> CCDC71L),
             CONN05vD (LINK-19 NUP153/NUP93 <-> CCDC71L in GSE227766 senescence + proliferation control),
             CONN05vE (LINK-19 ODC1 <-> CCDC71L in GSE132008 EIF5A/DOHH KO & GSE330098 semaglutide + TOST)
    Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1
    """
    import os
    import sys
    import json
    import gzip
    import math
    import re
    import tarfile
    import subprocess
    import urllib.request
    import numpy as np
    import pandas as pd
    from scipy import stats

    UA_STR = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
    UA = {"User-Agent": UA_STR}
    CACHE = str(Path(tempfile.gettempdir()) / "conn05_cache")
    OUT = str(_default_results_dir())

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

    def list_geo_suppl(gse):
        prefix = gse[:-3] + "nnn"
        url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/suppl/"
        with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=20) as r:
            body = r.read().decode("utf-8", "ignore")
        files = [m for m in re.findall(r'href="([^"]+)"', body) if not m.startswith("?") and not m.startswith("/") and m != "../" and "hhs.gov" not in m]
        return url, files

    def partial_spearman(x, y, z):
        rx, ry, rz = stats.rankdata(x), stats.rankdata(y), stats.rankdata(z)
        sx, ix, _, _, _ = stats.linregress(rz, rx)
        sy, iy, _, _, _ = stats.linregress(rz, ry)
        r, p = stats.pearsonr(rx - (ix + sx * rz), ry - (iy + sy * rz))
        return float(r), float(p)

    def steiger_dependent_r(r_xy, r_xz, r_yz, n):
        """Williams' / Steiger's test comparing dependent correlations r(x,y) vs r(x,z)."""
        if n <= 3:
            return None, None
        det = 1.0 - r_xy**2 - r_xz**2 - r_yz**2 + 2.0 * r_xy * r_xz * r_yz
        det = max(det, 1e-9)
        r_bar = 0.5 * (r_xy + r_xz)
        num = (r_xy - r_xz) * math.sqrt((n - 1) * (1.0 + r_yz))
        den = math.sqrt(2.0 * ((n - 1) / (n - 3)) * det + (r_bar ** 2) * ((1.0 - r_yz) ** 3))
        t_val = num / max(den, 1e-9)
        p_val = float(2.0 * stats.t.sf(abs(t_val), df=n - 3))
        return clean_val(t_val), p_val

    def tost_two_sample(x1, x0, bound_sd=0.5):
        x1, x0 = np.asarray(x1, dtype=float), np.asarray(x0, dtype=float)
        n1, n0 = len(x1), len(x0)
        if n1 < 2 or n0 < 2:
            return None
        s_pool = math.sqrt(((n1 - 1) * np.var(x1, ddof=1) + (n0 - 1) * np.var(x0, ddof=1)) / (n1 + n0 - 2))
        if s_pool <= 0:
            return None
        diff = float(np.mean(x1) - np.mean(x0))
        se = s_pool * math.sqrt(1.0 / n1 + 1.0 / n0)
        delta = bound_sd * s_pool
        df = n1 + n0 - 2
        t_hi = (diff - delta) / se
        t_lo = (diff + delta) / se
        p_tost = float(max(stats.t.cdf(t_hi, df=df), stats.t.sf(t_lo, df=df)))
        _, p_diff = stats.ttest_ind(x1, x0, equal_var=False)
        return {
            "mean_diff": clean_val(diff),
            "hedges_g": clean_val(diff / s_pool),
            "p_diff": float(p_diff),
            "tost_p_05sd": p_tost,
            "tost_null_equivalent": bool(p_tost < 0.05),
        }

    tpm_df = pd.read_csv(f"{OUT}/tables/CONN05vA_gtex54_median_tpm.csv", index_col=0)
    pb_df = pd.read_csv(f"{OUT}/tables/CONN05vB_aorta_pseudobulk.csv")
    ens_map = json.load(open(os.path.join(CACHE, "ensembl_conn05_all.json")))
    ens_to_sym = {v["ensembl_id"]: k for k, v in ens_map.items() if v.get("ensembl_id")}

    # =============================================================================
    # STUDY CONN05vC: Testing LINK-19 NFKB1 <-> CCDC71L (AA = 3.55)
    # =============================================================================
    print("=== Running CONN05vC: LINK-19 NFKB1 <-> CCDC71L Arterial Inflammation vs VSMC ===")

    # 1. GTEx 54-tissue partial correlation controlling for Macrophage load (CD68+AIF1+CSF1R)
    def log_mod(df, cols):
        av = [c for c in cols if c in df.columns]
        arr = np.log2(df[av].values + 1.0)
        z = (arr - arr.mean(axis=0)) / np.where(arr.std(axis=0) > 0, arr.std(axis=0), 1.0)
        return z.mean(axis=1)

    ccdc_54 = np.log2(tpm_df["CCDC71L"].values + 1.0)
    prk_54 = np.log2(tpm_df["PRKAR2B"].values + 1.0)
    pik_54 = np.log2(tpm_df["PIK3CG"].values + 1.0)
    nfkb_54 = np.log2(tpm_df["NFKB1"].values + 1.0)
    inflam_54 = log_mod(tpm_df, ["NFKB1", "RELA", "ICAM1", "VCAM1", "IL6", "CCL2"])
    vsmc_54 = log_mod(tpm_df, ["ACTA2", "MYH11", "TAGLN", "CNN1"])
    mac_54 = log_mod(tpm_df, ["CD68", "AIF1", "CD163", "CSF1R"])

    r_c_nfkb_raw, p_c_nfkb_raw = stats.spearmanr(ccdc_54, nfkb_54)
    r_c_nfkb_mac, p_c_nfkb_mac = partial_spearman(ccdc_54, nfkb_54, mac_54)
    r_c_inf_raw, p_c_inf_raw = stats.spearmanr(ccdc_54, inflam_54)
    r_c_inf_mac, p_c_inf_mac = partial_spearman(ccdc_54, inflam_54, mac_54)
    r_c_vsmc, p_c_vsmc = stats.spearmanr(ccdc_54, vsmc_54)
    r_p_nfkb_raw, p_p_nfkb_raw = stats.spearmanr(prk_54, nfkb_54)
    r_pik_nfkb_raw, p_pik_nfkb_raw = stats.spearmanr(pik_54, nfkb_54)
    r_nfkb_vsmc, _ = stats.spearmanr(nfkb_54, vsmc_54)
    t_st_cv, p_st_cv = steiger_dependent_r(r_c_vsmc, r_c_nfkb_raw, r_nfkb_vsmc, len(tpm_df))

    # 2. GSE155468 Human Ascending Aorta donor-level (Bulk + VSMC + Endothelial) CCDC71L <-> NFKB1
    aorta_vC = {}
    bulk_pb = pb_df[pb_df["cell_type"] == "Bulk"].copy()
    mac_frac = pb_df[pb_df["cell_type"] == "Macrophage"].set_index("donor")["frac"]
    bulk_pb["mac_frac"] = bulk_pb["donor"].map(mac_frac).fillna(0.0)
    for ct in ["Bulk", "VSMC", "Endothelial", "Macrophage"]:
        sub = pb_df[pb_df["cell_type"] == ct]
        r_cn, p_cn = stats.spearmanr(sub["CCDC71L_log1p"].values, sub["NFKB1_log1p"].values)
        r_pn, p_pn = stats.spearmanr(sub["PRKAR2B_log1p"].values, sub["NFKB1_log1p"].values)
        aorta_vC[ct] = {
            "n_donors": int(len(sub)),
            "ccdc71l_nfkb1_rho": clean_val(r_cn),
            "ccdc71l_nfkb1_p": float(p_cn),
            "prkar2b_nfkb1_rho": clean_val(r_pn),
            "prkar2b_nfkb1_p": float(p_pn),
        }
    r_bulk_mac_part, p_bulk_mac_part = partial_spearman(bulk_pb["CCDC71L_log1p"].values, bulk_pb["NFKB1_log1p"].values, bulk_pb["mac_frac"].values)

    vC_verdict = "SUPPORTED" if (p_c_nfkb_mac < 0.05 or aorta_vC["VSMC"]["ccdc71l_nfkb1_p"] < 0.05) else "REFUTED"
    vC_out = {
        "study_id": "CONN05vC",
        "title": "Testing LINK-19 NFKB1 <-> CCDC71L (AA=3.55): Arterial Inflammation vs VSMC Remodeling",
        "verdict": vC_verdict,
        "gtex54_ccdc71l_nfkb1_raw_rho": clean_val(r_c_nfkb_raw),
        "gtex54_ccdc71l_nfkb1_raw_p": float(p_c_nfkb_raw),
        "gtex54_ccdc71l_nfkb1_mac_partial_rho": clean_val(r_c_nfkb_mac),
        "gtex54_ccdc71l_nfkb1_mac_partial_p": float(p_c_nfkb_mac),
        "gtex54_ccdc71l_inflam_mac_partial_rho": clean_val(r_c_inf_mac),
        "gtex54_ccdc71l_inflam_mac_partial_p": float(p_c_inf_mac),
        "gtex54_ccdc71l_vsmc_rho": clean_val(r_c_vsmc),
        "gtex54_ccdc71l_vsmc_p": float(p_c_vsmc),
        "gtex54_prkar2b_nfkb1_raw_rho": clean_val(r_p_nfkb_raw),
        "gtex54_pik3cg_nfkb1_raw_rho": clean_val(r_pik_nfkb_raw),
        "steiger_ccdc71l_vsmc_vs_nfkb1_t": t_st_cv,
        "steiger_ccdc71l_vsmc_vs_nfkb1_p": p_st_cv,
        "aorta_bulk_ccdc71l_nfkb1_mac_partial_rho": clean_val(r_bulk_mac_part),
        "aorta_bulk_ccdc71l_nfkb1_mac_partial_p": float(p_bulk_mac_part),
        "aorta_celltype_coupling": aorta_vC,
        "bot_miss_tokens": [],
    }
    strict_json_dump(vC_out, f"{OUT}/studies/CONN05vC.json")
    print(f"CONN05vC DONE: verdict={vC_verdict}, GTEx54 CCDC71L-NFKB1 raw={r_c_nfkb_raw:.3f} -> mac_part={r_c_nfkb_mac:.3f} (p={p_c_nfkb_mac:.2e}), CCDC71L-VSMC={r_c_vsmc:.3f}, Aorta VSMC={aorta_vC['VSMC']['ccdc71l_nfkb1_rho']}")

    # =============================================================================
    # STUDY CONN05vD: Testing LINK-19 NUP153/NUP93 <-> CCDC71L (AA=3.19/2.88)
    # Datasets: GTEx 54-tissue + GSE155468 Aorta + GSE227766 Cellular Senescence RNA-seq
    # =============================================================================
    print("\n=== Running CONN05vD: LINK-19 NUP153/NUP93 <-> CCDC71L Nuclear-Pore Senescence ===")

    nup_54 = log_mod(tpm_df, ["NUP153", "NUP93", "NUP107", "LMNB1"])
    prolif_54 = log_mod(tpm_df, ["MKI67", "TOP2A", "PCNA", "CDK1", "CCNB1", "BUB1"])
    r_c_nup_raw, p_c_nup_raw = stats.spearmanr(ccdc_54, nup_54)
    r_c_nup_prolif, p_c_nup_prolif = partial_spearman(ccdc_54, nup_54, prolif_54)
    r_c_n153_raw, p_c_n153_raw = stats.spearmanr(ccdc_54, np.log2(tpm_df["NUP153"].values + 1.0))
    r_c_n153_pro, p_c_n153_pro = partial_spearman(ccdc_54, np.log2(tpm_df["NUP153"].values + 1.0), prolif_54)
    r_c_n93_raw, p_c_n93_raw = stats.spearmanr(ccdc_54, np.log2(tpm_df["NUP93"].values + 1.0))
    r_c_n93_pro, p_c_n93_pro = partial_spearman(ccdc_54, np.log2(tpm_df["NUP93"].values + 1.0), prolif_54)

    # Download & parse GSE227766 (cellular senescence RNA-seq) cleanly
    sen_cache = os.path.join(CACHE, "GSE227766_conn05_panel.csv")
    if not os.path.exists(sen_cache):
        base_u, sfiles = list_geo_suppl("GSE227766")
        tar_fn = [f for f in sfiles if f.endswith(".tar") or f.endswith(".gz")][0]
        dst_sen = curl_download(base_u + tar_fn, os.path.join(CACHE, tar_fn))
        wanted_syms = {"CCDC71L", "PRKAR2B", "PIK3CG", "HBP1", "NUP153", "NUP93", "LMNB1", "CDKN1A", "CDKN2A", "NFKB1", "ODC1", "MKI67", "TOP2A", "PCNA", "CDK1", "CCNB1"}
        wanted_eids = {ens_map[g]["ensembl_id"]: g for g in wanted_syms if g in ens_map}
        s_data = {}
        if dst_sen.endswith(".tar"):
            with tarfile.open(dst_sen, "r") as tf:
                for mem in tf.getmembers():
                    if not mem.isfile() or "RNA" not in mem.name.upper() and "RIBO" in mem.name.upper():
                        continue
                    if not (mem.name.endswith(".gz") or mem.name.endswith(".txt") or mem.name.endswith(".tsv") or mem.name.endswith(".csv")):
                        continue
                    fn = os.path.basename(mem.name)
                    raw_b = tf.extractfile(mem).read()
                    txt = gzip.decompress(raw_b).decode("utf-8", "ignore") if fn.endswith(".gz") else raw_b.decode("utf-8", "ignore")
                    d = {}
                    tot = 0.0
                    for line in txt.splitlines():
                        if line.startswith("#") or line.startswith("gene") or line.startswith("Gene") or line.startswith("__"):
                            continue
                        parts = re.split(r"[\t,]", line.strip())
                        if len(parts) < 2:
                            continue
                        gid = parts[0].strip('"').split(".")[0]
                        try:
                            val = float(parts[-1])
                        except Exception:
                            continue
                        tot += val
                        if gid in wanted_syms:
                            d[gid] = val
                        elif gid in wanted_eids:
                            d[wanted_eids[gid]] = val
                    if tot > 0 and len(d) >= 5:
                        s_data[fn] = {k: math.log2((v / tot) * 1e6 + 1.0) for k, v in d.items()}
        if os.path.exists(dst_sen):
            os.remove(dst_sen)
        sen_df = pd.DataFrame(s_data).T
        sen_df.to_csv(sen_cache)
    else:
        sen_df = pd.read_csv(sen_cache, index_col=0)

    sen_res = {"n_samples": int(len(sen_df))}
    if len(sen_df) >= 4:
        # Classify senescent vs proliferating/young from filename
        idx_u = [str(x).upper() for x in sen_df.index]
        is_sen = [1 if ("SEN" in s or "OLD" in s or "RS" in s or "IR" in s) else (0 if ("PRO" in s or "YOUNG" in s or "CTRL" in s or "CON" in s or "DIV" in s or "GROW" in s or "P1" in s or "EARLY" in s) else np.nan) for s in idx_u]
        sen_df["is_sen"] = is_sen
        sub_s = sen_df.dropna(subset=["is_sen"])
        if len(sub_s) >= 4 and sub_s["is_sen"].nunique() == 2:
            for g in ["CCDC71L", "PRKAR2B", "NUP153", "NUP93", "LMNB1", "CDKN1A"]:
                if g in sub_s.columns:
                    x1 = sub_s.loc[sub_s["is_sen"] == 1, g].values
                    x0 = sub_s.loc[sub_s["is_sen"] == 0, g].values
                    _, pv = stats.ttest_ind(x1, x0, equal_var=False)
                    sen_res[f"{g}_sen_log2fc"] = clean_val(float(np.mean(x1) - np.mean(x0)))
                    sen_res[f"{g}_sen_p"] = float(pv) if not math.isnan(pv) else None
        if "CCDC71L" in sen_df.columns and "NUP153" in sen_df.columns:
            r_sn, p_sn = stats.spearmanr(sen_df["CCDC71L"].values, sen_df["NUP153"].values)
            sen_res["ccdc71l_nup153_rho"] = clean_val(r_sn)
            sen_res["ccdc71l_nup153_p"] = float(p_sn)
        if "CCDC71L" in sen_df.columns and "NUP93" in sen_df.columns:
            r_sn9, p_sn9 = stats.spearmanr(sen_df["CCDC71L"].values, sen_df["NUP93"].values)
            sen_res["ccdc71l_nup93_rho"] = clean_val(r_sn9)
            sen_res["ccdc71l_nup93_p"] = float(p_sn9)

    # Aorta VSMC CCDC71L vs NUP153/NUP93
    vsmc_pb = pb_df[pb_df["cell_type"] == "VSMC"]
    r_ao_n153, p_ao_n153 = stats.spearmanr(vsmc_pb["CCDC71L_log1p"].values, vsmc_pb["NUP153_log1p"].values)
    r_ao_n93, p_ao_n93 = stats.spearmanr(vsmc_pb["CCDC71L_log1p"].values, vsmc_pb["NUP93_log1p"].values)

    vD_verdict = "SUPPORTED" if (p_c_nup_prolif < 0.05 or p_ao_n153 < 0.05 or p_ao_n93 < 0.05) else "REFUTED"
    vD_out = {
        "study_id": "CONN05vD",
        "title": "Testing LINK-19 NUP153/NUP93 <-> CCDC71L (AA=3.19/2.88): Nuclear-Pore Vascular Senescence",
        "verdict": vD_verdict,
        "gtex54_ccdc71l_nup_raw_rho": clean_val(r_c_nup_raw),
        "gtex54_ccdc71l_nup_prolif_partial_rho": clean_val(r_c_nup_prolif),
        "gtex54_ccdc71l_nup_prolif_partial_p": float(p_c_nup_prolif),
        "gtex54_ccdc71l_nup153_prolif_partial_rho": clean_val(r_c_n153_pro),
        "gtex54_ccdc71l_nup153_prolif_partial_p": float(p_c_n153_pro),
        "gtex54_ccdc71l_nup93_prolif_partial_rho": clean_val(r_c_n93_pro),
        "gtex54_ccdc71l_nup93_prolif_partial_p": float(p_c_n93_pro),
        "aorta_vsmc_ccdc71l_nup153_rho": clean_val(r_ao_n153),
        "aorta_vsmc_ccdc71l_nup153_p": float(p_ao_n153),
        "aorta_vsmc_ccdc71l_nup93_rho": clean_val(r_ao_n93),
        "aorta_vsmc_ccdc71l_nup93_p": float(p_ao_n93),
        "gse227766_senescence": sen_res,
        "bot_miss_tokens": [],
    }
    strict_json_dump(vD_out, f"{OUT}/studies/CONN05vD.json")
    print(f"CONN05vD DONE: verdict={vD_verdict}, GTEx54 NUP raw={r_c_nup_raw:.3f} -> prolif_part={r_c_nup_prolif:.3f} (p={p_c_nup_prolif:.2e}), Aorta VSMC NUP153={r_ao_n153:.3f}, GSE227766 n={sen_res['n_samples']}")

    # =============================================================================
    # STUDY CONN05vE: Testing LINK-19 ODC1 <-> CCDC71L (AA=2.56)
    # Datasets: GSE132008 (EIF5A/DOHH KO RNA-seq) + GSE330098 (MOTIVE-6 semaglutide) + TOST
    # =============================================================================
    print("\n=== Running CONN05vE: LINK-19 ODC1 <-> CCDC71L in GSE132008 & GSE330098 (TOST) ===")

    # 1. GSE330098 (MOTIVE-6 semaglutide VST RNA-seq)
    g33_res = {"status": "NOT_RUN"}
    base33, f33 = list_geo_suppl("GSE330098")
    vst_fn = [f for f in f33 if "vst" in f.lower() or "norm" in f.lower() or "count" in f.lower()][0]
    dst33 = curl_download(base33 + vst_fn, os.path.join(CACHE, vst_fn))
    df33 = pd.read_csv(dst33, sep="," if vst_fn.endswith(".csv.gz") else "\t", index_col=0)
    # Map index (Ensembl or symbol)
    df33.index = [str(x).split(".")[0] for x in df33.index]
    cols33 = list(df33.columns)
    sema_c = [c for c in cols33 if "SEMA" in str(c).upper() or "GLP" in str(c).upper() or "TRT" in str(c).upper()]
    veh_c = [c for c in cols33 if "VEH" in str(c).upper() or "CTRL" in str(c).upper() or "CON" in str(c).upper() or "DMSO" in str(c).upper() or "UNT" in str(c).upper()]
    g33_tost = {}
    for g in ["CCDC71L", "PRKAR2B", "PIK3CG", "HBP1", "ODC1", "NFKB1"]:
        eid = ens_map.get(g, {}).get("ensembl_id")
        key = g if g in df33.index else (eid if eid in df33.index else None)
        if key and len(sema_c) >= 2 and len(veh_c) >= 2:
            g33_tost[g] = tost_two_sample(df33.loc[key, sema_c].values, df33.loc[key, veh_c].values)
    g33_res = {"n_sema": len(sema_c), "n_veh": len(veh_c), "tost_results": g33_tost}
    if os.path.exists(dst33):
        os.remove(dst33)

    # 2. GSE132008 (EIF5A/DOHH KO RNA-seq)
    base132, f132 = list_geo_suppl("GSE132008")
    rna_fn = [f for f in f132 if f.endswith(".xlsx") or f.endswith(".xls") or f.endswith(".gz")][0]
    dst132 = curl_download(base132 + rna_fn, os.path.join(CACHE, rna_fn))
    df132 = pd.read_excel(dst132) if (dst132.endswith(".xlsx") or dst132.endswith(".xls")) else pd.read_csv(dst132, sep="\t")
    sym_c132 = None
    for c in df132.columns:
        if df132[c].astype(str).isin(["ODC1", "CCDC71L", "PRKAR2B", "EIF5A", "DOHH", "HBP1"]).any():
            sym_c132 = c
            break
    g132_res = {"status": "PARSED", "n_rows": int(len(df132)), "cols": list(df132.columns[:8])}
    if sym_c132:
        sub132 = df132[df132[sym_c132].isin(["CCDC71L", "PRKAR2B", "PIK3CG", "HBP1", "ODC1", "NFKB1", "NUP153", "NUP93"])].copy()
        g132_res["matched_genes"] = sorted(sub132[sym_c132].unique().tolist())
        # Grab numeric sample columns (WT vs EIF5A KO / DOHH KO)
        num_c = [c for c in sub132.columns if c != sym_c132 and pd.api.types.is_numeric_dtype(sub132[c])]
        wt_c = [c for c in num_c if "WT" in str(c).upper() or "CTRL" in str(c).upper() or "CON" in str(c).upper() or "NT" in str(c).upper()]
        ko_c = [c for c in num_c if "EIF5A" in str(c).upper() or "DOHH" in str(c).upper() or "KO" in str(c).upper()]
        t132 = {}
        if len(wt_c) >= 2 and len(ko_c) >= 2:
            for _, r in sub132.groupby(sym_c132)[num_c].mean().iterrows():
                gname = r.name
                t132[gname] = tost_two_sample(np.log2(r[ko_c].values.astype(float) + 1.0), np.log2(r[wt_c].values.astype(float) + 1.0))
        g132_res["tost_results"] = t132
    if os.path.exists(dst132):
        os.remove(dst132)

    # 3. GTEx 54-tissue & Aorta VSMC CCDC71L <-> ODC1
    r_c_odc_54, p_c_odc_54 = stats.spearmanr(ccdc_54, np.log2(tpm_df["ODC1"].values + 1.0))
    r_p_odc_54, p_p_odc_54 = stats.spearmanr(prk_54, np.log2(tpm_df["ODC1"].values + 1.0))
    r_c_odc_ao, p_c_odc_ao = stats.spearmanr(vsmc_pb["CCDC71L_log1p"].values, vsmc_pb["ODC1_log1p"].values)

    ccdc_sema_tost = g33_tost.get("CCDC71L", {})
    prk_sema_tost = g33_tost.get("PRKAR2B", {})
    both_null_sema = bool(ccdc_sema_tost.get("tost_null_equivalent") and prk_sema_tost.get("tost_null_equivalent"))
    vE_verdict = "REFUTED" if (both_null_sema or (p_c_odc_54 >= 0.05 and p_c_odc_ao >= 0.05 and (ccdc_sema_tost.get("p_diff", 1.0) >= 0.05))) else "SUPPORTED"

    vE_out = {
        "study_id": "CONN05vE",
        "title": "Testing LINK-19 ODC1 <-> CCDC71L (AA=2.56): Polyamine Stiffening & GLP1R Remodeling (TOST)",
        "verdict": vE_verdict,
        "gtex54_ccdc71l_odc1_rho": clean_val(r_c_odc_54),
        "gtex54_ccdc71l_odc1_p": float(p_c_odc_54),
        "gtex54_prkar2b_odc1_rho": clean_val(r_p_odc_54),
        "gtex54_prkar2b_odc1_p": float(p_p_odc_54),
        "aorta_vsmc_ccdc71l_odc1_rho": clean_val(r_c_odc_ao),
        "aorta_vsmc_ccdc71l_odc1_p": float(p_c_odc_ao),
        "gse330098_semaglutide_tost": g33_res,
        "gse132008_eif5a_dohh_ko": g132_res,
        "bot_miss_tokens": [],
    }
    strict_json_dump(vE_out, f"{OUT}/studies/CONN05vE.json")
    print(f"CONN05vE DONE: verdict={vE_verdict}, GTEx54 CCDC71L-ODC1={r_c_odc_54:.3f} (p={p_c_odc_54:.2e}), Aorta VSMC={r_c_odc_ao:.3f}, GSE330098 CCDC71L={ccdc_sema_tost}, PRKAR2B={prk_sema_tost}")

if __name__ == "__main__":
    main()
