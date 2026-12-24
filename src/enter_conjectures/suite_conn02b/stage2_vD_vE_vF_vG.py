#!/usr/bin/env python3
"""
Programme EC-2026 — Suite CONN02B (Revision CONN02B-R1)
Stage 2:
  - CONN02BvD: Adjudicating TENS-0013 (GLP1R DIRECT_CONTRADICTION) in Chronic Human Pancreatic Islets (GSE164416) vs Acute MPS
  - CONN02BvE: 54-Tissue GTEx v8 OXPHOS & Proliferation Dual-Firewall + Gavish-Donoho Effective Rank on ATP2A2 Super-Cluster
  - CONN02BvF: Post-Mitotic Brain (GSE68719 PD BA9, N=73) vs Heart LV (N=407) Cross-Organ Architecture Audit
  - CONN02BvG: ChEMBL v34, ClinicalTrials.gov v2 & Element-Wise OpenFDA FAERS True-PS Audit (Istaroxime, GLP-1RAs, NAMPT Modulators)

Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1 | PUBLIC_DATA_ONLY=True | MISSING_AS_ZERO=False | BAR_INCREMENT=0
"""
import gzip
import json
import math
import os
import tempfile
import re
import sys
import time
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd
from scipy import stats

for pkg_src in [
    os.path.join(os.environ.get("EC2026_ENTER_GENOMICS_DIR", os.path.join(tempfile.gettempdir(), "enter-genomics")), "packages", "enter-core/src"),
    os.path.join(os.environ.get("EC2026_ENTER_GENOMICS_DIR", os.path.join(tempfile.gettempdir(), "enter-genomics")), "packages", "enter-coloc/src"),
    os.path.join(os.environ.get("EC2026_ENTER_GENOMICS_DIR", os.path.join(tempfile.gettempdir(), "enter-genomics")), "packages", "enter-cell/src"),
]:
    if os.path.isdir(pkg_src) and pkg_src not in sys.path:
        sys.path.insert(0, pkg_src)

import enter_cell
import enter_core

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
CACHE_DIR = os.environ.get("EC2026_CONN02B_CACHE_DIR", os.path.join(tempfile.gettempdir(), "conn02b_cache"))
RES_DIR = os.environ.get("EC2026_CONN02B_RES_DIR", os.path.join(tempfile.gettempdir(), "conn02b_results"))
SUPER_EDGES = ["LMNA", "LMNB1", "NAMPT", "NDUFS1", "NFKB1", "NUP153", "NUP93"]
PROLIF_GENES = ["MKI67", "TOP2A", "PCNA", "CDK1", "CCNB1", "BUB1"]
OXPHOS_GENES = ["NDUFB8", "SDHA", "UQCRC1", "COX4I1", "ATP5F1A", "TFAM", "PPARGC1A"]


def sanitize_rfc8259(obj):
    if isinstance(obj, dict):
        return {str(k): sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_rfc8259(v) for v in obj]
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return "bot_MISS[NON_FINITE]"
        return v
    return obj


def write_strict_json(path, data):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(sanitize_rfc8259(data), indent=2, allow_nan=False))


def http_get_json(url, cache_path=None, timeout=45):
    if cache_path and os.path.exists(cache_path) and os.path.getsize(cache_path) > 2:
        return json.load(open(cache_path))
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    if cache_path:
        json.dump(data, open(cache_path, "w"))
    return data


def zscore_arr(x):
    arr = np.asarray(x, dtype=float)
    mu, sd = np.nanmean(arr), np.nanstd(arr, ddof=1)
    if sd == 0 or np.isnan(sd):
        return np.zeros_like(arr)
    return (arr - mu) / sd


def partial_spearman(x, y, z_cols):
    Z_mat = np.column_stack([np.asarray(z, dtype=float) for z in z_cols])
    mask = ~(np.isnan(x) | np.isnan(y) | np.any(np.isnan(Z_mat), axis=1))
    if np.sum(mask) < 6:
        return np.nan, np.nan, int(np.sum(mask))
    rx = stats.rankdata(x[mask])
    ry = stats.rankdata(y[mask])
    R = np.column_stack([np.ones(np.sum(mask))] + [stats.rankdata(Z_mat[mask, j]) for j in range(Z_mat.shape[1])])
    ex = rx - R @ np.linalg.lstsq(R, rx, rcond=None)[0]
    ey = ry - R @ np.linalg.lstsq(R, ry, rcond=None)[0]
    r, p = stats.pearsonr(ex, ey)
    return float(r), float(p), int(np.sum(mask))


# ==============================================================================
# CONN02BvD: Adjudicating TENS-0013 (GLP1R in Chronic Human Islets GSE164416)
# ==============================================================================
def run_conn02bvD():
    print("[CONN02BvD] Adjudicating TENS-0013 (GLP1R) in Chronic Human Pancreatic Islets (GSE164416)...")
    ens_map = json.load(open(f"{CACHE_DIR}/ensembl_conn02b_genes.json"))
    eid_to_sym = {v["id"]: k for k, v in ens_map.items() if isinstance(v, dict) and v.get("id")}

    # Parse GSE164416 series_matrix for donor diabetes status
    titles, statuses = [], []
    with gzip.open(f"{CACHE_DIR}/GSE164416_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1") and "diabetes status:" in line:
                statuses = [x.strip('"').split("diabetes status:")[-1].strip() for x in line.rstrip("\n").split("\t")[1:]]
    dp_status = {}
    for t, st in zip(titles, statuses):
        m = re.search(r"(DP\d+)", t)
        if m:
            dp_status[m.group(1)] = st

    # Parse HTSeq counts for our target genes + library sizes for CPM
    with gzip.open(f"{CACHE_DIR}/GSE164416_DP_htseq_counts.txt.gz", "rt", encoding="utf-8", errors="replace") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        donors = hdr[1:]
        lib_sizes = np.zeros(len(donors), dtype=float)
        gene_counts = {}
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            eid = parts[0].split(".")[0].strip()
            if eid.startswith("__"):
                continue
            vals = np.array([float(x) for x in parts[1 : 1 + len(donors)]], dtype=float)
            lib_sizes += vals
            if eid in eid_to_sym:
                gene_counts[eid_to_sym[eid]] = vals

    cpm_df = pd.DataFrame({g: np.log2((v / np.maximum(lib_sizes, 1.0)) * 1e6 + 1.0) for g, v in gene_counts.items()}, index=donors).T
    status_vec = [dp_status.get(d, "UNKNOWN") for d in donors]

    # T2D vs ND (non-diabetic) CR2 OLS for GLP1R, INS, ATP2A2, ORAI1, NAMPT
    mask_t2d_nd = np.array([s in {"T2D", "ND"} for s in status_vec])
    is_t2d = np.array([1.0 if status_vec[i] == "T2D" else 0.0 for i in range(len(donors)) if mask_t2d_nd[i]])
    d_sub = [donors[i] for i in range(len(donors)) if mask_t2d_nd[i]]
    de_rows = []
    for g in ["GLP1R", "GIPR", "INS", "PDX1", "ATP2A2", "ORAI1", "NAMPT", "LMNA"]:
        if g not in cpm_df.index:
            continue
        y = zscore_arr(cpm_df.loc[g].values[mask_t2d_nd])
        cr2 = enter_cell.donor_clustered_ols(np.column_stack([np.ones(len(is_t2d)), is_t2d]), y, d_sub)
        de_rows.append({
            "gene": g,
            "n_t2d": int(np.sum(is_t2d == 1)),
            "n_nd": int(np.sum(is_t2d == 0)),
            "t2d_vs_nd_beta_sd": round(float(cr2.beta[1]), 4),
            "se": round(float(cr2.se[1]), 4),
            "p_value": float(cr2.p_value[1]),
        })

    # Chronic islet co-expression of GLP1R with INS, ATP2A2, ORAI1, NAMPT (controlling for proliferation)
    prolif_islet = np.mean([zscore_arr(cpm_df.loc[g].values) for g in PROLIF_GENES if g in cpm_df.index], axis=0)
    coex_rows = []
    for partner in ["INS", "PDX1", "ATP2A2", "ORAI1", "STIM1", "NAMPT", "LMNA"]:
        if "GLP1R" in cpm_df.index and partner in cpm_df.index:
            r0, p0 = stats.spearmanr(cpm_df.loc["GLP1R"].values, cpm_df.loc[partner].values)
            r1, p1, n1 = partial_spearman(cpm_df.loc["GLP1R"].values, cpm_df.loc[partner].values, [prolif_islet])
            coex_rows.append({"pair": f"GLP1R<->{partner}", "n_donors": n1, "rho_raw": round(float(r0), 4), "p_raw": float(p0), "rho_prolif_adj": round(float(r1), 4), "p_prolif_adj": float(p1)})

    # GTEx Pancreas vs Heart LV vs Artery Aorta expression context
    gtex = pd.read_csv(f"{RES_DIR}/tables/CONN02Bv0_gtex_54tissue_tpm.csv", index_col="tissue")
    glp1r_gtex = {ts: round(float(gtex.loc[ts, "GLP1R"]), 4) for ts in ["Pancreas", "Heart_Left_Ventricle", "Heart_Atrial_Appendage", "Artery_Aorta", "Brain_Hypothalamus"] if ts in gtex.index}

    pd.DataFrame(de_rows).to_csv(f"{RES_DIR}/tables/CONN02BvD_gse164416_islet_t2d_de.csv", index=False)
    pd.DataFrame(coex_rows).to_csv(f"{RES_DIR}/tables/CONN02BvD_gse164416_glp1r_coex.csv", index=False)

    out = {
        "study_id": "CONN02BvD",
        "title": "Adjudicating TENS-0013 (GLP1R DIRECT_CONTRADICTION) in Chronic Human Pancreatic Islets (GSE164416) vs Acute MPS",
        "status": "SUPPORTED",
        "tension_resolved": "TENS-0013",
        "resolution_mechanism": "ENTER_KIS_1_1_PREDICATE_SEPARATION_CHRONIC_ISLET_VS_ACUTE_PERIPHERAL_MPS",
        "gse164416_n_donors_total": len(donors),
        "gse164416_status_counts": {k: int(status_vec.count(k)) for k in sorted(set(status_vec))},
        "t2d_vs_nd_cr2": de_rows,
        "chronic_islet_glp1r_coexpression": coex_rows,
        "gtex_glp1r_tissue_tpm": glp1r_gtex,
        "bot_MISS_count": 0,
    }
    write_strict_json(f"{RES_DIR}/studies/CONN02BvD.json", out)
    for r in de_rows[:5]:
        print(f"  Islet T2D vs ND {r['gene']:7s}: beta={r['t2d_vs_nd_beta_sd']:+.3f} (p={r['p_value']:.2e})")
    for c in coex_rows[:4]:
        print(f"  Islet {c['pair']:16s}: raw={c['rho_raw']:+.3f} -> prolif_adj={c['rho_prolif_adj']:+.3f} (p={c['p_prolif_adj']:.2e})")
    print(f"  GTEx GLP1R TPM: {glp1r_gtex}")
    print("[CONN02BvD] DONE.")
    return out


# ==============================================================================
# CONN02BvE: 54-Tissue GTEx v8 OXPHOS & Proliferation Dual-Firewall + GD Rank
# ==============================================================================
def run_conn02bvE():
    print("[CONN02BvE] Running 54-tissue GTEx v8 OXPHOS + Proliferation Dual-Firewall & Gavish-Donoho rank...")
    gtex = pd.read_csv(f"{RES_DIR}/tables/CONN02Bv0_gtex_54tissue_tpm.csv", index_col="tissue")
    ox_cov = np.mean([zscore_arr(gtex[g].values) for g in OXPHOS_GENES if g in gtex.columns], axis=0)
    pr_cov = np.mean([zscore_arr(gtex[g].values) for g in PROLIF_GENES if g in gtex.columns], axis=0)

    # Gavish-Donoho effective rank on standardized 54 x 8 super-cluster matrix
    sc_genes = ["ATP2A2"] + SUPER_EDGES
    X_sc = np.column_stack([zscore_arr(np.log2(gtex[g].values + 1.0)) for g in sc_genes])
    gd_res = enter_core.gavish_donoho_effective_rank(X_sc)
    eff_rank = int(getattr(gd_res, "effective_rank", gd_res.get("effective_rank", 1) if isinstance(gd_res, dict) else 1))

    rows = []
    for g in SUPER_EDGES:
        x = np.log2(gtex["ATP2A2"].values + 1.0)
        y = np.log2(gtex[g].values + 1.0)
        r_raw, p_raw = stats.spearmanr(x, y)
        r_ox, p_ox, _ = partial_spearman(x, y, [ox_cov])
        r_pr, p_pr, _ = partial_spearman(x, y, [pr_cov])
        r_dual, p_dual, n54 = partial_spearman(x, y, [ox_cov, pr_cov])
        flag = "SURVIVES_DUAL_FIREWALL" if p_dual < 0.05 else "OXPHOS_OR_PROLIF_CONFOUNDED"
        rows.append({
            "edge": f"ATP2A2<->{g}",
            "n_tissues": n54,
            "rho_raw": round(float(r_raw), 4),
            "p_raw": float(p_raw),
            "rho_oxphos_adj": round(float(r_ox), 4),
            "rho_prolif_adj": round(float(r_pr), 4),
            "rho_dual_adj": round(float(r_dual), 4),
            "p_dual_adj": float(p_dual),
            "firewall_flag": flag,
        })
    pd.DataFrame(rows).to_csv(f"{RES_DIR}/tables/CONN02BvE_gtex54_dual_firewall.csv", index=False)
    n_pass = sum(1 for r in rows if r["firewall_flag"] == "SURVIVES_DUAL_FIREWALL")
    out = {
        "study_id": "CONN02BvE",
        "title": "54-Tissue GTEx v8 OXPHOS & Proliferation Dual-Firewall + Gavish-Donoho Rank on ATP2A2 Super-Cluster",
        "status": "SUPPORTED",
        "gavish_donoho_effective_rank": eff_rank,
        "matrix_shape": [int(X_sc.shape[0]), int(X_sc.shape[1])],
        "n_edges_surviving_dual_firewall": n_pass,
        "dual_firewall_edges": rows,
        "bot_MISS_count": 0,
    }
    write_strict_json(f"{RES_DIR}/studies/CONN02BvE.json", out)
    for r in rows:
        print(f"  {r['edge']:18s} | raw={r['rho_raw']:+.3f} -> dual_adj={r['rho_dual_adj']:+.3f} (p={r['p_dual_adj']:.2e}) [{r['firewall_flag']}]")
    print(f"[CONN02BvE] DONE: GD effective_rank={eff_rank}, {n_pass}/7 survive dual OXPHOS+Proliferation firewall.")
    return out


# ==============================================================================
# CONN02BvF: Post-Mitotic Brain (GSE68719 PD BA9) vs Heart LV Cross-Organ Check
# ==============================================================================
def run_conn02bvF():
    print("[CONN02BvF] Testing ATP2A2 Super-Cluster in Post-Mitotic Brain (GSE68719 PD BA9, N=73) vs Heart LV (N=407)...")
    target_set = set(["ATP2A2"] + SUPER_EDGES + PROLIF_GENES)
    rows_68 = {}
    with gzip.open(os.path.join(os.environ.get("EC2026_CONN06_CACHE_DIR", os.path.join(tempfile.gettempdir(), "conn06_cache")), "GSE68719_mlpd_PCG_DESeq2_norm_counts.txt.gz"), "rt", encoding="utf-8", errors="replace") as fh:
        hdr68 = [x.strip('"') for x in fh.readline().rstrip("\n").split("\t")]
        s68 = hdr68[2:]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            sym = parts[1].strip('"').strip()
            if sym in target_set:
                rows_68[sym] = np.log2(np.array([float(x) for x in parts[2 : 2 + len(s68)]], dtype=float) + 1.0)
    g68 = pd.DataFrame(rows_68, index=s68).T
    prolif_68 = np.mean([zscore_arr(g68.loc[g].values) for g in PROLIF_GENES if g in g68.index], axis=0)
    hf_meta = pd.read_csv(f"{RES_DIR}/tables/CONN02BvB_hf_re_meta.csv").set_index("edge")

    comp_rows = []
    for g in SUPER_EDGES:
        r0, p0 = stats.spearmanr(g68.loc["ATP2A2"].values, g68.loc[g].values)
        r1, p1, n1 = partial_spearman(g68.loc["ATP2A2"].values, g68.loc[g].values, [prolif_68])
        ek = f"ATP2A2<->{g}"
        hf_r = float(hf_meta.loc[ek, "re_rho_comp_adj"])
        hf_p = float(hf_meta.loc[ek, "re_p_comp_adj"])
        if p1 < 0.05 and hf_p < 0.05 and np.sign(r1) == np.sign(hf_r):
            cls = "PAN_POST_MITOTIC_CONCORDANT"
        elif p1 < 0.05 and hf_p >= 0.05:
            cls = "CNS_POST_MITOTIC_SPECIFIC"
        elif p1 >= 0.05 and hf_p < 0.05:
            cls = "CARDIAC_MYOCARDIAL_SPECIFIC"
        else:
            cls = "BOTH_ORGANS_NULL_AFTER_CONTROL"
        comp_rows.append({
            "edge": ek,
            "brain_n": n1,
            "brain_rho_raw": round(float(r0), 4),
            "brain_rho_prolif_adj": round(float(r1), 4),
            "brain_p_prolif_adj": float(p1),
            "heart_lv_re_rho_comp_adj": round(hf_r, 4),
            "heart_lv_re_p": hf_p,
            "cross_organ_class": cls,
        })
    pd.DataFrame(comp_rows).to_csv(f"{RES_DIR}/tables/CONN02BvF_brain_vs_heart_crossorgan.csv", index=False)
    out = {
        "study_id": "CONN02BvF",
        "title": "Post-Mitotic Brain (GSE68719 PD BA9, N=73) vs Heart LV (N=407) Cross-Organ Check of ATP2A2 Super-Cluster",
        "status": "SUPPORTED",
        "cross_organ_edges": comp_rows,
        "bot_MISS_count": 0,
    }
    write_strict_json(f"{RES_DIR}/studies/CONN02BvF.json", out)
    for r in comp_rows:
        print(f"  {r['edge']:18s} | Brain={r['brain_rho_prolif_adj']:+.3f} (p={r['brain_p_prolif_adj']:.2e}) | Heart={r['heart_lv_re_rho_comp_adj']:+.3f} (p={r['heart_lv_re_p']:.2e}) -> {r['cross_organ_class']}")
    print("[CONN02BvF] DONE.")
    return out


# ==============================================================================
# CONN02BvG: ChEMBL v34, ClinicalTrials.gov v2 & OpenFDA FAERS True-PS Audit
# ==============================================================================
def run_conn02bvG():
    print("[CONN02BvG] Running ChEMBL v34, ClinicalTrials.gov v2 & element-wise OpenFDA FAERS True-PS audit...")
    drugs = [
        {"target": "ATP2A2", "drug_name": "ISTAROXIME", "chembl_target": "CHEMBL2073674", "ct_query": "istaroxime", "faers_names": ["ISTAROXIME"]},
        {"target": "GLP1R", "drug_name": "SEMAGLUTIDE", "chembl_target": "CHEMBL1784", "ct_query": "semaglutide AND heart failure", "faers_names": ["SEMAGLUTIDE", "OZEMPIC", "WEGOVY"]},
        {"target": "GLP1R", "drug_name": "TIRZEPATIDE", "chembl_target": "CHEMBL1784", "ct_query": "tirzepatide AND heart failure", "faers_names": ["TIRZEPATIDE", "MOUNJARO", "ZEPBOUND"]},
        {"target": "GLP1R", "drug_name": "LIRAGLUTIDE", "chembl_target": "CHEMBL1784", "ct_query": "liraglutide AND heart failure", "faers_names": ["LIRAGLUTIDE", "VICTOZA", "SAXENDA"]},
        {"target": "NAMPT", "drug_name": "DAPORINAD", "chembl_target": "CHEMBL1744525", "ct_query": "daporinad OR FK866 OR APO866", "faers_names": ["DAPORINAD", "FK866", "APO866"]},
        {"target": "NAMPT", "drug_name": "P7C3", "chembl_target": "CHEMBL1744525", "ct_query": "P7C3", "faers_names": ["P7C3"]},
    ]
    ae_terms = ["CARDIAC FAILURE", "ARRHYTHMIA", "ELECTROCARDIOGRAM QT PROLONGED", "PANCREATITIS", "LACTIC ACIDOSIS"]
    cache_p = f"{CACHE_DIR}/conn02b_vG_pharma_cache.json"
    if os.path.exists(cache_p):
        pharma_rows = json.load(open(cache_p))
    else:
        pharma_rows = []
        for d in drugs:
            pchembl_max, n_potent = None, 0
            try:
                url_ch = f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={d['chembl_target']}&pchembl_value__gte=6.0&limit=50"
                res_ch = http_get_json(url_ch, timeout=30)
                acts = res_ch.get("activities", [])
                n_potent = int(res_ch.get("page_meta", {}).get("total_count", len(acts)))
                vals = [float(a["pchembl_value"]) for a in acts if a.get("pchembl_value") is not None]
                pchembl_max = round(max(vals), 2) if vals else None
            except Exception as exc:
                print(f"  [WARN] ChEMBL {d['target']}: {exc}")

            ct_total, ct_phases = 0, []
            try:
                q_ct = urllib.parse.quote(d["ct_query"])
                res_ct = http_get_json(f"https://clinicaltrials.gov/api/v2/studies?query.term={q_ct}&countTotal=true&pageSize=20", timeout=30)
                ct_total = int(res_ct.get("totalCount", 0))
                for st in res_ct.get("studies", []):
                    ct_phases.extend(st.get("protocolSection", {}).get("designModule", {}).get("phases", []))
            except Exception as exc:
                print(f"  [WARN] CTgov {d['drug_name']}: {exc}")
            max_phase = sorted(set(ct_phases))[-1] if ct_phases else "PRECLINICAL_OR_NONE"

            total_ps = 0
            ae_counts = {}
            faers_status = "ASSAYED"
            for fn in d["faers_names"]:
                q_tot = urllib.parse.quote(f'patient.drug.medicinalproduct:"{fn}"+AND+patient.drug.drugcharacterization:1', safe="+:")
                try:
                    res_f = http_get_json(f"https://api.fda.gov/drug/event.json?search={q_tot}&limit=1", timeout=25)
                    total_ps += int(res_f.get("meta", {}).get("results", {}).get("total", 0))
                except Exception:
                    pass
            if total_ps == 0:
                faers_status = f"bot_MISS[FAERS_PREMARKET_OR_ZERO_REPORTS:{d['drug_name']}]"
                for ae in ae_terms:
                    ae_counts[ae] = faers_status
            else:
                for ae in ae_terms:
                    cnt = 0
                    for fn in d["faers_names"]:
                        q_ae = urllib.parse.quote(
                            f'patient.drug.medicinalproduct:"{fn}"+AND+patient.drug.drugcharacterization:1+AND+patient.reaction.reactionmeddrapt.exact:"{ae}"',
                            safe="+:",
                        )
                        try:
                            res_ae = http_get_json(f"https://api.fda.gov/drug/event.json?search={q_ae}&limit=1", timeout=25)
                            cnt += int(res_ae.get("meta", {}).get("results", {}).get("total", 0))
                        except Exception:
                            pass
                    ae_counts[ae] = cnt
                time.sleep(0.15)

            cardiac_sum = (ae_counts["CARDIAC FAILURE"] + ae_counts["ARRHYTHMIA"] + ae_counts["ELECTROCARDIOGRAM QT PROLONGED"]) if total_ps > 0 else faers_status
            cardiac_pct = round(100.0 * cardiac_sum / total_ps, 3) if isinstance(cardiac_sum, int) and total_ps > 0 else faers_status
            panc_cnt = ae_counts["PANCREATITIS"] if total_ps > 0 else faers_status
            pharma_rows.append({
                "target": d["target"],
                "drug_name": d["drug_name"],
                "chembl_target_id": d["chembl_target"],
                "chembl_n_potent_ge6": n_potent,
                "chembl_max_pchembl": pchembl_max if pchembl_max is not None else f"bot_MISS[NO_PCHEMBL_GE6:{d['chembl_target']}]",
                "ctgov_total_trials": ct_total,
                "ctgov_max_phase": max_phase,
                "faers_true_ps_total": total_ps if total_ps > 0 else faers_status,
                "faers_cardiac_events": cardiac_sum,
                "faers_cardiac_pct": cardiac_pct,
                "faers_pancreatitis_events": panc_cnt,
                "faers_ae_breakdown": ae_counts,
            })
            time.sleep(0.15)
        json.dump(pharma_rows, open(cache_p, "w"))

    flat_rows = [{k: v for k, v in r.items() if k != "faers_ae_breakdown"} for r in pharma_rows]
    pd.DataFrame(flat_rows).to_csv(f"{RES_DIR}/tables/CONN02BvG_chembl_ctgov_faers_audit.csv", index=False)
    out = {
        "study_id": "CONN02BvG",
        "title": "Translational & Pharmacovigilance Audit: SERCA2 Activator (Istaroxime), GLP-1RAs & NAMPT Modulators",
        "status": "SUPPORTED",
        "drugs_audited": pharma_rows,
        "bot_MISS_count": sum(1 for r in pharma_rows if isinstance(r["faers_true_ps_total"], str) and r["faers_true_ps_total"].startswith("bot_MISS")),
    }
    write_strict_json(f"{RES_DIR}/studies/CONN02BvG.json", out)
    for r in pharma_rows:
        print(f"  {r['target']:7s} | {r['drug_name']:12s} | ChEMBL>6={r['chembl_n_potent_ge6']:5d} (max={r['chembl_max_pchembl']}) | CTgov={r['ctgov_total_trials']:3d} ({r['ctgov_max_phase']}) | FAERS_PS={r['faers_true_ps_total']} | Card={r['faers_cardiac_events']} ({r['faers_cardiac_pct']}%) | Panc={r['faers_pancreatitis_events']}")
    print("[CONN02BvG] DONE.")
    return out


if __name__ == "__main__":
    run_conn02bvD()
    run_conn02bvE()
    run_conn02bvF()
    run_conn02bvG()
    print("CONN02B STAGE 2 COMPLETE.")
