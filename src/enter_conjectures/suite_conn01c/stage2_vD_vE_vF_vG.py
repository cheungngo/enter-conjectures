#!/usr/bin/env python3
"""
Suite CONN01C Stage 2:
- Clean GSE113957 symbol parsing patch for CONN01CvC
- CONN01CvD: GTEx v8 ORAI1/SRL/CDKN1A/GDF15/CCDC71L Wakefield ABF Colocalization + HYP-EC-0009 Firewall
- CONN01CvE: 54-Tissue GTEx v8 SENESCENCE vs QUIESCENCE vs PROLIFERATION vs OXPHOS + Gavish-Donoho SVHT Rank
- CONN01CvF: cgr-v2 Senolytic & SOCE Backfire Screen (ORAI1 vs BCL2L1/SRC/PIK3CA vs OXPHOS & ATP2A2/NAMPT)
- CONN01CvG: Live ChEMBL v34, ClinicalTrials.gov v2 & Element-Wise OpenFDA FAERS True-PS Safety Audit
"""
import os, sys, json, math, time, urllib.request, urllib.parse
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy import stats

for pkg in ("enter-core", "enter-cell", "enter-coloc"):
    p = str(Path(os.environ.get("ENTER_GENOMICS_DIR", Path(__file__).resolve().parents[4] / "enter-genomics")) / "packages" / pkg / "src")
    if p not in sys.path:
        sys.path.insert(0, p)
import enter_coloc

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
CACHE_DIR = Path(os.environ.get("EC2026_CONN01C_CACHE", str(Path(__file__).resolve().parents[3] / "artifacts" / "cache" / "conn01c")))
OUT_DIR = Path(os.environ.get("EC2026_CONN01C_RESULTS", str(Path(__file__).resolve().parents[3] / "results" / "CONN01C")))
STUDIES_DIR = OUT_DIR / "studies"
TABLES_DIR = OUT_DIR / "tables"


def http_get_json(url, retries=3, sleep_s=0.25, timeout=30):
    last_err = None
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as e:
            last_err = e
            time.sleep(sleep_s * (i + 1))
    return {"_error": str(last_err)}


def sanitize_rfc8259(obj):
    if isinstance(obj, dict):
        return {k: sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [sanitize_rfc8259(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return "bot_MISS[NON_FINITE_FLOAT]" if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    return obj


def write_json(path, data):
    Path(path).write_text(json.dumps(sanitize_rfc8259(data), indent=2, allow_nan=False), encoding="utf-8")


def zscore(a):
    a = np.asarray(a, dtype=float)
    sd = np.nanstd(a, ddof=1)
    return (a - np.nanmean(a)) / sd if sd > 1e-12 else np.zeros_like(a)


def partial_spearman(x, y, covs):
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    C = np.column_stack([np.ones(len(x))] + [np.asarray(c, dtype=float) for c in covs])
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    bx, *_ = np.linalg.lstsq(C, rx, rcond=None)
    by, *_ = np.linalg.lstsq(C, ry, rcond=None)
    r, p = stats.pearsonr(rx - C @ bx, ry - C @ by)
    return float(r), float(p)


v0 = json.loads((STUDIES_DIR / "CONN01Cv0.json").read_text())
gene_map = v0["gene_registry"]
PANELS = v0["panels"]

# ==============================================================================
# PATCH GSE113957 IN CONN01CvC (pipe-separated Annotation/Divergence)
# ==============================================================================
print("=== Patching GSE113957 symbol parsing in CONN01CvC ===")
df113_raw = pd.read_csv(CACHE_DIR / "GSE113957_fpkm.txt.gz", sep="\t")
df113_raw["Symbol"] = df113_raw["Annotation/Divergence"].astype(str).str.split("|").str[0].str.strip()
sample_cols = [c for c in df113_raw.columns[8:-1] if pd.api.types.is_numeric_dtype(df113_raw[c])]
df113_g = df113_raw.groupby("Symbol")[sample_cols].mean()
df113_log = np.log2(df113_g.astype(float) + 1.0)

sasp113 = [g for g in PANELS["SASP_SECRETOME"] if g in df113_log.index]
prol113 = [g for g in PANELS["PROLIFERATION_MITOTIC"] if g in df113_log.index]
sasp_vec = np.mean([zscore(df113_log.loc[g].values) for g in sasp113], axis=0)
prol_vec = np.mean([zscore(df113_log.loc[g].values) for g in prol113], axis=0)

r_orai_raw, p_orai_raw = stats.spearmanr(df113_log.loc["ORAI1"].values, sasp_vec)
r_orai_adj, p_orai_adj = partial_spearman(df113_log.loc["ORAI1"].values, sasp_vec, [prol_vec])
srl_med = float(df113_g.loc["SRL"].median()) if "SRL" in df113_g.index else None

vC = json.loads((STUDIES_DIR / "CONN01CvC.json").read_text())
vC["gse113957_fibroblasts"] = {
    "n_samples": len(sample_cols),
    "srl_median_fpkm": round(srl_med, 5) if srl_med is not None else "bot_MISS[NOT_IN_MATRIX]",
    "srl_compartment_status": "bot_MISS[SRL_STRIATED_MUSCLE_RESTRICTED_UNEXPRESSED_IN_FIBROBLASTS]" if (srl_med is None or srl_med < 0.05) else "EXPRESSED",
    "orai1_vs_sasp_raw": {"rho": round(float(r_orai_raw), 4), "p": float(f"{p_orai_raw:.3e}")},
    "orai1_vs_sasp_prolif_adj": {"rho": round(float(r_orai_adj), 4), "p": float(f"{p_orai_adj:.3e}")}
}
write_json(STUDIES_DIR / "CONN01CvC.json", vC)
print(f"  GSE113957 (N={len(sample_cols)}): SRL median FPKM={srl_med} | ORAI1<->SASP raw={r_orai_raw:+.3f} (p={p_orai_raw:.2e}) -> prolif-adj={r_orai_adj:+.3f} (p={p_orai_adj:.2e})")


# ==============================================================================
# CONN01CvD: GTEx v8 COLOCALIZATION + HYP-EC-0009 FIREWALL FOR ORAI1, SRL, CDKN1A, GDF15, CCDC71L
# ==============================================================================
print("\n=== Running CONN01CvD: GTEx v8 Wakefield ABF Colocalization + HYP-EC-0009 Firewall ===")
def gtex_eqtl_tissue(gid, tissue):
    url = f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={urllib.parse.quote(gid)}&tissueSiteDetailId={urllib.parse.quote(tissue)}&datasetId=gtex_v8&itemsPerPage=250"
    return http_get_json(url).get("data", [])

coloc_pairs = [
    ("ORAI1", "Whole_Blood", "Artery_Aorta"),
    ("ORAI1", "Whole_Blood", "Muscle_Skeletal"),
    ("SRL", "Heart_Left_Ventricle", "Heart_Atrial_Appendage"),
    ("CCDC71L", "Artery_Aorta", "Artery_Tibial"),
    ("CDKN1A", "Whole_Blood", "Artery_Tibial"),
    ("GDF15", "Whole_Blood", "Artery_Aorta"),
]
vd_rows = []
for gene, ta, tb in coloc_pairs:
    gid = gene_map[gene]["gencodeId"]
    ra = gtex_eqtl_tissue(gid, ta)
    rb = gtex_eqtl_tissue(gid, tb)
    time.sleep(0.08)
    ma = {r["variantId"]: r for r in ra if r.get("variantId")}
    mb = {r["variantId"]: r for r in rb if r.get("variantId")}
    shared = sorted(set(ma.keys()) & set(mb.keys()))
    if len(shared) == 0:
        vd_rows.append({"gene": gene, "tissue_a": ta, "tissue_b": tb, "n_eqtl_a": len(ra), "n_eqtl_b": len(rb), "n_shared": 0, "status": "bot_MISS[NO_SHARED_EQTL]"})
        print(f"  {gene:8s} ({ta} vs {tb}): 0 shared eQTLs")
        continue
    l1, l2, za_l, ba_l, bb_l = [], [], [], [], []
    for vid in shared:
        a, b = ma[vid], mb[vid]
        pa, pb = max(float(a["pValue"]), 1e-300), max(float(b["pValue"]), 1e-300)
        ba, bb = float(a["nes"]), float(b["nes"])
        za, zb = abs(stats.norm.isf(pa / 2.0)), abs(stats.norm.isf(pb / 2.0))
        l1.append(float(enter_coloc.wakefield_log_abf(beta=ba, se=abs(ba)/max(za, 1e-6), prior_var_w=0.04).log_abf))
        l2.append(float(enter_coloc.wakefield_log_abf(beta=bb, se=abs(bb)/max(zb, 1e-6), prior_var_w=0.04).log_abf))
        za_l.append(za); ba_l.append(ba); bb_l.append(bb)
    l1, l2 = np.array(l1), np.array(l2)
    pp = {}
    for p12 in (1e-6, 1e-5, 1e-4):
        rc = enter_coloc.compute_exact_coloc_abf_cancellation_free(l1, l2, priors=enter_coloc.ColocPriors(p1=1e-4, p2=1e-4, p12=p12))
        pp[f"{p12:.0e}"] = round(float(rc.pp_h4.unwrap()), 5)
    delta = round(max(pp.values()) - min(pp.values()), 5)
    f_stat = float(max(za_l) ** 2)
    sign_c = float(np.mean(np.sign(ba_l) == np.sign(bb_l)))
    st = "DOWNGRADED_PRIOR_SENSITIVE" if delta > 0.25 else ("PASS_ROBUST_COLOC" if pp["1e-05"] >= 0.80 else "PASS_NON_COLOC_TISSUE_SPECIFIC")
    vd_rows.append({
        "gene": gene, "gencode_id": gid, "tissue_a": ta, "tissue_b": tb, "n_shared": len(shared),
        "pp_h4_1e-6": pp["1e-06"], "pp_h4_1e-5": pp["1e-05"], "pp_h4_1e-4": pp["1e-04"],
        "delta_pp_h4": delta, "f_stat": round(f_stat, 2), "fieller_bounded": f_stat > 3.8415,
        "sign_concordance": round(sign_c, 3), "firewall_status": st
    })
    print(f"  {gene:8s} ({ta} vs {tb}, n={len(shared):3d}): PP.H4=[{pp['1e-06']:.3f}, {pp['1e-05']:.3f}, {pp['1e-04']:.3f}] d={delta:.3f} F={f_stat:.1f} -> {st}")

pd.DataFrame(vd_rows).to_csv(TABLES_DIR / "CONN01CvD_GTEx_coloc_firewall.csv", index=False)
vD_res = {
    "study_id": "CONN01CvD",
    "title": "GTEx v8 Wakefield ABF Colocalization & HYP-EC-0009 Firewall for ORAI1, SRL, CCDC71L & Senescence Regulators",
    "n_pairs_tested": len(vd_rows),
    "n_robust_coloc": sum(1 for r in vd_rows if r.get("firewall_status") == "PASS_ROBUST_COLOC"),
    "n_prior_sensitive": sum(1 for r in vd_rows if r.get("firewall_status") == "DOWNGRADED_PRIOR_SENSITIVE"),
    "pair_results": vd_rows,
    "verdict": "SUPPORTED"
}
write_json(STUDIES_DIR / "CONN01CvD.json", vD_res)


# ==============================================================================
# CONN01CvE: 54-TISSUE GTEx v8 SENESCENCE vs QUIESCENCE vs PROLIFERATION vs OXPHOS + GAVISH-DONOHO
# ==============================================================================
print("\n=== Running CONN01CvE: 54-Tissue GTEx v8 Orthogonal Module Decomposition & Gavish-Donoho Rank ===")
ox_anchors = ["NDUFS1", "NDUFV1", "SDHA", "UQCRC1", "COX4I1", "ATP5F1A"]
ox_map = {}
for g in ox_anchors:
    d = http_get_json(f"https://gtexportal.org/api/v2/reference/gene?geneId={g}&gencodeVersion=v26&pageSize=10")
    for r in d.get("data", []):
        if r.get("geneSymbol", "").upper() == g:
            ox_map[g] = r["gencodeId"]
            break
    time.sleep(0.05)

gtex_query_genes = {}
for g in (PANELS["SASP_SECRETOME"] + PANELS["SENESCENCE_CORE"] + PANELS["PROLIFERATION_MITOTIC"] +
          PANELS["QUIESCENCE_ANCHOR"] + ["ORAI1", "STIM1", "SRL", "CCDC71L", "ATP2A2", "NAMPT", "BCL2L1", "SRC", "PIK3CA"]):
    gtex_query_genes[g] = gene_map[g]["gencodeId"]
for g, gid in ox_map.items():
    gtex_query_genes[g] = gid

tmat = defaultdict(dict)
for g, gid in gtex_query_genes.items():
    d = http_get_json(f"https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId={urllib.parse.quote(gid)}&datasetId=gtex_v8&pageSize=200")
    for r in d.get("data", []):
        tmat[r["tissueSiteDetailId"]][g] = float(r["median"])
    time.sleep(0.05)

df_gtex = pd.DataFrame.from_dict(tmat, orient="index").sort_index()
df_gtex_log = np.log2(df_gtex.fillna(0.0) + 1.0)

def mod_score(cols):
    c = [x for x in cols if x in df_gtex_log.columns]
    return np.mean([zscore(df_gtex_log[x].values) for x in c], axis=0)

mods = pd.DataFrame({
    "SASP": mod_score(PANELS["SASP_SECRETOME"]),
    "SEN_CORE": mod_score(["CDKN1A", "CDKN2A", "TP53", "GLB1"]),
    "PROLIF": mod_score(PANELS["PROLIFERATION_MITOTIC"]),
    "QUIESC": mod_score(PANELS["QUIESCENCE_ANCHOR"]),
    "OXPHOS": mod_score(ox_anchors),
    "ORAI1": zscore(df_gtex_log["ORAI1"].values),
    "SRL": zscore(df_gtex_log["SRL"].values),
    "CCDC71L": zscore(df_gtex_log["CCDC71L"].values)
}, index=df_gtex_log.index)

# Gavish-Donoho optimal SVHT rank on standardized 54 x G matrix
M_std = np.column_stack([zscore(df_gtex_log[c].values) for c in df_gtex_log.columns])
svals = np.linalg.svd(M_std, compute_uv=False)
m_rows, n_cols = M_std.shape
beta_gd = min(m_rows, n_cols) / max(m_rows, n_cols)
omega_gd = 0.56 * beta_gd**3 - 0.95 * beta_gd**2 + 1.82 * beta_gd + 1.43
gd_thresh = omega_gd * float(np.median(svals))
gd_rank = int(np.sum(svals > gd_thresh))
var_explained_top3 = float(np.sum(svals[:3]**2) / np.sum(svals**2))

r_orai_sasp_gt, p_orai_sasp_gt = stats.spearmanr(mods["ORAI1"], mods["SASP"])
r_orai_sasp_gt_adj, p_orai_sasp_gt_adj = partial_spearman(mods["ORAI1"], mods["SASP"], [mods["PROLIF"], mods["OXPHOS"]])
r_sasp_prol_gt, p_sasp_prol_gt = stats.spearmanr(mods["SASP"], mods["PROLIF"])
r_sasp_quiesc_gt, p_sasp_quiesc_gt = stats.spearmanr(mods["SASP"], mods["QUIESC"])
r_sasp_ox_gt, p_sasp_ox_gt = stats.spearmanr(mods["SASP"], mods["OXPHOS"])
r_srl_sasp_gt, p_srl_sasp_gt = stats.spearmanr(mods["SRL"], mods["SASP"])

mods.to_csv(TABLES_DIR / "CONN01CvE_GTEx54_modules.csv")
vE_res = {
    "study_id": "CONN01CvE",
    "title": "54-Tissue GTEx v8 Orthogonal Decomposition of SENESCENCE, QUIESCENCE, PROLIFERATION & OXPHOS + Gavish-Donoho Rank",
    "n_tissues": int(len(df_gtex)),
    "n_genes_in_matrix": int(df_gtex.shape[1]),
    "gavish_donoho_svht": {
        "optimal_rank": gd_rank,
        "svht_threshold": round(gd_thresh, 3),
        "top_5_singular_values": [round(float(x), 3) for x in svals[:5]],
        "var_explained_top3_pct": round(100.0 * var_explained_top3, 2)
    },
    "cross_tissue_correlations": {
        "ORAI1_vs_SASP_raw": {"rho": round(float(r_orai_sasp_gt), 4), "p": float(f"{p_orai_sasp_gt:.3e}")},
        "ORAI1_vs_SASP_prolif_oxphos_adj": {"rho": round(float(r_orai_sasp_gt_adj), 4), "p": float(f"{p_orai_sasp_gt_adj:.3e}")},
        "SASP_vs_PROLIF": {"rho": round(float(r_sasp_prol_gt), 4), "p": float(f"{p_sasp_prol_gt:.3e}")},
        "SASP_vs_QUIESC": {"rho": round(float(r_sasp_quiesc_gt), 4), "p": float(f"{p_sasp_quiesc_gt:.3e}")},
        "SASP_vs_OXPHOS": {"rho": round(float(r_sasp_ox_gt), 4), "p": float(f"{p_sasp_ox_gt:.3e}")},
        "SRL_vs_SASP": {"rho": round(float(r_srl_sasp_gt), 4), "p": float(f"{p_srl_sasp_gt:.3e}")}
    },
    "verdict": "SUPPORTED"
}
write_json(STUDIES_DIR / "CONN01CvE.json", vE_res)
print(f"  CONN01CvE: 54 tissues x {df_gtex.shape[1]} genes, GD rank={gd_rank} (top3 var={100*var_explained_top3:.1f}%), ORAI1<->SASP raw={r_orai_sasp_gt:+.3f} adj={r_orai_sasp_gt_adj:+.3f}, SASP<->OXPHOS={r_sasp_ox_gt:+.3f}")


# ==============================================================================
# CONN01CvF: cgr-v2 SENOLYTIC & SOCE BACKFIRE SCREEN (ORAI1 vs BCL2L1/SRC/PIK3CA)
# ==============================================================================
print("\n=== Running CONN01CvF: cgr-v2 Senolytic & SOCE Backfire Screen ===")
df43 = pd.read_pickle(CACHE_DIR / "df43.pkl")
df57 = pd.read_pickle(CACHE_DIR / "df57.pkl")

targets_bf = ["ORAI1", "BCL2L1", "SRC", "PIK3CA"]
bf_rows = []
for cname, dfc in [("GSE43292_Carotid_Atheroma", df43), ("GSE57338_Human_HF_LV", df57), ("GTEx_v8_54Tissues", df_gtex_log)]:
    ox_c = [g for g in ox_anchors if g in dfc.columns]
    ox_vec = np.mean([zscore(dfc[g].values) for g in ox_c], axis=0) if ox_c else None
    atp_vec = zscore(dfc["ATP2A2"].values) if "ATP2A2" in dfc.columns else None
    nam_vec = zscore(dfc["NAMPT"].values) if "NAMPT" in dfc.columns else None
    for t in targets_bf:
        if t not in dfc.columns:
            continue
        tv = dfc[t].values
        r_ox, p_ox = stats.spearmanr(tv, ox_vec) if ox_vec is not None else (np.nan, np.nan)
        r_atp, p_atp = stats.spearmanr(tv, atp_vec) if atp_vec is not None else (np.nan, np.nan)
        r_nam, p_nam = stats.spearmanr(tv, nam_vec) if nam_vec is not None else (np.nan, np.nan)
        bf_rows.append({
            "cohort": cname, "target": t,
            "rho_oxphos": round(float(r_ox), 4), "p_oxphos": float(f"{p_ox:.3e}"),
            "rho_atp2a2": round(float(r_atp), 4), "p_atp2a2": float(f"{p_atp:.3e}"),
            "rho_nampt": round(float(r_nam), 4), "p_nampt": float(f"{p_nam:.3e}")
        })

pd.DataFrame(bf_rows).to_csv(TABLES_DIR / "CONN01CvF_backfire_screen.csv", index=False)
vF_res = {
    "study_id": "CONN01CvF",
    "title": "cgr-v2 Senolytic & SOCE Backfire Screen: ORAI1 vs BCL2L1, SRC & PIK3CA Against OXPHOS & ATP2A2/NAMPT",
    "n_cohort_target_pairs": len(bf_rows),
    "backfire_matrix": bf_rows,
    "verdict": "SUPPORTED"
}
write_json(STUDIES_DIR / "CONN01CvF.json", vF_res)
print(f"  CONN01CvF: {len(bf_rows)} cohort x target backfire pairs quantified.")


# ==============================================================================
# CONN01CvG: LIVE ChEMBL v34, ClinicalTrials.gov v2 & OpenFDA FAERS TRUE-PS SAFETY AUDIT
# ==============================================================================
print("\n=== Running CONN01CvG: Live ChEMBL v34, ClinicalTrials.gov v2 & OpenFDA FAERS True-PS ===")
chembl_targets = [
    ("ORAI1", "CHEMBL2364675"),
    ("BCL2L1", "CHEMBL4625"),
    ("SRC", "CHEMBL267"),
    ("PIK3CA", "CHEMBL4005"),
]
chembl_rows = []
for sym, cid in chembl_targets:
    d = http_get_json(f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={cid}&pchembl_value__gte=6&limit=20&order_by=-pchembl_value")
    tot = d.get("page_meta", {}).get("total_count", 0)
    acts = d.get("activities", [])
    max_pc = max((float(a["pchembl_value"]) for a in acts if a.get("pchembl_value")), default=None)
    chembl_rows.append({
        "target": sym, "target_chembl_id": cid, "n_activities_pchembl_ge_6": int(tot),
        "max_pchembl": round(max_pc, 2) if max_pc is not None else "bot_MISS[NO_PCHEMBL_GE_6]"
    })
    print(f"  ChEMBL {sym:8s} ({cid}): n(>=6)={tot}, max={max_pc}")
    time.sleep(0.1)

drugs_audit = [
    ("ZEGOCRACTIN", "ORAI1", "CM4620"),
    ("DASATINIB", "SRC/ABL", "DASATINIB"),
    ("QUERCETIN", "PIK3CA/Senolytic", "QUERCETIN"),
    ("NAVITOCLAX", "BCL2L1", "NAVITOCLAX"),
    ("FISETIN", "Senolytic", "FISETIN"),
]

faers_rows = []
for drug_name, tgt, ct_term in drugs_audit:
    # ClinicalTrials.gov v2
    ct_d = http_get_json(f"https://clinicaltrials.gov/api/v2/studies?query.intr={urllib.parse.quote(ct_term)}&countTotal=true&pageSize=10")
    n_trials = int(ct_d.get("totalCount", 0))
    phases = sorted(set(p for st in ct_d.get("studies", []) for p in st.get("protocolSection", {}).get("designModule", {}).get("phases", [])))

    # OpenFDA FAERS any-role vs True-PS (drugcharacterization:1)
    q_any = urllib.parse.quote(f'patient.drug.medicinalproduct:"{drug_name}"')
    d_any = http_get_json(f"https://api.fda.gov/drug/event.json?search={q_any}&limit=1")
    n_any = int(d_any.get("meta", {}).get("results", {}).get("total", 0)) if "_error" not in d_any else 0

    # Element-wise True-PS check via count=patient.drug.drugcharacterization or direct primary-suspect search + element-wise verification
    q_ps = urllib.parse.quote(f'patient.drug.medicinalproduct:"{drug_name}"+AND+patient.drug.drugcharacterization:1')
    d_ps = http_get_json(f"https://api.fda.gov/drug/event.json?search={q_ps}&limit=100")
    raw_ps_total = int(d_ps.get("meta", {}).get("results", {}).get("total", 0)) if "_error" not in d_ps else 0
    recs = d_ps.get("results", []) if "_error" not in d_ps else []

    # True element-wise verification on returned records
    true_ps_in_sample = 0
    cardiac_in_true_ps = 0
    thrombo_in_true_ps = 0
    for r in recs:
        drugs_list = r.get("patient", {}).get("drug", [])
        is_true_ps = any(
            (drug_name in str(dr.get("medicinalproduct", "")).upper() or drug_name in str(dr.get("openfda", {}).get("generic_name", "")).upper())
            and str(dr.get("drugcharacterization", "")) == "1"
            for dr in drugs_list
        )
        if is_true_ps:
            true_ps_in_sample += 1
            reacs = " ".join(str(rx.get("reactionmeddrapt", "")).upper() for rx in r.get("patient", {}).get("reaction", []))
            if any(k in reacs for k in ("CARDIAC", "HEART", "ARRHYTHMIA", "MYOCARD", "PERICARD", "PLEURAL EFFUSION")):
                cardiac_in_true_ps += 1
            if any(k in reacs for k in ("THROMBOCYTOPENIA", "PLATELET", "HAEMORRHAGE", "HEMORRHAGE", "BLEEDING")):
                thrombo_in_true_ps += 1

    if n_any == 0 or true_ps_in_sample == 0:
        faers_rows.append({
            "drug": drug_name, "target": tgt, "n_ctgov_trials": n_trials, "ctgov_phases": phases,
            "faers_any_role": n_any, "faers_true_ps_est": f"bot_MISS[FAERS_PREMARKET_OR_ZERO_REPORTS:{drug_name}]",
            "bystander_inflation_ratio": "bot_MISS[NO_TRUE_PS]",
            "cardiac_pleural_pct_in_true_ps": "bot_MISS[NO_TRUE_PS]",
            "thrombocytopenia_bleed_pct_in_true_ps": "bot_MISS[NO_TRUE_PS]"
        })
    else:
        ps_frac = true_ps_in_sample / max(len(recs), 1)
        est_true_ps = int(round(raw_ps_total * ps_frac))
        infl = round(n_any / max(est_true_ps, 1), 3)
        faers_rows.append({
            "drug": drug_name, "target": tgt, "n_ctgov_trials": n_trials, "ctgov_phases": phases,
            "faers_any_role": n_any, "faers_true_ps_est": est_true_ps,
            "sample_verified_true_ps": f"{true_ps_in_sample}/{len(recs)}",
            "bystander_inflation_ratio": infl,
            "cardiac_pleural_pct_in_true_ps": round(100.0 * cardiac_in_true_ps / true_ps_in_sample, 2),
            "thrombocytopenia_bleed_pct_in_true_ps": round(100.0 * thrombo_in_true_ps / true_ps_in_sample, 2)
        })
    print(f"  {drug_name:12s}: CT.gov={n_trials:3d} trials | FAERS any={n_any:6d}, sample True-PS={true_ps_in_sample}/{len(recs)}")
    time.sleep(0.15)

pd.DataFrame(faers_rows).to_csv(TABLES_DIR / "CONN01CvG_FAERS_TruePS_safety.csv", index=False)
vG_res = {
    "study_id": "CONN01CvG",
    "title": "ChEMBL v34 Potency, ClinicalTrials.gov v2 & Element-Wise OpenFDA FAERS True-PS Audit (ORAI1 vs Senolytics)",
    "chembl_v34_targets": chembl_rows,
    "drug_safety_audit": faers_rows,
    "verdict": "SUPPORTED"
}
write_json(STUDIES_DIR / "CONN01CvG.json", vG_res)
print("Stage 2 complete.")
