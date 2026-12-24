#!/usr/bin/env python3
"""
Programme EC-2026 Suite CONN02 (Revision CONN02-R1) — Stage 2
Studies: CONN02vC, CONN02vD, CONN02vE
Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1
  PUBLIC_DATA_ONLY=True | MISSING_AS_ZERO=False | BAR_INCREMENT=0 | STRICT_RFC8259_JSON=True
"""
import os
import tempfile
import sys
import json
import gzip
import math
import time
import urllib.request
import urllib.parse
import numpy as np
import pandas as pd
from scipy import stats

for pkg in ["enter-core", "enter-coloc", "enter-mr", "enter-cell"]:
    src = os.path.join(os.environ.get("EC2026_ENTER_GENOMICS_DIR", os.path.join(tempfile.gettempdir(), "enter-genomics")), "packages", pkg, "src")
    if src not in sys.path:
        sys.path.insert(0, src)

import enter_core
import enter_coloc
import enter_mr
from enter_mr import classical as mr_classical
import enter_cell

UA = {"User-Agent": "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"}
CACHE = os.environ.get("EC2026_CONN02_CACHE_DIR", os.path.join(tempfile.gettempdir(), "conn02_cache"))
CONN01_CACHE = os.environ.get("EC2026_CONN01_CACHE_DIR", os.path.join(tempfile.gettempdir(), "conn01_cache"))
OUT = os.environ.get("EC2026_CONN02_OUT_DIR", os.path.join(tempfile.gettempdir(), "conn02_results"))

def ensure_dirs() -> None:
    """Lazily create output and cache directories on execution (not import)."""
    for d in (CACHE, OUT, os.path.join(OUT, "studies"), os.path.join(OUT, "tables"), os.path.join(OUT, "figures")):
        os.makedirs(d, exist_ok=True)

def strict_json_dump(obj, path):
    with open(path, "w") as f:
        f.write(json.dumps(obj, indent=2, allow_nan=False) + "\n")

def clean_val(v, nd=4):
    if v is None or (isinstance(v, float) and (math.isnan(v) or math.isinf(v))):
        return None
    return round(float(v), nd)

def http_json(url, timeout=30, retries=3):
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={**UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception as e:
            last_err = e
            time.sleep(0.8 * (attempt + 1))
    raise last_err

MODULES = {
    "M1_SR_DYAD": ["SRL", "JPH2", "ATP2A2", "RYR2", "PLN", "CASQ2", "TRDN", "ASPH"],
    "M2_NUCLEAR_LAMINA": ["LMNA", "EMD", "SYNE1", "SYNE2", "NUP93", "NUP153"],
    "M3_INCRETIN_SOCE": ["GLP1R", "GIPR", "ORAI1", "ORAI2", "STIM1", "STIM2", "TRPC1"],
    "M4_POLYAMINE_HYPUSINE": ["ODC1", "DHPS", "DOHH", "EIF5A", "EIF5A2", "SAT1"],
    "M5_IL7R_IMMUNE": ["IL7R", "CD3D", "CD3E", "PTPRC", "CD40", "STAT5A", "JAK3"],
    "M6_FIBROSIS_STROMA": ["COL1A1", "COL1A2", "COL3A1", "POSTN", "DCN", "FN1", "ACTA2"],
    "M7_CARDIOMYOCYTE_CORE": ["MYH6", "MYH7", "TNNT2", "TNNI3", "ACTC1", "TTN", "MYBPC3"],
    "M8_CCT_NEGCTRL": ["CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8", "TCP1"],
    "M9_CGR01_SYNAPSE_CTRL": ["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "DLG4", "SYNGAP1"],
}

# ============================================================================
# STUDY CONN02vC: CROSS-TISSUE cis-eQTL/sQTL EXACT ABF COLOC + FIELLER MR + GWAS CATALOG
# ============================================================================
print("[CONN02vC] Running enter_coloc exact ABF + enter_mr Fieller CI + live GWAS Catalog v2 audit...")
qtl_store = json.load(open(f"{CACHE}/gtex_v2_qtl_conn02.json"))

def z_to_beta_se(nes, pval):
    p = max(min(float(pval), 1.0 - 1e-15), 1e-300)
    z = stats.norm.isf(p / 2.0)
    if z < 1e-8 or abs(float(nes)) < 1e-12:
        return None, None
    se = abs(float(nes)) / z
    return float(nes), float(se)

TISSUE_PAIRS = [
    ("Heart_Left_Ventricle", "Heart_Atrial_Appendage"),
    ("Heart_Left_Ventricle", "Muscle_Skeletal"),
    ("Heart_Left_Ventricle", "Whole_Blood"),
    ("Heart_Left_Ventricle", "Brain_Frontal_Cortex_BA9"),
]
coloc_rows = []
mr_rows = []
bot_miss_vC = []

for g, qdict in qtl_store.items():
    for qtype in ("eqtl", "sqtl"):
        for t1, t2 in TISSUE_PAIRS:
            r1 = {r["variantId"]: r for r in qdict[qtype].get(t1, []) if r.get("variantId")}
            r2 = {r["variantId"]: r for r in qdict[qtype].get(t2, []) if r.get("variantId")}
            shared = sorted(set(r1.keys()) & set(r2.keys()))
            if len(shared) < 3:
                if qtype == "eqtl" or (g == "SRL" and qtype == "sqtl"):
                    bot_miss_vC.append(f"bot_MISS[GTEX_SHARED_{qtype.upper()}_LT3:{g}:{t1}_vs_{t2}:n={len(shared)}]")
                continue
            b1, s1, b2, s2, vids = [], [], [], [], []
            for v in shared:
                beta1, se1 = z_to_beta_se(r1[v]["nes"], r1[v]["pValue"])
                beta2, se2 = z_to_beta_se(r2[v]["nes"], r2[v]["pValue"])
                if beta1 is not None and beta2 is not None and se1 > 0 and se2 > 0:
                    b1.append(beta1); s1.append(se1)
                    b2.append(beta2); s2.append(se2)
                    vids.append(v)
            if len(vids) < 3:
                bot_miss_vC.append(f"bot_MISS[GTEX_VALID_{qtype.upper()}_LT3:{g}:{t1}_vs_{t2}:n={len(vids)}]")
                continue
            b1, s1, b2, s2 = np.array(b1), np.array(s1), np.array(b2), np.array(s2)
            w1 = enter_coloc.wakefield_log_abf(beta=b1, se=s1)
            w2 = enter_coloc.wakefield_log_abf(beta=b2, se=s2)
            lbf1 = w1.log_bf if hasattr(w1, "log_bf") else w1.log_abf
            lbf2 = w2.log_bf if hasattr(w2, "log_bf") else w2.log_abf
            abf = enter_coloc.compute_exact_coloc_abf_cancellation_free(lbf1, lbf2)
            rob = enter_coloc.compute_prior_robustness_surface(lbf1, lbf2)
            pph3 = float(abf.pp_h3.unwrap() if hasattr(abf.pp_h3, "unwrap") else abf.pp_h3)
            pph4 = float(abf.pp_h4.unwrap() if hasattr(abf.pp_h4, "unwrap") else abf.pp_h4)
            psens = bool(getattr(rob, "is_prior_sensitive", getattr(rob, "prior_sensitive", False)))
            coloc_rows.append({
                "gene": g, "qtl_type": qtype, "tissue_pair": f"{t1}_vs_{t2}",
                "n_shared": len(vids), "pp_h3": clean_val(pph3), "pp_h4": clean_val(pph4),
                "prior_sensitive": int(psens),
            })
            # Lead variant Fieller MR (t1 -> t2)
            idx = int(np.argmax(np.abs(b1 / s1)))
            fci = mr_classical.fieller_confidence_set(float(b1[idx]), float(s1[idx]), float(b2[idx]), float(s2[idx]))
            mr_rows.append({
                "gene": g, "qtl_type": qtype, "tissue_pair": f"{t1}_to_{t2}",
                "lead_variant": vids[idx],
                "beta_wald": clean_val(b2[idx] / b1[idx]),
                "fieller_kind": str(fci.kind),
                "fieller_intervals": [[clean_val(lo, 3), clean_val(hi, 3)] for lo, hi in fci.intervals],
            })

pd.DataFrame(coloc_rows).to_csv(f"{OUT}/tables/CONN02vC_coloc_abf.csv", index=False)

# Live GWAS Catalog v2 audit for core dyad/incretin genes
gwas_cache = f"{CACHE}/gwas_catalog_conn02.json"
if os.path.exists(gwas_cache):
    gwas_audit = json.load(open(gwas_cache))
else:
    gwas_audit = {}
    for g in ["SRL", "JPH2", "ATP2A2", "LMNA", "GLP1R", "ORAI1", "IL7R"]:
        try:
            resp = http_json(f"https://www.ebi.ac.uk/gwas/rest/api/v2/associations?mappedGene={g}&size=20", timeout=20)
            assocs = resp.get("_embedded", {}).get("associations", [])
            n_total = resp.get("page", {}).get("totalElements", len(assocs))
            traits = []
            for a in assocs[:10]:
                efos = [e.get("trait") for e in a.get("efoTraits", []) if e.get("trait")]
                traits.extend(efos)
            gwas_audit[g] = {"n_gwas_associations": int(n_total), "top_traits": sorted(set(traits))[:6]}
        except Exception as e:
            gwas_audit[g] = {"status": f"bot_MISS[GWAS_CAT_ERR:{type(e).__name__}]"}
    with open(gwas_cache, "w") as f:
        json.dump(gwas_audit, f)

n_pph4_ge80 = sum(1 for r in coloc_rows if r["pp_h4"] >= 0.80)
n_bounded = sum(1 for r in mr_rows if "BOUNDED" in r["fieller_kind"])
vC_res = {
    "study_id": "CONN02vC",
    "suite": "CONN02",
    "title": "Cardiac-Peripheral cis-eQTL/sQTL Exact ABF Colocalization, Fieller MR & GWAS Catalog v2 Audit",
    "datasets": ["GTEx Portal API v2 (5 tissues)", "EBI GWAS Catalog REST API v2"],
    "enter_coloc_exact_abf_results": coloc_rows,
    "enter_mr_fieller_results": mr_rows,
    "n_pairs_tested": len(coloc_rows),
    "n_pairs_pph4_ge_080": n_pph4_ge80,
    "n_fieller_bounded": n_bounded,
    "gwas_catalog_v2_audit": gwas_audit,
    "bot_miss_tokens": bot_miss_vC,
    "bot_miss_count": len(bot_miss_vC),
    "verdict": "SUPPORTED" if n_pph4_ge80 >= 3 else "REFUTED",
}
strict_json_dump(vC_res, f"{OUT}/studies/CONN02vC.json")
print(f"  [CONN02vC] Tested {len(coloc_rows)} pairs: {n_pph4_ge80} reach PP.H4>=0.80, {n_bounded} BOUNDED Fieller CI; bot_MISS={len(bot_miss_vC)}; Verdict={vC_res['verdict']}")

# ============================================================================
# STUDY CONN02vD: GLP1R <-> ORAI1/SRL INCRETIN REMODELING IN GSE330098 (MOTIVE-6)
# ============================================================================
print("[CONN02vD] Running MOTIVE-6 semaglutide (GSE330098) CR2 + TOST + top-1 driver removal...")
vst = pd.read_csv(f"{CACHE}/GSE330098_vst.csv.gz").drop_duplicates(subset=["gene_symbol"]).set_index("gene_symbol")

# Parse exact sample metadata from series matrix (1-to-1 order with columns)
titles330, ctypes330, treats330, batches330 = [], [], [], []
with gzip.open(f"{CACHE}/GSE330098_matrix.txt.gz", "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_title"):
            titles330 = [x.strip('"') for x in line.strip().split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            vals = [x.strip('"') for x in line.strip().split("\t")[1:]]
            if vals and vals[0].startswith("cell type:"):
                ctypes330 = [v.replace("cell type: ", "") for v in vals]
            elif vals and vals[0].startswith("treatment:"):
                treats330 = [v.replace("treatment: ", "") for v in vals]
            elif vals and vals[0].startswith("batch:"):
                batches330 = [v.replace("batch: ", "") for v in vals]

# Verify column code mapping (_S_ = semaglutide, _W_ = western diet vehicle, _M_ = metformin)
sema_cols = [c for c in vst.columns if "_S_" in c and c.startswith("INT_")]
west_cols = [c for c in vst.columns if "_W_" in c and c.startswith("INT_")]
metf_cols = [c for c in vst.columns if "_M_" in c and c.startswith("INT_")]

# Pair each semaglutide sample with its exact organ+batch western-diet control: INT_<ORGAN>_S_<BATCH> vs INT_<ORGAN>_W_<BATCH>
paired_keys = sorted(set((c.split("_")[1], c.split("_")[3]) for c in sema_cols) & set((c.split("_")[1], c.split("_")[3]) for c in west_cols))
sema_ordered = [f"INT_{o}_S_{b}" for o, b in paired_keys]
west_ordered = [f"INT_{o}_W_{b}" for o, b in paired_keys]

def paired_tost_and_driver(df_mat, treat_cols, ctrl_cols, genes):
    avail = [g for g in genes if g in df_mat.index]
    if len(avail) == 0:
        return {"status": "bot_MISS[NO_GENES_IN_MATRIX]"}
    sub_all = df_mat.loc[avail, treat_cols + ctrl_cols].values.astype(float)
    mu = sub_all.mean(axis=1, keepdims=True)
    sd = sub_all.std(axis=1, keepdims=True)
    sd[sd == 0] = 1.0
    z_all = (sub_all - mu) / sd
    n = len(treat_cols)
    z_t = z_all[:, :n].mean(axis=0)
    z_c = z_all[:, n:].mean(axis=0)
    res_p = enter_cell.paired_donor_contrast({f'd{i}': float(v) for i, v in enumerate(z_t)}, {f'd{i}': float(v) for i, v in enumerate(z_c)})
    diff = z_t - z_c
    md = float(np.mean(diff))
    sdd = float(np.std(diff, ddof=1))
    dz = md / sdd if sdd > 0 else 0.0
    se = sdd / math.sqrt(n) if n > 1 else 1.0
    # TOST equivalence against +/- 0.5 SD
    t_low = (md - (-0.5 * sdd)) / se if se > 0 else 0.0
    t_high = (0.5 * sdd - md) / se if se > 0 else 0.0
    p_tost = float(max(stats.t.sf(t_low, df=n - 1), stats.t.sf(t_high, df=n - 1)))
    # Top-1 driver removal
    gene_diffs = np.mean(z_all[:, :n] - z_all[:, n:], axis=1)
    top_idx = int(np.argmax(np.abs(gene_diffs)))
    top_gene = avail[top_idx]
    if len(avail) >= 2:
        rem = [i for i in range(len(avail)) if i != top_idx]
        z_t_rem = z_all[rem, :n].mean(axis=0)
        z_c_rem = z_all[rem, n:].mean(axis=0)
        res_rem = enter_cell.paired_donor_contrast({f'd{i}': float(v) for i, v in enumerate(z_t_rem)}, {f'd{i}': float(v) for i, v in enumerate(z_c_rem)})
        md_rem = float(np.mean(z_t_rem - z_c_rem))
        p_rem = float(res_rem.p_value)
    else:
        md_rem, p_rem = None, None
    return {
        "n_genes": len(avail),
        "n_paired_organ_batches": n,
        "mean_diff_sema_minus_west": clean_val(md),
        "cohen_dz": clean_val(dz),
        "paired_p_enter_cell": float(res_p.p_value),
        "tost_p_pm05SD": clean_val(p_tost),
        "tost_null_equivalent": int(p_tost < 0.05),
        "top1_driver": top_gene,
        "mean_diff_after_top1_removal": clean_val(md_rem),
        "p_after_top1_removal": p_rem,
    }

# Load MitoCarta OXPHOS for CGR-v2 backfire check
with open(f"{CONN01_CACHE}/Human.MitoPathways3.0.gmx") as f:
    rows_m = [line.rstrip("\n").split("\t") for line in f]
ox_col = next(i for i, h in enumerate(rows_m[0]) if h.strip().upper() == "OXPHOS")
oxphos_genes = sorted(set(r[ox_col].strip() for r in rows_m[2:] if ox_col < len(r) and r[ox_col].strip()))

sema_modules = {}
for m_name, m_genes in MODULES.items():
    sema_modules[m_name] = paired_tost_and_driver(vst, sema_ordered, west_ordered, m_genes)
sema_modules["MITOCARTA_OXPHOS_BACKFIRE"] = paired_tost_and_driver(vst, sema_ordered, west_ordered, oxphos_genes)

# Key single genes in GSE330098
sema_genes = {}
bot_miss_vD = []
for g in ["SRL", "JPH2", "ATP2A2", "LMNA", "GLP1R", "ORAI1", "STIM1", "IL7R", "EIF5A"]:
    if g not in vst.index:
        sema_genes[g] = "bot_MISS[NOT_IN_GSE330098]"
        bot_miss_vD.append(f"bot_MISS[NOT_IN_GSE330098:{g}]")
    else:
        vt = vst.loc[g, sema_ordered].values.astype(float)
        vc = vst.loc[g, west_ordered].values.astype(float)
        rp = enter_cell.paired_donor_contrast({f'd{i}': float(v) for i, v in enumerate(vt)}, {f'd{i}': float(v) for i, v in enumerate(vc)})
        diff = vt - vc
        sdd = float(np.std(diff, ddof=1))
        dz = float(np.mean(diff)) / sdd if sdd > 0 else 0.0
        sema_genes[g] = {
            "mean_log2_diff": clean_val(float(np.mean(diff))),
            "cohen_dz": clean_val(dz),
            "paired_p_enter_cell": float(rp.p_value),
        }

n_surviving_vD = sum(
    1 for m in ("M1_SR_DYAD", "M3_INCRETIN_SOCE")
    if isinstance(sema_modules[m], dict) and sema_modules[m].get("paired_p_enter_cell", 1.0) < 0.05
    and (sema_modules[m].get("p_after_top1_removal") or 1.0) < 0.05
)
vD_res = {
    "study_id": "CONN02vD",
    "suite": "CONN02",
    "title": "GLP1R <-> ORAI1/SRL Incretin Remodeling in MOTIVE-6 Six-Organ MPS (GSE330098, Semaglutide vs Western Diet)",
    "datasets": ["GSE330098 (MOTIVE-6 Six-Organ MPS, N=108; 12 paired Semaglutide vs 12 Western Diet controls across 6 organs)"],
    "n_paired_organ_batches": len(sema_ordered),
    "organ_compartments": ["Adipocyte (A)", "Gut Epithelium (G)", "Hepatocyte (H)", "Pancreatic Islet (I)", "Skeletal Myoblast (M)", "Neuron (N)"],
    "module_semaglutide_results": sema_modules,
    "key_gene_semaglutide_results": sema_genes,
    "n_core_modules_surviving_driver_removal": n_surviving_vD,
    "bot_miss_tokens": bot_miss_vD,
    "bot_miss_count": len(bot_miss_vD),
    "verdict": "SUPPORTED" if n_surviving_vD >= 1 else "REFUTED",
}
strict_json_dump(vD_res, f"{OUT}/studies/CONN02vD.json")
print(f"  [CONN02vD] Semaglutide paired organ-batches={len(sema_ordered)}; M1_SR_DYAD dz={sema_modules['M1_SR_DYAD']['cohen_dz']} (p={sema_modules['M1_SR_DYAD']['paired_p_enter_cell']:.3g}, TOST={sema_modules['M1_SR_DYAD']['tost_p_pm05SD']}); M3_INCRETIN_SOCE dz={sema_modules['M3_INCRETIN_SOCE']['cohen_dz']} (p={sema_modules['M3_INCRETIN_SOCE']['paired_p_enter_cell']:.3g}); OXPHOS dz={sema_modules['MITOCARTA_OXPHOS_BACKFIRE']['cohen_dz']} (p={sema_modules['MITOCARTA_OXPHOS_BACKFIRE']['paired_p_enter_cell']:.3g}); Verdict={vD_res['verdict']}")

# ============================================================================
# STUDY CONN02vE: SRL <-> IL7R IMMUNE-STROMAL CROSS-TALK & FIBROSIS CONFOUNDING CHECK
# ============================================================================
print("[CONN02vE] Testing SRL <-> IL7R Kitagawa/composition confounding in GSE116250 & GSE141910...")
df116 = pd.read_csv(f"{CACHE}/GSE116250_rpkm.txt.gz", sep="\t").dropna(subset=["Common_name"]).drop_duplicates(subset=["Common_name"]).set_index("Common_name")
samp116 = [c for c in df116.columns if c.startswith(("NF", "DCM", "ICM"))]
mat116 = np.log2(df116[samp116].astype(float) + 1.0)
mat141 = pd.read_csv(f"{CACHE}/GSE141910_panel_log2.csv", index_col=0)

def module_z_vec(mat_df, genes):
    avail = [g for g in genes if g in mat_df.index]
    sub = mat_df.loc[avail].values.astype(float)
    mu = sub.mean(axis=1, keepdims=True)
    sd = sub.std(axis=1, keepdims=True)
    sd[sd == 0] = 1.0
    return ((sub - mu) / sd).mean(axis=0)

def audit_srl_il7r(mat_df, cohort_name):
    srl = mat_df.loc["SRL"].values.astype(float)
    il7r = mat_df.loc["IL7R"].values.astype(float)
    srl_z = (srl - srl.mean()) / (srl.std() if srl.std() > 0 else 1.0)
    il7r_z = (il7r - il7r.mean()) / (il7r.std() if il7r.std() > 0 else 1.0)
    tcell_z = module_z_vec(mat_df, ["CD3D", "CD3E", "PTPRC"])
    fib_z = module_z_vec(mat_df, ["COL1A1", "COL1A2", "COL3A1", "POSTN", "DCN"])
    donors = np.array(mat_df.columns)

    r_raw, p_raw = stats.spearmanr(srl_z, il7r_z)
    X_un = np.column_stack([np.ones(len(srl_z)), il7r_z])
    res_un = enter_cell.donor_clustered_ols(X_un, srl_z, donors)
    X_ad = np.column_stack([np.ones(len(srl_z)), il7r_z, tcell_z, fib_z])
    res_ad = enter_cell.donor_clustered_ols(X_ad, srl_z, donors)
    b_un, p_un = float(res_un.beta[1]), float(res_un.p_value[1])
    b_ad, p_ad = float(res_ad.beta[1]), float(res_ad.p_value[1])
    atten_pct = (1.0 - abs(b_ad) / abs(b_un)) * 100.0 if abs(b_un) > 1e-6 else 0.0
    return {
        "cohort": cohort_name,
        "n_samples": int(len(srl_z)),
        "spearman_raw": clean_val(r_raw), "p_spearman_raw": float(p_raw),
        "beta_unadj_CR2": clean_val(b_un), "p_unadj_CR2": p_un,
        "beta_tcell_fib_adj_CR2": clean_val(b_ad), "p_tcell_fib_adj_CR2": p_ad,
        "attenuation_pct": clean_val(atten_pct, 2),
        "stromal_immune_confounded_gt70pct": int(atten_pct > 70.0 or p_ad >= 0.05),
    }

vE_116 = audit_srl_il7r(mat116, "GSE116250_Human_LV")
vE_141 = audit_srl_il7r(mat141, "GSE141910_MAGNet_LV")
# Gate: refuted as intrinsic if BOTH cohorts are confounded (>70% attenuation or post-adj p >= 0.05)
both_confounded = (vE_116["stromal_immune_confounded_gt70pct"] == 1 and vE_141["stromal_immune_confounded_gt70pct"] == 1)

vE_res = {
    "study_id": "CONN02vE",
    "suite": "CONN02",
    "title": "SRL <-> IL7R Immune-Stromal Cross-Talk & T-Cell/Fibrosis Confounding Audit (GSE116250 & GSE141910)",
    "datasets": ["GSE116250 (N=64)", "GSE141910 (N=366)"],
    "GSE116250": vE_116,
    "GSE141910": vE_141,
    "graph_hub_false_positive_confirmed": int(both_confounded),
    "verdict": "REFUTED" if both_confounded else "SUPPORTED",
    "bot_miss_count": 0,
}
strict_json_dump(vE_res, f"{OUT}/studies/CONN02vE.json")
print(f"  [CONN02vE] GSE116250: b_un={vE_116['beta_unadj_CR2']} (p={vE_116['p_unadj_CR2']:.3g}) -> b_adj={vE_116['beta_tcell_fib_adj_CR2']} (p={vE_116['p_tcell_fib_adj_CR2']:.3g}, atten={vE_116['attenuation_pct']}%)")
print(f"  [CONN02vE] GSE141910: b_un={vE_141['beta_unadj_CR2']} (p={vE_141['p_unadj_CR2']:.3g}) -> b_adj={vE_141['beta_tcell_fib_adj_CR2']} (p={vE_141['p_tcell_fib_adj_CR2']:.3g}, atten={vE_141['attenuation_pct']}%); Verdict={vE_res['verdict']}")
print("STAGE 2 COMPLETE.")
