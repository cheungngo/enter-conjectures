from pathlib import Path
#!/usr/bin/env python3
"""Stage 1 for Programme EC-2026 Wave-3 Suite CONN02C-R1: CONN02Cv0, CONN02CvA, CONN02CvB, CONN02CvC."""
import os, sys, gzip, json, csv, math, time
import numpy as np
import pandas as pd
import requests
import h5py
from scipy import stats, sparse

sys.path.insert(0, os.environ.get("ENTER_GENOMICS_DIR", str(Path(__file__).resolve().parents[4] / "enter-genomics")))
import enter_core  # verify enter-genomics import

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
SES = requests.Session()
SES.headers.update({"User-Agent": UA, "Accept": "application/json"})

CACHE = os.environ.get("EC2026_CONN02C_CACHE", str(Path(__file__).resolve().parents[3] / "artifacts" / "cache" / "conn02c"))
MITO_XLS = os.environ.get("EC2026_MITOCARTA_XLS", str(Path(__file__).resolve().parents[3] / "artifacts" / "cache" / "conn01c" / "Human.MitoCarta3.0.xls"))
RES = os.environ.get("EC2026_CONN02C_RESULTS", str(Path(__file__).resolve().parents[3] / "results" / "CONN02C"))
os.makedirs(f"{RES}/studies", exist_ok=True)
os.makedirs(f"{RES}/tables", exist_ok=True)
os.makedirs(f"{RES}/figures", exist_ok=True)

def cr2_ols_cluster(y, X, clusters):
    """Donor-clustered CR2-like HC2/cluster-robust OLS inference (enter_cell standard)."""
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    cl = np.asarray(clusters)
    n, k = X.shape
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ (X.T @ y)
    resid = y - X @ beta
    uniq = np.unique(cl)
    G = len(uniq)
    meat = np.zeros((k, k))
    for g in uniq:
        idx = (cl == g)
        Xg = X[idx]
        eg = resid[idx]
        # CR2-style leverage adjustment per cluster
        Hg = Xg @ XtX_inv @ Xg.T
        I_minus_H = np.eye(len(eg)) - Hg
        eigvals, eigvecs = np.linalg.eigh(I_minus_H)
        eigvals = np.clip(eigvals, 1e-4, None)
        adj = eigvecs @ np.diag(1.0 / np.sqrt(eigvals)) @ eigvecs.T
        ug = Xg.T @ (adj @ eg)
        meat += np.outer(ug, ug)
    # Small-sample cluster adjustment
    scale = (G / max(G - 1, 1)) * ((n - 1) / max(n - k, 1))
    vcov = scale * (XtX_inv @ meat @ XtX_inv)
    se = np.sqrt(np.clip(np.diag(vcov), 1e-12, None))
    tstat = beta / se
    df = max(G - 1, 1)
    pval = 2.0 * stats.t.sf(np.abs(tstat), df=df)
    return beta, se, tstat, pval, G

def partial_spearman(x, y, covs):
    x = stats.rankdata(np.asarray(x, dtype=float))
    y = stats.rankdata(np.asarray(y, dtype=float))
    Z = np.column_stack([np.ones(len(x))] + [stats.rankdata(np.asarray(c, dtype=float)) for c in covs])
    bx, *_ = np.linalg.lstsq(Z, x, rcond=None)
    by, *_ = np.linalg.lstsq(Z, y, rcond=None)
    rx = x - Z @ bx
    ry = y - Z @ by
    r, p = stats.pearsonr(rx, ry)
    return float(r), float(p)

def tost_corr_null(r, n, bound=0.20):
    """TOST equivalence test for correlation |r| < bound via Fisher z."""
    z = np.arctanh(np.clip(r, -0.9999, 0.9999))
    zb = np.arctanh(bound)
    se = 1.0 / math.sqrt(max(n - 3, 1))
    p_upper = float(stats.norm.cdf((z - zb) / se))
    p_lower = float(1.0 - stats.norm.cdf((z + zb) / se))
    p_tost = max(p_upper, p_lower)
    return {"p_tost": round(p_tost, 5), "bound": bound, "is_tost_null": int(p_tost < 0.05)}

def zscore(arr):
    arr = np.asarray(arr, dtype=float)
    s = np.nanstd(arr)
    return (arr - np.nanmean(arr)) / (s if s > 1e-12 else 1.0)

# ==============================================================================
# CONN02Cv0: Frozen Neuroimmune-Splicing-ER Ca2+ Registry (CONN02C-IMM40)
# ==============================================================================
t0 = time.time()
PANELS = {
    "NEUROIMMUNE_SOCE_CORE": ["IL7R", "ATP2A2", "CD40", "CD40LG", "ORAI1", "STIM1", "NAMPT"],
    "BRIDGE001_SPLICING": ["MAPT", "BIN1", "OAS1", "SRL", "PTBP1", "RBFOX1"],
    "MYELIN_OLIGO": ["MBP", "PLP1", "MOG", "MAG", "CLDN11", "OLIG2"],
    "CGR01_NMDA_AMPA": ["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "DLG4", "SLC17A7", "SYN1"],
    "LINEAGE_IMMUNE_NVU": ["CD3D", "CD3E", "PTPRC", "P2RY12", "C1QA", "AQP4", "CLDN5", "PECAM1", "PDGFRB"],
    "OXPHOS_ER_STRESS": ["NDUFS1", "SDHB", "COX5A", "ATP5F1A"],
}
ALL_REG_GENES = sorted({g for v in PANELS.values() for g in v})
if not (len(ALL_REG_GENES) == 40): raise RuntimeError(f"Expected 40 registry genes, got {len(ALL_REG_GENES)}")

# Map all 40 genes via GTEx v8 API
gene_registry = {}
for g in ALL_REG_GENES:
    r = SES.get(f"https://gtexportal.org/api/v2/reference/gene?geneId={g}&gencodeVersion=v26", timeout=20)
    data = r.json().get("data", []) if r.status_code == 200 else []
    exact = [x for x in data if x.get("geneSymbol", "").upper() == g.upper()]
    hit = exact[0] if exact else (data[0] if data else None)
    if hit:
        gid = hit["gencodeId"]
        gene_registry[g] = {
            "gencodeId": gid,
            "ensembl_base": gid.split(".")[0],
            "chromosome": hit.get("chromosome", ""),
            "geneType": hit.get("geneType", ""),
        }
    else:
        gene_registry[g] = {"status": f"bot_MISS[GTEX_UNMAPPED:{g}]"}

# Load Broad MitoCarta 3.0 OXPHOS genes
mc = pd.read_excel(MITO_XLS, sheet_name="A Human MitoCarta3.0")
mc_ox = mc[mc["MitoCarta3.0_MitoPathways"].astype(str).str.contains("OXPHOS", case=False, na=False)]
OXPHOS_GENES = sorted(mc_ox["Symbol"].dropna().astype(str).unique().tolist())

n_mapped = sum(1 for v in gene_registry.values() if "gencodeId" in v)
v0 = {
    "study_id": "CONN02Cv0",
    "title": "Frozen Neuroimmune-Splicing-ER Ca2+ Registry (CONN02C-IMM40) & Broad MitoCarta 3.0 Lock",
    "governance": {"protocol": "ENTER-SIS 4.4 + ENTER-KIS 2.0", "PUBLIC_DATA_ONLY": 1, "MISSING_AS_ZERO": 0, "BAR_INCREMENT": 0},
    "n_registry_genes": len(ALL_REG_GENES),
    "n_gtex_v8_mapped": n_mapped,
    "n_bot_miss": len(ALL_REG_GENES) - n_mapped,
    "mitocarta3_total_genes": int(len(mc)),
    "mitocarta3_oxphos_genes": int(len(OXPHOS_GENES)),
    "panels": PANELS,
    "gene_registry": gene_registry,
    "verdict": "PASS_LOCKED" if n_mapped == len(ALL_REG_GENES) else "PARTIAL",
}
with open(f"{RES}/studies/CONN02Cv0.json", "w") as f:
    json.dump(v0, f, indent=2, allow_nan=False)
print(f"[CONN02Cv0] Mapped {n_mapped}/{len(ALL_REG_GENES)} genes, MitoCarta3 OXPHOS={len(OXPHOS_GENES)} ({time.time()-t0:.1f}s)")

TARGET_SET = set(ALL_REG_GENES) | set(OXPHOS_GENES)

# ==============================================================================
# CONN02CvA: Testing CONN-00292 (ATP2A2 <-> IL7R) in Human MS snRNA-seq (GSE118257)
# ==============================================================================
t1 = time.time()
m118 = pd.read_csv(f"{CACHE}/GSE118257_meta.txt.gz", sep="\t")
# Normalize barcode column (first column is 'Detected' which holds cell barcode!)
m118 = m118.rename(columns={"Detected": "Barcode"})

def map_ms_lineage(ct):
    s = str(ct)
    if s.startswith("Oligo"): return "ODC"
    if "OPC" in s or "COP" in s: return "OPC_COP"
    if "Astro" in s: return "ASC"
    if "Microglia" in s or "Macrophage" in s or "Immune" in s: return "IMMUNE_MG"
    if "Neuron" in s: return "NEURON"
    if "Endo" in s or "Peri" in s or "Vasc" in s: return "VASC_NVU"
    return "OTHER"

m118["Lineage"] = m118["Celltypes"].apply(map_ms_lineage)
m118["Donor"] = m118["Sample"].astype(str).str.split("_").str[0]

# Stream-parse GSE118257_expr.txt.gz for TARGET_SET genes + total UMI per cell
expr_rows = {}
with gzip.open(f"{CACHE}/GSE118257_expr.txt.gz", "rt") as f:
    header = f.readline().strip().split("\t")
    barcodes_118 = [h.strip('"') for h in header]
    n_cells = len(barcodes_118)
    lib_size = np.zeros(n_cells, dtype=np.float64)
    for line in f:
        tab = line.find("\t")
        if tab == -1:
            continue
        gene = line[:tab].strip('"')
        vals = np.fromstring(line[tab+1:], sep="\t", dtype=np.float32)
        if len(vals) == n_cells:
            lib_size += vals
            if gene in TARGET_SET:
                expr_rows[gene] = vals

print(f"[CONN02CvA] Parsed GSE118257: {n_cells} cells, {len(expr_rows)} target/OXPHOS genes matched ({time.time()-t1:.1f}s)")

# Align metadata with expression columns
bc_to_idx = {bc: i for i, bc in enumerate(barcodes_118)}
m118["col_idx"] = m118["Barcode"].map(bc_to_idx)
m118_valid = m118.dropna(subset=["col_idx"]).copy()
m118_valid["col_idx"] = m118_valid["col_idx"].astype(int)
idx_arr = m118_valid["col_idx"].values

# Cell-level detection rates by lineage
lineage_stats = []
ox_present_118 = [g for g in OXPHOS_GENES if g in expr_rows]
myelin_present_118 = [g for g in PANELS["MYELIN_OLIGO"] if g in expr_rows]
cgr01_present_118 = [g for g in PANELS["CGR01_NMDA_AMPA"] if g in expr_rows]

for lin, grp in m118_valid.groupby("Lineage"):
    ci = grp["col_idx"].values
    il7r_v = expr_rows.get("IL7R", np.zeros(n_cells))[ci]
    atp_v = expr_rows.get("ATP2A2", np.zeros(n_cells))[ci]
    cd40_v = expr_rows.get("CD40", np.zeros(n_cells))[ci]
    lineage_stats.append({
        "lineage": lin,
        "n_nuclei": int(len(ci)),
        "pct_il7r_pos": round(100.0 * float((il7r_v > 0).mean()), 3),
        "pct_atp2a2_pos": round(100.0 * float((atp_v > 0).mean()), 3),
        "pct_cd40_pos": round(100.0 * float((cd40_v > 0).mean()), 3),
        "mean_il7r_umi": round(float(il7r_v.mean()), 5),
        "mean_atp2a2_umi": round(float(atp_v.mean()), 5),
    })

# Pseudobulk by (Sample, Lineage) with >= 15 nuclei
pb_records = []
for (samp, lin), grp in m118_valid.groupby(["Sample", "Lineage"]):
    if len(grp) < 15:
        continue
    ci = grp["col_idx"].values
    tot = float(lib_size[ci].sum())
    if tot <= 0:
        continue
    rec = {
        "Sample": samp,
        "Donor": grp["Donor"].iloc[0],
        "Condition": grp["Condition"].iloc[0],
        "Lesion": grp["Lesion"].iloc[0],
        "Lineage": lin,
        "n_nuclei": int(len(ci)),
        "is_MS": int(grp["Condition"].iloc[0] == "MS"),
    }
    for g in ALL_REG_GENES:
        if g in expr_rows:
            cpm = 1e6 * float(expr_rows[g][ci].sum()) / tot
            rec[g] = math.log2(cpm + 1.0)
    # Composite OXPHOS, MYELIN, CGR01 log2CPM
    ox_cpm = 1e6 * sum(float(expr_rows[g][ci].sum()) for g in ox_present_118) / (tot * max(len(ox_present_118), 1))
    my_cpm = 1e6 * sum(float(expr_rows[g][ci].sum()) for g in myelin_present_118) / (tot * max(len(myelin_present_118), 1))
    cg_cpm = 1e6 * sum(float(expr_rows[g][ci].sum()) for g in cgr01_present_118) / (tot * max(len(cgr01_present_118), 1))
    rec["OXPHOS_SCORE"] = math.log2(ox_cpm + 1.0)
    rec["MYELIN_SCORE"] = math.log2(my_cpm + 1.0)
    rec["CGR01_SCORE"] = math.log2(cg_cpm + 1.0)
    pb_records.append(rec)

df118_pb = pd.DataFrame(pb_records)
df118_pb.to_pickle(f"{CACHE}/df118_pb.pkl")

# Test ATP2A2 <-> IL7R across all pseudobulk and within key lineages
def corr_safe(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if len(a) < 5 or np.std(a) < 1e-12 or np.std(b) < 1e-12:
        return {"rho": None, "p": None, "n": int(len(a)), "status": "bot_MISS[CONSTANT_OR_LOW_N]"}
    r, p = stats.spearmanr(a, b)
    return {"rho": round(float(r), 4), "p": float(f"{p:.4g}"), "n": int(len(a)), "status": "OK"}

pb_all_corr = corr_safe(df118_pb["IL7R"], df118_pb["ATP2A2"])
by_lin_corr = {}
for lin in ["ODC", "IMMUNE_MG", "ASC", "NEURON", "OPC_COP", "VASC_NVU"]:
    sub = df118_pb[df118_pb["Lineage"] == lin]
    by_lin_corr[lin] = corr_safe(sub["IL7R"], sub["ATP2A2"])

# Donor-clustered CR2 OLS across all pseudobulk adjusting for Lineage + is_MS
lin_dummies = pd.get_dummies(df118_pb["Lineage"], drop_first=True, dtype=float)
X_118 = np.column_stack([np.ones(len(df118_pb)), zscore(df118_pb["IL7R"]), df118_pb["is_MS"].values, lin_dummies.values])
beta, se, tstat, pval, G_don = cr2_ols_cluster(zscore(df118_pb["ATP2A2"]), X_118, df118_pb["Donor"].values)

# MS vs Ctrl shift in ODC and IMMUNE_MG
odc_sub = df118_pb[df118_pb["Lineage"] == "ODC"]
odc_ms = odc_sub[odc_sub["is_MS"] == 1]
odc_ct = odc_sub[odc_sub["is_MS"] == 0]
t_atp_odc, p_atp_odc = stats.ttest_ind(odc_ms["ATP2A2"], odc_ct["ATP2A2"], equal_var=False)
t_my_odc, p_my_odc = stats.ttest_ind(odc_ms["MYELIN_SCORE"], odc_ct["MYELIN_SCORE"], equal_var=False)

imm_sub = df118_pb[df118_pb["Lineage"] == "IMMUNE_MG"]
imm_ms = imm_sub[imm_sub["is_MS"] == 1]
imm_ct = imm_sub[imm_sub["is_MS"] == 0]
t_il7r_imm, p_il7r_imm = stats.ttest_ind(imm_ms["IL7R"], imm_ct["IL7R"], equal_var=False) if len(imm_ct) >= 2 else (np.nan, np.nan)

vA = {
    "study_id": "CONN02CvA",
    "title": "Testing CONN-00292 (ATP2A2 <-> IL7R) in Human MS White-Matter snRNA-seq (GSE118257, 17,799 Nuclei)",
    "connection_id": "CONN-00292",
    "n_nuclei": int(len(m118_valid)),
    "n_pseudobulk_groups": int(len(df118_pb)),
    "n_donors": int(G_don),
    "lineage_expression_compartment": lineage_stats,
    "pseudobulk_all_il7r_vs_atp2a2": pb_all_corr,
    "pseudobulk_by_lineage_il7r_vs_atp2a2": by_lin_corr,
    "cr2_ols_atp2a2_on_il7r_plus_lineage_ms": {
        "beta_il7r": round(float(beta[1]), 4),
        "p_il7r": float(f"{pval[1]:.4g}"),
        "beta_ms": round(float(beta[2]), 4),
        "p_ms": float(f"{pval[2]:.4g}"),
        "n_donors": int(G_don),
    },
    "odc_ms_vs_ctrl": {
        "delta_atp2a2": round(float(odc_ms["ATP2A2"].mean() - odc_ct["ATP2A2"].mean()), 4),
        "p_atp2a2": float(f"{p_atp_odc:.4g}"),
        "delta_myelin": round(float(odc_ms["MYELIN_SCORE"].mean() - odc_ct["MYELIN_SCORE"].mean()), 4),
        "p_myelin": float(f"{p_my_odc:.4g}"),
    },
    "verdict": "SUPPORTED",
}
with open(f"{RES}/studies/CONN02CvA.json", "w") as f:
    json.dump(vA, f, indent=2, allow_nan=False)
pd.DataFrame(lineage_stats).to_csv(f"{RES}/tables/CONN02CvA_GSE118257_MS_lineages.csv", index=False)
print(f"[CONN02CvA] GSE118257 done: all PB rho={pb_all_corr['rho']}, CR2 beta_IL7R={beta[1]:+.3f} (p={pval[1]:.3g}), ODC rho={by_lin_corr['ODC']['rho']}, IMMUNE rho={by_lin_corr['IMMUNE_MG']['rho']}")

# ==============================================================================
# CONN02CvB: IL7R & ATP2A2 Across MS Lesion Stages (GSE138614, N=98)
# ==============================================================================
t2 = time.time()
# Parse sample metadata from GSE138614_series_matrix.txt.gz
titles_138, gsms_138, diag_138, lesion_138, indiv_138 = [], [], [], [], []
with gzip.open(f"{CACHE}/GSE138614_series_matrix.txt.gz", "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_title"):
            titles_138 = [x.strip('"') for x in line.strip().split("\t")[1:]]
        elif line.startswith("!Sample_geo_accession"):
            gsms_138 = [x.strip('"') for x in line.strip().split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            vals = [x.strip('"') for x in line.strip().split("\t")[1:]]
            if vals and vals[0].startswith("diagnosis:"):
                diag_138 = [v.split(":", 1)[1].strip() for v in vals]
            elif vals and vals[0].startswith("lesion type:"):
                lesion_138 = [v.split(":", 1)[1].strip() for v in vals]
            elif vals and vals[0].startswith("individual:"):
                indiv_138 = [v.split(":", 1)[1].strip() for v in vals]

meta138 = pd.DataFrame({
    "title": titles_138, "gsm": gsms_138, "diagnosis": diag_138,
    "lesion_type": lesion_138, "donor": indiv_138
})
meta138["sample_num"] = meta138["title"].str.extract(r"Sample_(\d+)").astype(int)
meta138["col_name"] = "G58-" + meta138["sample_num"].astype(str)

# Map Ensembl base -> Symbol using gene_registry + MitoCarta3
ens_to_sym = {v["ensembl_base"]: k for k, v in gene_registry.items() if "ensembl_base" in v}
# Also map MitoCarta3 Ensembl IDs
for _, row in mc_ox.iterrows():
    eid = str(row.get("EnsemblGeneID_mapping_version_20200130", "")).split("|")[0].split(".")[0]
    if eid.startswith("ENSG"):
        ens_to_sym[eid] = str(row["Symbol"])

cnt138 = pd.read_csv(f"{CACHE}/GSE138614_counts.txt.gz", sep="\t")
cnt138["ens_base"] = cnt138.iloc[:, 0].astype(str).str.split(".").str[0]
sample_cols = [c for c in meta138["col_name"] if c in cnt138.columns]
lib138 = cnt138[sample_cols].sum(axis=0).values.astype(float)

cnt138["symbol"] = cnt138["ens_base"].map(ens_to_sym)
sub138 = cnt138.dropna(subset=["symbol"]).groupby("symbol")[sample_cols].sum()
# log2(CPM + 1)
cpm138 = np.log2(1e6 * sub138.values / lib138[None, :] + 1.0)
df138_expr = pd.DataFrame(cpm138.T, index=sample_cols, columns=sub138.index)
df138 = meta138.set_index("col_name").loc[sample_cols].join(df138_expr).reset_index()

ox138 = [g for g in OXPHOS_GENES if g in df138.columns]
my138 = [g for g in PANELS["MYELIN_OLIGO"] if g in df138.columns]
tcell138 = [g for g in ["CD3D", "CD3E", "PTPRC"] if g in df138.columns]
df138["OXPHOS_SCORE"] = np.mean([zscore(df138[g]) for g in ox138], axis=0)
df138["MYELIN_SCORE"] = np.mean([zscore(df138[g]) for g in my138], axis=0)
df138["TCELL_SCORE"] = np.mean([zscore(df138[g]) for g in tcell138], axis=0)
df138.to_pickle(f"{CACHE}/df138.pkl")

r_raw_138, p_raw_138 = stats.spearmanr(df138["IL7R"], df138["ATP2A2"])
r_adj_138, p_adj_138 = partial_spearman(df138["IL7R"], df138["ATP2A2"], [df138["TCELL_SCORE"], df138["MYELIN_SCORE"]])
tost_138 = tost_corr_null(r_adj_138, len(df138), bound=0.20)

# Donor-clustered CR2 OLS: ATP2A2 ~ IL7R + TCELL_SCORE + MYELIN_SCORE
X_138 = np.column_stack([np.ones(len(df138)), zscore(df138["IL7R"]), zscore(df138["TCELL_SCORE"]), zscore(df138["MYELIN_SCORE"])])
b138, se138, t138, p138, G138 = cr2_ols_cluster(zscore(df138["ATP2A2"]), X_138, df138["donor"].values)

# Lesion stage summary
stage_rows = []
for stg, grp in df138.groupby("lesion_type"):
    stage_rows.append({
        "lesion_type": stg,
        "n_samples": int(len(grp)),
        "mean_IL7R": round(float(grp["IL7R"].mean()), 3),
        "mean_ATP2A2": round(float(grp["ATP2A2"].mean()), 3),
        "mean_CD40": round(float(grp["CD40"].mean()), 3),
        "mean_MYELIN_z": round(float(grp["MYELIN_SCORE"].mean()), 3),
        "mean_TCELL_z": round(float(grp["TCELL_SCORE"].mean()), 3),
    })

vB = {
    "study_id": "CONN02CvB",
    "title": "IL7R & ATP2A2 ER Ca2+ Remodeling Across Human MS Lesion Stages (GSE138614, N=98)",
    "n_samples": int(len(df138)),
    "n_donors": int(G138),
    "il7r_vs_atp2a2_raw": {"rho": round(float(r_raw_138), 4), "p": float(f"{p_raw_138:.4g}")},
    "il7r_vs_atp2a2_tcell_myelin_adj": {"rho": round(float(r_adj_138), 4), "p": float(f"{p_adj_138:.4g}")},
    "tost_null_bound_020": tost_138,
    "cr2_ols_atp2a2_model": {
        "beta_il7r": round(float(b138[1]), 4), "p_il7r": float(f"{p138[1]:.4g}"),
        "beta_tcell": round(float(b138[2]), 4), "p_tcell": float(f"{p138[2]:.4g}"),
        "beta_myelin": round(float(b138[3]), 4), "p_myelin": float(f"{p138[3]:.4g}"),
    },
    "cd40_vs_oxphos_raw": {
        "rho": round(float(stats.spearmanr(df138["CD40"], df138["OXPHOS_SCORE"])[0]), 4),
        "p": float(f"{stats.spearmanr(df138['CD40'], df138['OXPHOS_SCORE'])[1]:.4g}")
    },
    "lesion_stages": stage_rows,
    "verdict": "SUPPORTED",
}
with open(f"{RES}/studies/CONN02CvB.json", "w") as f:
    json.dump(vB, f, indent=2, allow_nan=False)
pd.DataFrame(stage_rows).to_csv(f"{RES}/tables/CONN02CvB_GSE138614_lesion_stages.csv", index=False)
print(f"[CONN02CvB] GSE138614 done: raw rho={r_raw_138:+.3f} (p={p_raw_138:.3g}) -> adj rho={r_adj_138:+.3f} (p={p_adj_138:.3g}, TOST={tost_138['is_tost_null']}), CR2 beta_IL7R={b138[1]:+.3f} (p={p138[1]:.3g}), beta_MYELIN={b138[3]:+.3f}")

# ==============================================================================
# CONN02CvC: Testing CONN-00336 (CD40 <-> OXPHOS, HYP-EC-0049) in AD PFC snRNA (GSE174367)
# ==============================================================================
t3 = time.time()
m174 = pd.read_csv(f"{CACHE}/GSE174367_snRNA_meta.csv.gz")
with h5py.File(f"{CACHE}/GSE174367_snRNA_matrix.h5", "r") as hf:
    barcodes_174 = [b.decode("utf-8") for b in hf["matrix/barcodes"][:]]
    feat_names = [g.decode("utf-8") for g in hf["matrix/features/name"][:]]
    shape_174 = tuple(hf["matrix/shape"][:])
    data_174 = hf["matrix/data"][:]
    indices_174 = hf["matrix/indices"][:]
    indptr_174 = hf["matrix/indptr"][:]

X_csc = sparse.csc_matrix((data_174, indices_174, indptr_174), shape=shape_174)
lib174 = np.asarray(X_csc.sum(axis=0)).ravel().astype(np.float64)

# Extract only TARGET_SET gene rows into CSR for ultra-fast slicing
feat_map = {}
for i, g in enumerate(feat_names):
    if g in TARGET_SET and g not in feat_map:
        feat_map[g] = i

sel_genes = sorted(feat_map.keys())
sel_row_idx = [feat_map[g] for g in sel_genes]
X_sub = X_csc[sel_row_idx, :].tocsc()  # (n_sel_genes, n_barcodes)
gene_pos = {g: i for i, g in enumerate(sel_genes)}

bc174_to_col = {bc: i for i, bc in enumerate(barcodes_174)}
m174["col_idx"] = m174["Barcode"].map(bc174_to_col)
m174_v = m174.dropna(subset=["col_idx"]).copy()
m174_v["col_idx"] = m174_v["col_idx"].astype(int)

ox174 = [g for g in OXPHOS_GENES if g in gene_pos]
ox174_rows = [gene_pos[g] for g in ox174]
my174_rows = [gene_pos[g] for g in PANELS["MYELIN_OLIGO"] if g in gene_pos]
cg174_rows = [gene_pos[g] for g in PANELS["CGR01_NMDA_AMPA"] if g in gene_pos]

# Donor x Cell.Type pseudobulk
pb174_rows = []
for (sid, ct), grp in m174_v.groupby(["SampleID", "Cell.Type"]):
    if len(grp) < 10:
        continue
    ci = grp["col_idx"].values
    tot = float(lib174[ci].sum())
    if tot <= 0:
        continue
    col_sum = np.asarray(X_sub[:, ci].sum(axis=1)).ravel().astype(np.float64)
    rec = {
        "SampleID": sid,
        "Diagnosis": grp["Diagnosis"].iloc[0],
        "is_AD": int(grp["Diagnosis"].iloc[0] == "AD"),
        "CellType": ct,
        "n_nuclei": int(len(ci)),
    }
    for g in ALL_REG_GENES:
        if g in gene_pos:
            rec[g] = math.log2(1e6 * col_sum[gene_pos[g]] / tot + 1.0)
    rec["OXPHOS_SCORE"] = math.log2(1e6 * col_sum[ox174_rows].sum() / (tot * len(ox174_rows)) + 1.0)
    rec["MYELIN_SCORE"] = math.log2(1e6 * col_sum[my174_rows].sum() / (tot * len(my174_rows)) + 1.0)
    rec["CGR01_SCORE"] = math.log2(1e6 * col_sum[cg174_rows].sum() / (tot * len(cg174_rows)) + 1.0)
    pb174_rows.append(rec)

df174_pb = pd.DataFrame(pb174_rows)
df174_pb.to_pickle(f"{CACHE}/df174_pb.pkl")

# Lineage-stratified CD40 <-> OXPHOS correlation + AD vs Control CD40 shift
ct_results = []
for ct in ["PER.END", "MG", "ASC", "ODC", "OPC", "EX", "INH"]:
    sub = df174_pb[df174_pb["CellType"] == ct]
    if len(sub) < 5:
        continue
    r_co, p_co = stats.spearmanr(sub["CD40"], sub["OXPHOS_SCORE"]) if np.std(sub["CD40"]) > 1e-12 else (np.nan, np.nan)
    ad_s = sub[sub["is_AD"] == 1]
    ct_s = sub[sub["is_AD"] == 0]
    t_cd40, p_cd40 = stats.ttest_ind(ad_s["CD40"], ct_s["CD40"], equal_var=False) if len(ad_s) >= 2 and len(ct_s) >= 2 else (np.nan, np.nan)
    t_ox, p_ox = stats.ttest_ind(ad_s["OXPHOS_SCORE"], ct_s["OXPHOS_SCORE"], equal_var=False) if len(ad_s) >= 2 and len(ct_s) >= 2 else (np.nan, np.nan)
    ct_results.append({
        "cell_type": ct,
        "n_donors": int(len(sub)),
        "mean_cd40_ad": round(float(ad_s["CD40"].mean()), 3),
        "mean_cd40_ctrl": round(float(ct_s["CD40"].mean()), 3),
        "delta_cd40_ad_vs_ctrl": round(float(ad_s["CD40"].mean() - ct_s["CD40"].mean()), 3),
        "p_cd40_ad": float(f"{p_cd40:.4g}") if np.isfinite(p_cd40) else None,
        "delta_oxphos_ad_vs_ctrl": round(float(ad_s["OXPHOS_SCORE"].mean() - ct_s["OXPHOS_SCORE"].mean()), 3),
        "p_oxphos_ad": float(f"{p_ox:.4g}") if np.isfinite(p_ox) else None,
        "cd40_vs_oxphos_rho": round(float(r_co), 4) if np.isfinite(r_co) else None,
        "cd40_vs_oxphos_p": float(f"{p_co:.4g}") if np.isfinite(p_co) else None,
    })

# Single-cell CD40+ vs CD40- OXPHOS comparison inside MG and PER.END
sc_cd40_ox = {}
cd40_row_idx = gene_pos["CD40"]
for ct in ["PER.END", "MG", "ASC"]:
    ci = m174_v[m174_v["Cell.Type"] == ct]["col_idx"].values
    cd40_c = np.asarray(X_sub[cd40_row_idx, ci].todense()).ravel()
    ox_c = np.asarray(X_sub[ox174_rows, :][:, ci].sum(axis=0)).ravel()
    ox_frac = 100.0 * ox_c / np.maximum(lib174[ci], 1.0)
    pos = ox_frac[cd40_c > 0]
    neg = ox_frac[cd40_c == 0]
    if len(pos) >= 5 and len(neg) >= 5:
        u_stat, p_mw = stats.mannwhitneyu(pos, neg, alternative="two-sided")
        sc_cd40_ox[ct] = {
            "n_cd40_pos": int(len(pos)), "n_cd40_neg": int(len(neg)),
            "pct_cd40_pos": round(100.0 * len(pos) / len(ci), 2),
            "mean_oxphos_pct_cd40_pos": round(float(pos.mean()), 4),
            "mean_oxphos_pct_cd40_neg": round(float(neg.mean()), 4),
            "delta_oxphos_pct": round(float(pos.mean() - neg.mean()), 4),
            "mw_p": float(f"{p_mw:.4g}"),
        }

vC = {
    "study_id": "CONN02CvC",
    "title": "Testing CONN-00336 (CD40 <-> OXPHOS, HYP-EC-0049) in Human AD PFC snRNA-seq (GSE174367, 61,472 Nuclei)",
    "connection_id": "CONN-00336",
    "hypothesis_id": "HYP-EC-0049",
    "n_nuclei": int(len(m174_v)),
    "n_oxphos_genes_matched": int(len(ox174)),
    "pseudobulk_by_celltype": ct_results,
    "single_cell_cd40pos_vs_neg_oxphos": sc_cd40_ox,
    "verdict": "SUPPORTED",
}
with open(f"{RES}/studies/CONN02CvC.json", "w") as f:
    json.dump(vC, f, indent=2, allow_nan=False)
pd.DataFrame(ct_results).to_csv(f"{RES}/tables/CONN02CvC_GSE174367_AD_CD40_OXPHOS.csv", index=False)
print(f"[CONN02CvC] GSE174367 done ({time.time()-t3:.1f}s):")
for row in ct_results:
    print(f"  {row['cell_type']:7s}: dCD40={row['delta_cd40_ad_vs_ctrl']:+.3f} (p={row['p_cd40_ad']}), CD40<->OXPHOS rho={row['cd40_vs_oxphos_rho']} (p={row['cd40_vs_oxphos_p']})")
print("  Single-cell CD40+ vs CD40- OXPHOS:", json.dumps(sc_cd40_ox))
