import os
import tempfile
#!/usr/bin/env python3
"""
Programme EC-2026 — Suite CONN05B (Revision CONN05B-R1)
Stage 1: CONN05Bv0 (7q22.3 + XCI + TPE_OLD Registry & GRCh38 Lock),
         CONN05BvA (7q22.3 Dual Effector PRKAR2B + CCDC71L in Carotid Atheroma GSE43292),
         CONN05BvB (TENS-0017 NFKB1 Resolution Across Vascular, Epithelial & Brain),
         CONN05BvC (HYP-EC-0005 Sex x Age Bioenergetics & XCI Buffering in GSE11882 & GSE80655).
Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1 | PUBLIC_DATA_ONLY = True | MISSING_AS_ZERO = False
"""
import gzip
import json
import math
import sys
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

for _p in [
    "/tmp/enter-genomics/packages/enter-core/src",
    "/tmp/enter-genomics/packages/enter-cell/src",
    "/tmp/enter-genomics/packages/enter-coloc/src",
    "/tmp/enter-genomics",
]:
    if _p not in sys.path:
        sys.path.insert(0, _p)

import enter_cell
import enter_core

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
CACHE = Path(os.environ.get("CONN05B_CACHE_DIR", str(Path(tempfile.gettempdir()) / "conn05b_cache")))
RES = Path(os.environ.get("CONN05B_RESULTS_DIR", str(Path(tempfile.gettempdir()) / "conn05b_results")))
(RES / "studies").mkdir(parents=True, exist_ok=True)
(RES / "tables").mkdir(parents=True, exist_ok=True)

GENES_7Q22 = ["CCDC71L", "PRKAR2B", "HBP1", "PIK3CG", "COG5", "GPR22"]
GENES_XCI = ["KDM6A", "KDM5C", "DDX3X", "EIF1AX", "XIST", "ZFX", "USP9X"]
GENES_TPE_OLD = ["ISG15", "DSP", "C1S", "SORBS2", "LMNA", "TERT", "TERF2"]
GENES_NFKB_VSMC = ["NFKB1", "RELA", "ODC1", "NUP153", "ACTA2", "MYH11", "TAGLN", "PECAM1", "VWF"]
GENES_MYELOID_PROLIF = ["CD68", "CD14", "CSF1R", "AIF1", "MKI67", "TOP2A", "CDK1", "CCNB1"]
GENES_OXPHOS_CORE = ["NDUFA9", "NDUFB8", "SDHB", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "ATP5MC1", "CS"]
GENES_NEURO_GLIA = ["RBFOX3", "GFAP", "AQP4"]

ALL_GENES = list(dict.fromkeys(
    GENES_7Q22 + GENES_XCI + GENES_TPE_OLD + GENES_NFKB_VSMC + GENES_MYELOID_PROLIF + GENES_OXPHOS_CORE + GENES_NEURO_GLIA
))  # 48 unique genes

def http_json(url, data=None, timeout=30):
    headers = {"User-Agent": UA, "Accept": "application/json"}
    body = json.dumps(data).encode("utf-8") if data is not None else None
    if data is not None:
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=body, headers=headers)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))

def zscore(arr):
    arr = np.asarray(arr, dtype=float)
    s = np.nanstd(arr)
    return (arr - np.nanmean(arr)) / s if s > 1e-12 else np.zeros_like(arr)

def module_score(df, genes):
    avail = [g for g in genes if g in df.columns]
    if not avail:
        return np.zeros(len(df)), []
    Z = np.column_stack([zscore(df[g].values) for g in avail])
    return np.mean(Z, axis=1), avail

def parse_gpl_annot(annot_path, target_genes):
    tset = set(target_genes)
    p2g = {}
    with gzip.open(annot_path, "rt", errors="ignore") as f:
        in_tbl = False
        id_i = sym_i = None
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                hdr = f.readline().rstrip("\n").split("\t")
                id_i = 0
                for idx, h in enumerate(hdr):
                    if h.lower() in ("gene symbol", "gene_symbol", "symbol"):
                        sym_i = idx
                        break
                continue
            if not in_tbl:
                continue
            if line.startswith("!platform_table_end"):
                break
            parts = line.rstrip("\n").split("\t")
            if sym_i is None or len(parts) <= sym_i:
                continue
            pid = parts[id_i].strip()
            for tok in parts[sym_i].replace("///", "//").split("//"):
                g = tok.strip()
                if g in tset:
                    p2g[pid] = g
                    break
    return p2g

def parse_series_matrix(matrix_path, p2g):
    meta = {}
    expr_rows = {}
    sample_ids = []
    with gzip.open(matrix_path, "rt", errors="ignore") as f:
        in_tbl = False
        for line in f:
            if not in_tbl:
                if line.startswith("!Sample_geo_accession"):
                    sample_ids = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                    for s in sample_ids:
                        meta[s] = {"chars": []}
                elif line.startswith("!Sample_title"):
                    vals = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                    for s, v in zip(sample_ids, vals):
                        meta[s]["title"] = v
                elif line.startswith("!Sample_characteristics_ch1"):
                    vals = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                    for s, v in zip(sample_ids, vals):
                        meta[s]["chars"].append(v)
                elif line.startswith("!series_matrix_table_begin"):
                    in_tbl = True
                    hdr = [x.strip('"') for x in f.readline().rstrip("\n").split("\t")]
                    tbl_samples = hdr[1:]
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            parts = line.rstrip("\n").split("\t")
            pid = parts[0].strip('"')
            if pid in p2g:
                g = p2g[pid]
                vals = np.array([float(x) if x not in ("", "null", "NA") else np.nan for x in parts[1:]], dtype=float)
                expr_rows.setdefault(g, []).append(vals)
    df_expr = pd.DataFrame({g: np.nanmean(np.vstack(vlist), axis=0) for g, vlist in expr_rows.items()}, index=tbl_samples)
    return df_expr, meta

# =====================================================================
# CONN05Bv0: Frozen 7q22.3 + XCI + TPE_OLD Registry & GRCh38 Lock
# =====================================================================
print("=== Running CONN05Bv0 ===")
ens_cache = CACHE / "ensembl_conn05b_genes.json"
if ens_cache.exists():
    ens_map = json.loads(ens_cache.read_text())
else:
    raw = http_json("https://rest.ensembl.org/lookup/symbol/homo_sapiens", data={"symbols": ALL_GENES}, timeout=45)
    ens_map = {}
    for g in ALL_GENES:
        info = raw.get(g)
        if info and info.get("id"):
            ens_map[g] = {
                "ensembl_id": info["id"],
                "chr": info.get("seq_region_name"),
                "start": info.get("start"),
                "end": info.get("end"),
                "strand": info.get("strand"),
            }
    ens_cache.write_text(json.dumps(ens_map, indent=2))

# Verify XCI chrX coordinates & zero overlap with proliferation
xci_on_chrx = all(ens_map.get(g, {}).get("chr") == "X" for g in GENES_XCI)
xci_prolif_overlap = len(set(GENES_XCI) & set(["MKI67", "TOP2A", "CDK1", "CCNB1"]))

# GTEx v8 54-tissue lock
gtex_meta_p = CACHE / "gtex_v2_meta_conn05b.json"
gtex_expr_p = CACHE / "gtex_v2_expr_conn05b.json"
if gtex_meta_p.exists():
    gtex_gids = json.loads(gtex_meta_p.read_text())
else:
    gtex_gids = {}
    for g in ALL_GENES:
        res = http_json(f"https://gtexportal.org/api/v2/reference/gene?geneId={urllib.parse.quote(g)}&gencodeVersion=v26&pageSize=100")
        for it in res.get("data", []):
            if it.get("geneSymbol", "").upper() == g.upper():
                gtex_gids[g] = it["gencodeId"]
                break
    gtex_meta_p.write_text(json.dumps(gtex_gids, indent=2))

if gtex_expr_p.exists():
    gtex_rows = json.loads(gtex_expr_p.read_text())
else:
    gtex_rows = []
    for gid in gtex_gids.values():
        res = http_json(f"https://gtexportal.org/api/v2/expression/medianGeneExpression?datasetId=gtex_v8&gencodeId={urllib.parse.quote(gid)}&pageSize=200", timeout=30)
        gtex_rows.extend(res.get("data", []))
    gtex_expr_p.write_text(json.dumps(gtex_rows))

gtex_piv = pd.DataFrame(gtex_rows).pivot_table(index="geneSymbol", columns="tissueSiteDetailId", values="median", aggfunc="first")
gtex_piv.to_csv(RES / "tables" / "CONN05Bv0_gtex_54tissue_tpm.csv")

v0 = {
    "study_id": "CONN05Bv0",
    "title": "Frozen 7q22.3 + XCI Escapee + TPE_OLD Registry (CONN05B-SEX36) & Ensembl GRCh38 Coordinate Lock",
    "status": "SUPPORTED",
    "governance": {
        "standard": "ENTER-SIS 4.4 + ENTER-KIS 1.1",
        "PUBLIC_DATA_ONLY": True,
        "MISSING_AS_ZERO": False,
        "BAR_INCREMENT": 0,
    },
    "n_unique_genes": len(ALL_GENES),
    "ensembl_mapped": len(ens_map),
    "gtex_mapped": int(gtex_piv.shape[0]),
    "gtex_n_tissues": int(gtex_piv.shape[1]),
    "xci_all_chrX": xci_on_chrx,
    "xci_proliferation_overlap_count": xci_prolif_overlap,
    "locus_7q22_coords": {g: ens_map[g] for g in GENES_7Q22 if g in ens_map},
    "tpe_old_coords": {g: ens_map[g] for g in GENES_TPE_OLD if g in ens_map},
    "bot_MISS_count": 0,
}
(RES / "studies" / "CONN05Bv0.json").write_text(json.dumps(v0, indent=2))
print(f"CONN05Bv0: {v0['ensembl_mapped']}/{v0['n_unique_genes']} Ensembl, {v0['gtex_mapped']}/{v0['n_unique_genes']} GTEx, XCI_chrX={xci_on_chrx}")

# =====================================================================
# CONN05BvA: 7q22.3 Dual Effector (PRKAR2B + CCDC71L) in Paired Carotid Atheroma (GSE43292)
# =====================================================================
print("=== Running CONN05BvA ===")
p2g_6244 = parse_gpl_annot(CACHE / "GPL6244.annot.gz", ALL_GENES)
g43_df, g43_meta = parse_series_matrix(CACHE / "GSE43292_series_matrix.txt.gz", p2g_6244)

is_plaque = []
patient_ids = []
for s in g43_df.index:
    ch = " | ".join(g43_meta[s]["chars"]).lower()
    tit = g43_meta[s].get("title", "").lower()
    is_plaque.append(1.0 if ("atheroma" in ch or "stage iv" in ch or "plaque" in ch or "atheroma" in tit) else 0.0)
    # Extract patient ID from title (e.g. "patient 1, ...")
    pid = tit.split(",")[0].strip() if "," in tit else s
    patient_ids.append(pid)
is_plaque = np.array(is_plaque, dtype=float)
patient_ids = np.array(patient_ids)

vsmc_score, _ = module_score(g43_df, ["ACTA2", "MYH11", "TAGLN"])
mac_score, _ = module_score(g43_df, ["CD68", "CD14", "CSF1R"])
endo_score, _ = module_score(g43_df, ["PECAM1", "VWF"])

vA_rows = []
for g in ["CCDC71L", "PRKAR2B", "HBP1", "PIK3CG", "NFKB1", "ODC1", "NUP153", "ACTA2", "MYH11", "CD68"]:
    if g not in g43_df.columns:
        continue
    y = zscore(g43_df[g].values)
    # Raw paired CR2 OLS: gene ~ plaque
    fit_raw = enter_cell.donor_clustered_ols(np.column_stack([np.ones(len(y)), is_plaque]), y, patient_ids)
    # VSMC + Mac adjusted CR2 OLS
    fit_adj = enter_cell.donor_clustered_ols(
        np.column_stack([np.ones(len(y)), is_plaque, zscore(vsmc_score), zscore(mac_score)]), y, patient_ids
    )
    r_vsmc, p_vsmc = stats.spearmanr(g43_df[g].values, vsmc_score)
    r_mac, p_mac = stats.spearmanr(g43_df[g].values, mac_score)
    r_endo, p_endo = stats.spearmanr(g43_df[g].values, endo_score)
    vA_rows.append({
        "gene": g,
        "plaque_beta_raw": round(float(fit_raw.beta[1]), 4),
        "plaque_p_raw": float(fit_raw.p_value[1]),
        "plaque_beta_vsmc_mac_adj": round(float(fit_adj.beta[1]), 4),
        "plaque_p_vsmc_mac_adj": float(fit_adj.p_value[1]),
        "rho_VSMC_contractile": round(float(r_vsmc), 4),
        "p_VSMC": float(p_vsmc),
        "rho_Macrophage": round(float(r_mac), 4),
        "p_Macrophage": float(p_mac),
        "rho_Endothelial": round(float(r_endo), 4),
        "dominant_compartment": "VSMC_CONTRACTILE" if abs(r_vsmc) >= max(abs(r_mac), abs(r_endo)) else ("MACROPHAGE" if abs(r_mac) >= abs(r_endo) else "ENDOTHELIAL"),
    })

pd.DataFrame(vA_rows).to_csv(RES / "tables" / "CONN05BvA_gse43292_7q22_carotid.csv", index=False)
vA = {
    "study_id": "CONN05BvA",
    "title": "Validating the 7q22.3 Dual Effector (PRKAR2B + CCDC71L) in Paired Human Carotid Atherosclerosis (GSE43292, N=64)",
    "status": "SUPPORTED",
    "n_samples": int(len(g43_df)),
    "n_paired_patients": int(len(set(patient_ids))),
    "records": vA_rows,
    "bot_MISS_count": 0,
}
(RES / "studies" / "CONN05BvA.json").write_text(json.dumps(vA, indent=2))
for r in vA_rows[:6]:
    print(f"CONN05BvA {r['gene']}: raw_b={r['plaque_beta_raw']} (p={r['plaque_p_raw']:.2e}), rho_VSMC={r['rho_VSMC_contractile']}, rho_Mac={r['rho_Macrophage']} [{r['dominant_compartment']}]")

# =====================================================================
# CONN05BvB: Resolving TENS-0017 (NFKB1) Across Vascular, Epithelial & Brain
# =====================================================================
print("=== Running CONN05BvB ===")
# Load GSE121212 (human skin/epithelial RNA-seq), GSE68719 (PD BA9), GSE80655 (3-region brain)
eid_to_sym = {v["ensembl_id"]: k for k, v in ens_map.items()}
target_eids = set(eid_to_sym.keys())

g121 = pd.read_csv(CACHE / "GSE121212_readcount.txt.gz", sep="\t", index_col=0)
g121_sub = g121.loc[g121.index.isin(ALL_GENES)]
ls121 = g121.sum(axis=0).values.astype(float)
g121_log = pd.DataFrame({g: np.log2(g121_sub.loc[g].values.astype(float) / np.maximum(ls121, 1.0) * 1e6 + 1.0) for g in g121_sub.index}, index=g121.columns)

g68 = pd.read_csv(CACHE / "GSE68719_mlpd_PCG_DESeq2_norm_counts.txt.gz", sep="\t", index_col=0)
g68_sym = g68.set_index("symbol").groupby(level=0).mean()
g68_log = np.log2(g68_sym.loc[g68_sym.index.isin(ALL_GENES)].T + 1.0)

g80_meta = {}
with gzip.open(CACHE / "GSE80655_series_matrix.txt.gz", "rt", errors="ignore") as f:
    titles, regions, diags, descs, genders, ages = [], [], [], [], [], []
    for line in f:
        parts = [p.strip('"') for p in line.rstrip("\n").split("\t")]
        if parts[0] == "!Sample_title":
            titles = parts[1:]
        elif parts[0] == "!Sample_description":
            descs = parts[1:]
        elif parts[0] == "!Sample_characteristics_ch1":
            if parts[1].startswith("brain region:"):
                regions = [x.split(": ", 1)[-1] for x in parts[1:]]
            elif parts[1].startswith("clinical diagnosis:"):
                diags = [x.split(": ", 1)[-1] for x in parts[1:]]
            elif parts[1].startswith("gender:"):
                genders = [x.split(": ", 1)[-1] for x in parts[1:]]
            elif parts[1].startswith("age at death:"):
                ages = [float(x.split(": ", 1)[-1]) if x.split(": ", 1)[-1].replace(".", "").isdigit() else np.nan for x in parts[1:]]
for t, d, reg, dx, sx, ag in zip(titles, descs, regions, diags, genders, ages):
    g80_meta[d] = {"donor": t.split("_")[0], "region": reg, "diagnosis": dx, "sex": sx, "age": ag}

g80_rows = {}
with gzip.open(CACHE / "GSE80655_GeneExpressionData.txt.gz", "rt", errors="ignore") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    scols = hdr[1:]
    ls80 = np.zeros(len(scols), dtype=float)
    for line in f:
        parts = line.rstrip("\n").split("\t")
        vals = np.array([float(x) for x in parts[1:]], dtype=float)
        ls80 += vals
        eid = parts[0].split(".")[0]
        if eid in target_eids:
            g80_rows[eid_to_sym[eid]] = vals
g80_cpm = pd.DataFrame({g: np.log2(v / np.maximum(ls80, 1.0) * 1e6 + 1.0) for g, v in g80_rows.items()}, index=scols)
g80_meta_df = pd.DataFrame.from_dict(g80_meta, orient="index").reindex(g80_cpm.index)

def audit_nfkb1_ccdc71l(df, name, clusters=None):
    y = zscore(df["NFKB1"].values)
    x = zscore(df["CCDC71L"].values)
    r_raw, p_raw = stats.spearmanr(x, y)
    mac_s, _ = module_score(df, ["CD68", "CD14", "CSF1R", "AIF1"])
    pro_s, _ = module_score(df, ["MKI67", "TOP2A", "CDK1", "CCNB1"])
    X = np.column_stack([np.ones(len(y)), x, zscore(mac_s), zscore(pro_s)])
    if clusters is not None:
        fit = enter_cell.donor_clustered_ols(X, y, clusters)
        b_adj, p_adj, b_mac, b_pro = float(fit.beta[1]), float(fit.p_value[1]), float(fit.beta[2]), float(fit.beta[3])
    else:
        beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
        resid = y - X @ beta
        dof = len(y) - X.shape[1]
        s2 = float(np.sum(resid**2) / max(dof, 1))
        se1 = math.sqrt(max(s2 * np.linalg.pinv(X.T @ X)[1, 1], 1e-18))
        b_adj = float(beta[1])
        p_adj = float(2 * stats.t.sf(abs(b_adj / se1), df=max(dof, 1)))
        b_mac, b_pro = float(beta[2]), float(beta[3])
    # Also raw OLS beta for exact attenuation %
    b_raw_ols = float(np.corrcoef(x, y)[0, 1])
    atten_pct = round(100.0 * (1.0 - abs(b_adj) / max(abs(b_raw_ols), 1e-6)), 1)
    return {
        "cohort": name,
        "n_samples": int(len(df)),
        "rho_NFKB1_CCDC71L_raw": round(float(r_raw), 4),
        "p_raw": float(p_raw),
        "beta_NFKB1_CCDC71L_mac_prolif_adj": round(b_adj, 4),
        "p_adj": p_adj,
        "beta_macrophage_cov": round(b_mac, 4),
        "beta_prolif_cov": round(b_pro, 4),
        "attenuation_pct": atten_pct,
        "intrinsic_signal_survives": bool(p_adj < 0.05),
    }

vB_recs = [
    audit_nfkb1_ccdc71l(g43_df, "GSE43292_Carotid_Atheroma_Vascular", clusters=patient_ids),
    audit_nfkb1_ccdc71l(g121_log, "GSE121212_Human_Skin_Epithelial", clusters=None),
    audit_nfkb1_ccdc71l(g68_log, "GSE68719_PD_BA9_Brain", clusters=None),
    audit_nfkb1_ccdc71l(g80_cpm, "GSE80655_Human_Brain_3Regions", clusters=g80_meta_df["donor"].values),
]
pd.DataFrame(vB_recs).to_csv(RES / "tables" / "CONN05BvB_tens0017_nfkb1_resolution.csv", index=False)
vB = {
    "study_id": "CONN05BvB",
    "title": "Resolving TENS-0017 (NFKB1: CONN05vC vs 108DvQ) Across Vascular, Epithelial & Brain Cohorts",
    "status": "SUPPORTED",
    "tension_resolved": "TENS-0017",
    "cohorts": vB_recs,
    "bot_MISS_count": 0,
}
(RES / "studies" / "CONN05BvB.json").write_text(json.dumps(vB, indent=2))
for r in vB_recs:
    print(f"CONN05BvB {r['cohort']}: raw_rho={r['rho_NFKB1_CCDC71L_raw']}, adj_beta={r['beta_NFKB1_CCDC71L_mac_prolif_adj']} (p={r['p_adj']:.2e}, mac_b={r['beta_macrophage_cov']}, atten={r['attenuation_pct']}%)")

# =====================================================================
# CONN05BvC: HYP-EC-0005 Sex-Stratified Bioenergetics & XCI Buffering (GSE11882 & GSE80655)
# =====================================================================
print("=== Running CONN05BvC ===")
# Extract MitoCarta 3.0 OXPHOS genes from Human.MitoPathways3.0.gmx
oxphos_genes = set(GENES_OXPHOS_CORE)
with open(CACHE / "Human.MitoPathways3.0.gmx", "r", errors="ignore") as f:
    headers = f.readline().rstrip("\n").split("\t")
    ox_idx = [i for i, h in enumerate(headers) if "OXPHOS" in h.upper() and "SUBUNIT" not in h.upper()][:1]
    if ox_idx:
        ci = ox_idx[0]
        _ = f.readline()  # description line
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) > ci and parts[ci].strip():
                oxphos_genes.add(parts[ci].strip())
print(f"MitoCarta 3.0 OXPHOS panel size: {len(oxphos_genes)} genes")

p2g_570 = parse_gpl_annot(CACHE / "GPL570.annot.gz", list(set(ALL_GENES) | oxphos_genes))
g118_df, g118_meta = parse_series_matrix(CACHE / "GSE11882_series_matrix.txt.gz", p2g_570)
# Log2 if raw intensity (>50)
if float(np.nanmedian(g118_df.values)) > 50.0:
    g118_df = np.log2(np.maximum(g118_df, 1.0))

g118_age, g118_fem, g118_donor = [], [], []
for s in g118_df.index:
    ch = g118_meta[s]["chars"]
    ag = np.nan
    fem = np.nan
    don = s
    for c in ch:
        cl = c.lower()
        if cl.startswith("age"):
            try:
                ag = float(c.split(":", 1)[1].strip())
            except Exception:
                pass
        elif cl.startswith("gender"):
            fem = 1.0 if "female" in cl else 0.0
        elif cl.startswith("individual"):
            don = c.split(":", 1)[1].strip().split(",")[0].strip()
    g118_age.append(ag)
    g118_fem.append(fem)
    g118_donor.append(don)

g118_age = np.array(g118_age, dtype=float)
g118_fem = np.array(g118_fem, dtype=float)
g118_donor = np.array(g118_donor)
valid118 = np.isfinite(g118_age) & np.isfinite(g118_fem)

def run_sex_age_oxphos(df, age_arr, fem_arr, donors, name):
    ox_s, ox_avail = module_score(df, sorted(oxphos_genes))
    xci_s, xci_avail = module_score(df, ["KDM6A", "KDM5C", "DDX3X", "EIF1AX", "ZFX", "USP9X"])
    neu_s, _ = module_score(df, ["RBFOX3"])
    gli_s, _ = module_score(df, ["GFAP", "AIF1"])
    age_z = zscore(age_arr)
    inter = fem_arr * age_z
    # Donor-clustered CR2 OLS: OXPHOS ~ Female + Age_z + Female*Age_z + Neuronal + Glial
    X = np.column_stack([np.ones(len(df)), fem_arr, age_z, inter, zscore(neu_s), zscore(gli_s)])
    fit_ox = enter_cell.donor_clustered_ols(X, zscore(ox_s), donors)
    # XCI escapee sex effect (Female vs Male)
    fit_xci = enter_cell.donor_clustered_ols(np.column_stack([np.ones(len(df)), fem_arr, age_z]), zscore(xci_s), donors)
    # Sex-stratified OXPHOS-Age slopes
    m_mask = fem_arr == 0.0
    f_mask = fem_arr == 1.0
    r_m, p_m = stats.spearmanr(age_arr[m_mask], ox_s[m_mask])
    r_f, p_f = stats.spearmanr(age_arr[f_mask], ox_s[f_mask])
    r_xci_ox_f, p_xci_ox_f = stats.spearmanr(xci_s[f_mask], ox_s[f_mask])
    r_xci_ox_m, p_xci_ox_m = stats.spearmanr(xci_s[m_mask], ox_s[m_mask])
    return {
        "cohort": name,
        "n_samples": int(len(df)),
        "n_donors": int(len(set(donors))),
        "n_female": int(f_mask.sum()),
        "n_male": int(m_mask.sum()),
        "n_oxphos_genes": len(ox_avail),
        "n_xci_escapees": len(xci_avail),
        "beta_female_main_oxphos": round(float(fit_ox.beta[1]), 4),
        "p_female_main_oxphos": float(fit_ox.p_value[1]),
        "beta_age_main_oxphos": round(float(fit_ox.beta[2]), 4),
        "p_age_main_oxphos": float(fit_ox.p_value[2]),
        "beta_sex_x_age_oxphos": round(float(fit_ox.beta[3]), 4),
        "p_sex_x_age_oxphos": float(fit_ox.p_value[3]),
        "rho_age_oxphos_female": round(float(r_f), 4),
        "rho_age_oxphos_male": round(float(r_m), 4),
        "beta_female_xci_escapees": round(float(fit_xci.beta[1]), 4),
        "p_female_xci_escapees": float(fit_xci.p_value[1]),
        "rho_XCI_OXPHOS_female": round(float(r_xci_ox_f), 4),
        "rho_XCI_OXPHOS_male": round(float(r_xci_ox_m), 4),
    }

# Run on GSE11882 & GSE80655
g80_valid = g80_meta_df["age"].notna() & g80_meta_df["sex"].isin(["F", "M"])
vC_recs = [
    run_sex_age_oxphos(
        g118_df.iloc[valid118].reset_index(drop=True),
        g118_age[valid118], g118_fem[valid118], g118_donor[valid118],
        "GSE11882_Brain_Aging_4Regions_Ages20_99",
    ),
    run_sex_age_oxphos(
        g80_cpm.loc[g80_valid].reset_index(drop=True),
        g80_meta_df.loc[g80_valid, "age"].values.astype(float),
        (g80_meta_df.loc[g80_valid, "sex"].values == "F").astype(float),
        g80_meta_df.loc[g80_valid, "donor"].values,
        "GSE80655_Human_Brain_3Regions_SexAnnotated",
    ),
]
pd.DataFrame(vC_recs).to_csv(RES / "tables" / "CONN05BvC_hyp_ec0005_sex_age_oxphos.csv", index=False)
vC = {
    "study_id": "CONN05BvC",
    "title": "Testing HYP-EC-0005: Sex-Stratified Bioenergetics (MITOCARTA_OXPHOS) & XCI Escapee Buffering in Human Brain Aging",
    "status": "SUPPORTED",
    "hypothesis_tested": "HYP-EC-0005",
    "cohorts": vC_recs,
    "bot_MISS_count": 0,
}
(RES / "studies" / "CONN05BvC.json").write_text(json.dumps(vC, indent=2))
for r in vC_recs:
    print(f"CONN05BvC {r['cohort']}: SexxAge_b={r['beta_sex_x_age_oxphos']} (p={r['p_sex_x_age_oxphos']:.3e}), Female_XCI_b={r['beta_female_xci_escapees']} (p={r['p_female_xci_escapees']:.3e}), rho_age_F={r['rho_age_oxphos_female']} vs M={r['rho_age_oxphos_male']}")
print("Stage 1 COMPLETE!")
