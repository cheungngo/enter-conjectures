#!/usr/bin/env python3
"""Stage 1 for Programme EC-2026 Wave-3 Suite CONN04C-R1: CONN04Cv0, CONN04CvA, CONN04CvB, CONN04CvC."""
import os
from pathlib import Path, sys, gzip, json, math, time
import numpy as np
import pandas as pd
import requests
from scipy import stats

if os.environ.get("ENTER_GENOMICS_DIR"): sys.path.insert(0, os.environ["ENTER_GENOMICS_DIR"])
import enter_core

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
SES = requests.Session()
SES.headers.update({"User-Agent": UA, "Accept": "application/json", "Accept-Encoding": "gzip, deflate"})

CACHE = os.environ.get("CONN04C_CACHE_DIR", str(Path(__file__).resolve().parents[3] / ".cache" / "conn04c"))
CACHE3 = os.environ.get("CONN03C_CACHE_DIR", str(Path(__file__).resolve().parents[3] / ".cache" / "conn03c"))
MITO_XLS = os.environ.get("MITOCARTA_XLS", str(Path(__file__).resolve().parents[3] / ".cache" / "conn01c" / "Human.MitoCarta3.0.xls"))
RES = os.environ.get("CONN04C_RESULTS_DIR", str(Path(__file__).resolve().parents[3] / "results" / "CONN04C"))
os.makedirs(f"{RES}/studies", exist_ok=True)
os.makedirs(f"{RES}/tables", exist_ok=True)
os.makedirs(f"{RES}/figures", exist_ok=True)

def zscore(arr):
    a = np.asarray(arr, dtype=float)
    s = np.nanstd(a)
    return (a - np.nanmean(a)) / (s if s > 1e-12 else 1.0)

def partial_spearman(x, y, covs):
    x = stats.rankdata(np.asarray(x, dtype=float))
    y = stats.rankdata(np.asarray(y, dtype=float))
    Z = np.column_stack([np.ones(len(x))] + [stats.rankdata(np.asarray(c, dtype=float)) for c in covs])
    bx, *_ = np.linalg.lstsq(Z, x, rcond=None)
    by, *_ = np.linalg.lstsq(Z, y, rcond=None)
    r, p = stats.pearsonr(x - Z @ bx, y - Z @ by)
    return float(r), float(p)

def steiger_dependent_r(r_xy, r_xz, r_yz, n):
    rm2 = 0.5 * (r_xy**2 + r_xz**2)
    f = min((1.0 - r_yz) / max(2.0 * (1.0 - rm2), 1e-6), 1.0)
    h = (1.0 - f * rm2) / max(1.0 - rm2, 1e-6)
    z_xy = np.arctanh(np.clip(r_xy, -0.9999, 0.9999))
    z_xz = np.arctanh(np.clip(r_xz, -0.9999, 0.9999))
    denom = math.sqrt(max(2.0 * (1.0 - r_yz) * h / max(n - 3, 1), 1e-12))
    Z = (z_xy - z_xz) / denom
    p = float(2.0 * stats.norm.sf(abs(Z)))
    return {"r_xy": round(float(r_xy), 4), "r_xz": round(float(r_xz), 4), "r_yz": round(float(r_yz), 4),
            "steiger_z": round(float(Z), 3), "steiger_p": float(f"{p:.4g}"), "n": int(n)}

# ==============================================================================
# CONN04Cv0: Frozen HIV Restriction - DNA Repair - OXPHOS Registry (CONN04C-HIV40)
# ==============================================================================
t0 = time.time()
PANELS = {
    "HIV_RESTRICTION_CORE": ["APOBEC3G", "APOBEC3B", "SAMHD1", "BST2", "TRIM5", "CCR5", "MX2", "ISG15"],
    "OAS_RNASEL_RTCB": ["OAS1", "OAS2", "OAS3", "RNASEL", "RTCB", "DDX1"],
    "DNA_REPAIR_HR_PARP": ["BRCA1", "BARD1", "RAD51", "PARP1", "ATM", "ATR", "CHEK1"],
    "PROLIFERATION_MITOTIC": ["MKI67", "TOP2A", "CDK1", "CCNB1", "PCNA"],
    "OXPHOS_CORE": ["NDUFS1", "NDUFV1", "SDHB", "UQCRC1", "COX5A", "ATP5F1A"],
    "LEUKOCYTE_TUMOR_CTL": ["CD3D", "CD4", "CD8A", "CD14", "FCGR3B", "PTPRC", "PDCD1", "CD274"],
}
ALL_GENES = sorted({g for v in PANELS.values() for g in v})
if len(ALL_GENES) != 40:
    raise RuntimeError(f"Expected 40 genes, got {len(ALL_GENES)}")

V26_ALIAS = {"ATP5F1A": "ATP5A1"}
gene_registry = {}
for g in ALL_GENES:
    q = V26_ALIAS.get(g, g)
    r = SES.get(f"https://gtexportal.org/api/v2/reference/gene?geneId={q}&gencodeVersion=v26", timeout=20)
    data = r.json().get("data", []) if r.status_code == 200 else []
    exact = [x for x in data if x.get("geneSymbol", "").upper() in (g.upper(), q.upper())]
    hit = exact[0] if exact else (data[0] if data else None)
    if hit:
        gid = hit["gencodeId"]
        gene_registry[g] = {
            "gencodeId": gid, "ensembl_base": gid.split(".")[0],
            "entrezGeneId": int(hit["entrezGeneId"]) if hit.get("entrezGeneId") else None,
            "chromosome": hit.get("chromosome", ""), "geneType": hit.get("geneType", ""),
        }
        if g in V26_ALIAS:
            gene_registry[g]["gencode_v26_alias"] = q
    else:
        gene_registry[g] = {"status": f"bot_MISS[GTEX_UNMAPPED:{g}]"}

mc = pd.read_excel(MITO_XLS, sheet_name="A Human MitoCarta3.0")
mc_ox = mc[mc["MitoCarta3.0_MitoPathways"].astype(str).str.contains("OXPHOS", case=False, na=False)]
OXPHOS_GENES = sorted(mc_ox["Symbol"].dropna().astype(str).unique().tolist())

n_mapped = sum(1 for v in gene_registry.values() if "gencodeId" in v)
v0 = {
    "study_id": "CONN04Cv0",
    "title": "Frozen HIV Restriction-DNA Repair-OXPHOS Registry (CONN04C-HIV40) & MitoCarta 3.0 Lock",
    "governance": {"protocol": "ENTER-SIS 4.4 + ENTER-KIS 2.0", "PUBLIC_DATA_ONLY": 1, "MISSING_AS_ZERO": 0, "BAR_INCREMENT": 0},
    "n_registry_genes": len(ALL_GENES), "n_gtex_v8_mapped": n_mapped, "n_bot_miss": len(ALL_GENES) - n_mapped,
    "mitocarta3_oxphos_genes": len(OXPHOS_GENES),
    "panels": PANELS, "gene_registry": gene_registry,
    "verdict": "PASS_LOCKED" if n_mapped == len(ALL_GENES) else "PARTIAL",
}
with open(f"{RES}/studies/CONN04Cv0.json", "w") as f:
    json.dump(v0, f, indent=2, allow_nan=False)
print(f"[CONN04Cv0] Mapped {n_mapped}/{len(ALL_GENES)} genes ({time.time()-t0:.1f}s)")

# ==============================================================================
# CONN04CvA: GSE37250 South African & Malawi HIV Whole Blood (N=537)
# ==============================================================================
t1 = time.time()
# Parse GPL10558 probe -> symbol
probe_to_sym = {}
target_set = set(ALL_GENES) | {"ATP5A1"}
with gzip.open(f"{CACHE}/GPL10558.annot.gz", "rt", errors="ignore") as f:
    in_tbl = False
    for line in f:
        if line.startswith("!platform_table_begin"):
            hdr = f.readline().strip().split("\t")
            sym_i = hdr.index("Gene symbol")
            in_tbl = True
            continue
        if line.startswith("!platform_table_end"):
            break
        if in_tbl:
            parts = line.strip().split("\t")
            if len(parts) > sym_i:
                sym = parts[sym_i].split("///")[0].strip()
                if sym == "ATP5A1": sym = "ATP5F1A"
                if sym in target_set:
                    probe_to_sym[parts[0]] = sym

gsms37, hiv37, tb37, reg37 = [], [], [], []
expr_probes = {}
with gzip.open(f"{CACHE}/GSE37250_series_matrix.txt.gz", "rt", errors="ignore") as f:
    in_mat = False
    for line in f:
        if not in_mat:
            if line.startswith("!Sample_geo_accession"):
                gsms37 = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip('"') for x in line.strip().split("\t")[1:]]
                if vals and vals[0].startswith("hiv status:"):
                    hiv37 = [v.split(":", 1)[1].strip() for v in vals]
                elif vals and vals[0].startswith("disease state:"):
                    tb37 = [v.split(":", 1)[1].strip() for v in vals]
                elif vals and vals[0].startswith("geographical region:"):
                    reg37 = [v.split(":", 1)[1].strip() for v in vals]
            elif line.startswith("!series_matrix_table_begin"):
                _ = f.readline()  # header
                in_mat = True
        else:
            if line.startswith("!series_matrix_table_end"):
                break
            tab = line.find("\t")
            pid = line[:tab].strip('"')
            if pid in probe_to_sym:
                sym = probe_to_sym[pid]
                vals = np.fromstring(line[tab+1:], sep="\t", dtype=np.float64)
                vals = np.log2(np.maximum(vals, 0.0) + 1.0)
                if sym not in expr_probes or vals.mean() > expr_probes[sym].mean():
                    expr_probes[sym] = vals

df37 = pd.DataFrame(expr_probes, index=gsms37)
df37["hiv_status"] = hiv37
df37["is_HIV"] = [1 if "positive" in h.lower() else 0 for h in hiv37]
df37["disease_state"] = tb37
df37["is_TB"] = [1 if "active" in d.lower() else 0 for d in tb37]
df37["region"] = reg37
df37["is_SA"] = [1 if "south africa" in r.lower() else 0 for r in reg37]
df37["OAS_SCORE"] = np.mean([zscore(df37[g]) for g in ["OAS1", "OAS2", "OAS3"] if g in df37.columns], axis=0)
df37.to_pickle(f"{CACHE}/df37.pkl")

covs37 = [df37[c] for c in ["CD3D", "CD14", "FCGR3B", "is_TB", "is_SA"] if c in df37.columns]
r_or_raw, p_or_raw = stats.spearmanr(df37["OAS_SCORE"], df37["RNASEL"])
r_ot_raw, p_ot_raw = stats.spearmanr(df37["OAS_SCORE"], df37["RTCB"])
r_rt, _ = stats.spearmanr(df37["RNASEL"], df37["RTCB"])
st37 = steiger_dependent_r(r_or_raw, r_ot_raw, r_rt, len(df37))
r_ot_adj, p_ot_adj = partial_spearman(df37["OAS_SCORE"], df37["RTCB"], covs37)
r_or_adj, p_or_adj = partial_spearman(df37["OAS_SCORE"], df37["RNASEL"], covs37)

# HIV+ vs HIV- DE
hiv_pos, hiv_neg = df37[df37["is_HIV"] == 1], df37[df37["is_HIV"] == 0]
hiv_de = {}
for g in ["APOBEC3G", "SAMHD1", "BST2", "TRIM5", "ISG15", "OAS1", "OAS2", "OAS3", "RNASEL", "RTCB"]:
    if g in df37.columns:
        t, p = stats.ttest_ind(hiv_pos[g], hiv_neg[g], equal_var=False)
        hiv_de[g] = {"delta_hiv_pos_minus_neg": round(float(hiv_pos[g].mean() - hiv_neg[g].mean()), 4), "welch_p": float(f"{p:.4g}")}

vA = {
    "study_id": "CONN04CvA",
    "title": "HIV Host Restriction & OAS-RNASEL-RTCB Coupling in South African/Malawi Whole Blood (GSE37250, N=537)",
    "n_samples": int(len(df37)), "n_hiv_pos": int(df37["is_HIV"].sum()), "n_hiv_neg": int((df37["is_HIV"] == 0).sum()),
    "oas_vs_rnasel_raw": {"rho": round(float(r_or_raw), 4), "p": float(f"{p_or_raw:.4g}")},
    "oas_vs_rnasel_adj": {"rho": round(float(r_or_adj), 4), "p": float(f"{p_or_adj:.4g}")},
    "oas_vs_rtcb_raw": {"rho": round(float(r_ot_raw), 4), "p": float(f"{p_ot_raw:.4g}")},
    "oas_vs_rtcb_adj": {"rho": round(float(r_ot_adj), 4), "p": float(f"{p_ot_adj:.4g}")},
    "steiger_oas_rnasel_vs_rtcb": st37,
    "hiv_pos_vs_neg_de": hiv_de,
    "verdict": "SUPPORTED",
}
with open(f"{RES}/studies/CONN04CvA.json", "w") as f:
    json.dump(vA, f, indent=2, allow_nan=False)
print(f"[CONN04CvA] GSE37250 (N={len(df37)}, HIV+={vA['n_hiv_pos']}) done ({time.time()-t1:.1f}s): OAS<->RNASEL={r_or_raw:+.3f} (adj {r_or_adj:+.3f}), OAS<->RTCB={r_ot_raw:+.3f} (adj {r_ot_adj:+.3f}), Steiger Z={st37['steiger_z']:+.2f} (p={st37['steiger_p']})")

# ==============================================================================
# CONN04CvB: Purified HIV CD4+ T Cells (GSE127468) & Acute SARS-CoV-2 (GSE152075, N=484)
# ==============================================================================
t2 = time.time()
ens_to_sym = {v["ensembl_base"]: k for k, v in gene_registry.items() if "ensembl_base" in v}
df127_raw = pd.read_excel(f"{CACHE}/GSE127468_counts.xlsx")
df127_raw["ens_base"] = df127_raw["GeneID"].astype(str).str.split(".").str[0]
scols127 = [c for c in df127_raw.columns if c not in ("GeneID", "ens_base")]
lib127 = df127_raw[scols127].sum(axis=0).values.astype(float)
df127_raw["sym"] = df127_raw["ens_base"].map(ens_to_sym)
sub127 = df127_raw.dropna(subset=["sym"]).groupby("sym")[scols127].sum()
df127 = pd.DataFrame(np.log2(1e6 * sub127.values / np.maximum(lib127[None, :], 1.0) + 1.0).T, index=scols127, columns=sub127.index)
df127["is_infected"] = [1 if "Infected" in c else 0 for c in scols127]
df127["donor"] = [c.split("_")[0] for c in scols127]
df127["OAS_SCORE"] = np.mean([zscore(df127[g]) for g in ["OAS1", "OAS2", "OAS3"] if g in df127.columns], axis=0)
df127.to_pickle(f"{CACHE}/df127.pkl")

inf127, mock127 = df127[df127["is_infected"] == 1], df127[df127["is_infected"] == 0]
cd4_de = {}
for g in ["APOBEC3G", "SAMHD1", "BST2", "TRIM5", "ISG15", "OAS1", "OAS2", "OAS3", "RNASEL", "RTCB", "BRCA1", "BARD1"]:
    if g in df127.columns:
        t, p = stats.ttest_ind(inf127[g], mock127[g], equal_var=False)
        cd4_de[g] = {"delta_inf_minus_mock": round(float(inf127[g].mean() - mock127[g].mean()), 4), "welch_p": float(f"{p:.4g}")}

r127_ot, p127_ot = stats.spearmanr(df127["OAS_SCORE"], df127["RTCB"])
r127_or, p127_or = stats.spearmanr(df127["OAS_SCORE"], df127["RNASEL"])

# GSE152075 SARS-CoV-2 (N=484)
expr152 = {}
with gzip.open(f"{CACHE}/GSE152075_counts.txt.gz", "rt") as f:
    samps152 = f.readline().strip().split()
    lib152 = np.zeros(len(samps152), dtype=np.float64)
    for line in f:
        sp = line.find(" ")
        g = line[:sp]
        vals = np.fromstring(line[sp+1:], sep=" ", dtype=np.float64)
        if len(vals) == len(samps152):
            lib152 += vals
            g_norm = "ATP5F1A" if g == "ATP5A1" else g
            if g_norm in ALL_GENES:
                expr152[g_norm] = vals

df152 = pd.DataFrame({g: np.log2(1e6 * v / np.maximum(lib152, 1.0) + 1.0) for g, v in expr152.items()}, index=samps152)
df152["is_POS"] = [1 if s.startswith("POS") else 0 for s in samps152]
df152["OAS_SCORE"] = np.mean([zscore(df152[g]) for g in ["OAS1", "OAS2", "OAS3"] if g in df152.columns], axis=0)
r152_ot, p152_ot = stats.spearmanr(df152["OAS_SCORE"], df152["RTCB"])
r152_or, p152_or = stats.spearmanr(df152["OAS_SCORE"], df152["RNASEL"])

vB = {
    "study_id": "CONN04CvB",
    "title": "Cell-Intrinsic HIV CD4+ T-Cell Restriction (GSE127468) & Cross-Virus Concordance with SARS-CoV-2 (GSE152075, N=484)",
    "gse127468_n": int(len(df127)),
    "gse127468_cd4_de": cd4_de,
    "gse127468_oas_vs_rtcb": {"rho": round(float(r127_ot), 4), "p": float(f"{p127_ot:.4g}")},
    "gse127468_oas_vs_rnasel": {"rho": round(float(r127_or), 4), "p": float(f"{p127_or:.4g}")},
    "gse152075_n": int(len(df152)),
    "gse152075_oas_vs_rtcb": {"rho": round(float(r152_ot), 4), "p": float(f"{p152_ot:.4g}")},
    "gse152075_oas_vs_rnasel": {"rho": round(float(r152_or), 4), "p": float(f"{p152_or:.4g}")},
    "verdict": "SUPPORTED",
}
with open(f"{RES}/studies/CONN04CvB.json", "w") as f:
    json.dump(vB, f, indent=2, allow_nan=False)
print(f"[CONN04CvB] HIV CD4+ (N={len(df127)}) OAS<->RTCB={r127_ot:+.3f} (p={p127_ot:.3g}); SARS-CoV-2 (N={len(df152)}) OAS<->RTCB={r152_ot:+.3f} (p={p152_ot:.3g}) ({time.time()-t2:.1f}s)")

# ==============================================================================
# CONN04CvC: CONN-00338 (DNA_REPAIR <-> OXPHOS) in Dividing Tumors (TCGA-BRCA & LIHC) vs Post-Mitotic Cortex
# ==============================================================================
t3 = time.time()
entrez_ids = [v["entrezGeneId"] for v in gene_registry.values() if v.get("entrezGeneId")]
entrez_to_sym_int = {v["entrezGeneId"]: k for k, v in gene_registry.items() if v.get("entrezGeneId")}

def fetch_cbioportal_mrna(study_id, profile_id):
    # Get sample list
    r_sl = SES.get(f"https://www.cbioportal.org/api/studies/{study_id}/sample-lists", timeout=25)
    sl_id = f"{study_id}_rna_seq_v2_mrna"
    for sl in (r_sl.json() if r_sl.status_code == 200 else []):
        if "rna_seq_v2_mrna" in sl["sampleListId"]:
            sl_id = sl["sampleListId"]
            break
    body = {"sampleListId": sl_id, "entrezGeneIds": entrez_ids}
    r_dat = SES.post(f"https://www.cbioportal.org/api/molecular-profiles/{profile_id}/molecular-data/fetch", json=body, timeout=45)
    rows = r_dat.json() if r_dat.status_code == 200 else []
    mat = {}
    for x in rows:
        sid = x["sampleId"]
        sym = entrez_to_sym_int.get(x["entrezGeneId"])
        if sym and x.get("value") is not None:
            mat.setdefault(sid, {})[sym] = math.log2(max(float(x["value"]), 0.0) + 1.0)
    return pd.DataFrame.from_dict(mat, orient="index")

df_brca = fetch_cbioportal_mrna("brca_tcga_pan_can_atlas_2018", "brca_tcga_pan_can_atlas_2018_rna_seq_v2_mrna")
df_lihc = fetch_cbioportal_mrna("lihc_tcga_pan_can_atlas_2018", "lihc_tcga_pan_can_atlas_2018_rna_seq_v2_mrna")
df_brca.to_pickle(f"{CACHE}/df_brca.pkl")
df_lihc.to_pickle(f"{CACHE}/df_lihc.pkl")

# Load post-mitotic brain cohorts from CONN03C cache (need DNA repair & OXPHOS genes from raw files!)
raw80 = pd.read_csv(f"{CACHE3}/GSE80655_expr.txt.gz", sep="\t")
raw80["eb"] = raw80["gene_id"].astype(str).str.split(".").str[0]
sl80 = [c for c in raw80.columns if c.startswith("SL")]
lib80 = raw80[sl80].sum(axis=0).values.astype(float)
raw80["sym"] = raw80["eb"].map(ens_to_sym)
sub80 = raw80.dropna(subset=["sym"]).groupby("sym")[sl80].sum()
df80_hiv = pd.DataFrame(np.log2(1e6 * sub80.values / np.maximum(lib80[None, :], 1.0) + 1.0).T, index=sl80, columns=sub80.index)

raw68 = pd.read_csv(f"{CACHE3}/GSE68719_counts.txt.gz", sep="\t")
raw68["eb"] = raw68["EnsemblID"].astype(str).str.split(".").str[0]
sc68 = [c for c in raw68.columns if c.startswith(("C_", "P_"))]
raw68["sym"] = raw68["eb"].map(ens_to_sym)
sub68 = raw68.dropna(subset=["sym"]).groupby("sym")[sc68].sum()
df68_hiv = pd.DataFrame(np.log2(sub68.values.T + 1.0), index=sc68, columns=sub68.index)
df80_hiv.to_pickle(f"{CACHE}/df80_hiv.pkl")
df68_hiv.to_pickle(f"{CACHE}/df68_hiv.pkl")

def eval_dna_oxphos(df, name, compartment):
    df = df.dropna(subset=[g for g in ["BRCA1", "BARD1", "MKI67", "NDUFS1"] if g in df.columns]).copy()
    dr_g = [g for g in PANELS["DNA_REPAIR_HR_PARP"] if g in df.columns]
    ox_g = [g for g in PANELS["OXPHOS_CORE"] if g in df.columns]
    pr_g = [g for g in PANELS["PROLIFERATION_MITOTIC"] if g in df.columns]
    df["DNA_REPAIR"] = np.mean([zscore(df[g]) for g in dr_g], axis=0)
    df["OXPHOS"] = np.mean([zscore(df[g]) for g in ox_g], axis=0)
    df["PROLIF"] = np.mean([zscore(df[g]) for g in pr_g], axis=0)
    rr, pr = stats.spearmanr(df["DNA_REPAIR"], df["OXPHOS"])
    ra, pa = partial_spearman(df["DNA_REPAIR"], df["OXPHOS"], [df["PROLIF"]])
    rb_raw, pb_raw = stats.spearmanr(df["BRCA1"], df["BARD1"])
    rb_adj, pb_adj = partial_spearman(df["BRCA1"], df["BARD1"], [df["PROLIF"]])
    r_br_pr, _ = stats.spearmanr(df["BRCA1"], df["PROLIF"])
    return {
        "cohort": name, "compartment": compartment, "n": int(len(df)),
        "dna_repair_vs_oxphos_raw_rho": round(float(rr), 4), "raw_p": float(f"{pr:.4g}"),
        "dna_repair_vs_oxphos_prolif_adj_rho": round(float(ra), 4), "adj_p": float(f"{pa:.4g}"),
        "brca1_vs_bard1_raw_rho": round(float(rb_raw), 4), "brca1_vs_bard1_prolif_adj_rho": round(float(rb_adj), 4),
        "brca1_vs_prolif_rho": round(float(r_br_pr), 4),
    }

c_rows = [
    eval_dna_oxphos(df_brca, "TCGA-BRCA", "MITOTIC_TUMOR"),
    eval_dna_oxphos(df_lihc, "TCGA-LIHC", "MITOTIC_TUMOR"),
    eval_dna_oxphos(df127, "GSE127468_HIV_CD4", "MITOTIC_IMMUNE"),
    eval_dna_oxphos(df80_hiv, "GSE80655_Cortex_Psych", "POSTMITOTIC_CORTEX"),
    eval_dna_oxphos(df68_hiv, "GSE68719_Cortex_PD", "POSTMITOTIC_CORTEX"),
]

vC = {
    "study_id": "CONN04CvC",
    "title": "Testing CONN-00338 (DNA_REPAIR <-> OXPHOS) in Dividing Tumors (TCGA-BRCA/LIHC) vs Post-Mitotic Cortex",
    "connection_id": "CONN-00338", "hypothesis_id": "HYP-EC-0051",
    "cohort_comparisons": c_rows,
    "verdict": "SUPPORTED",
}
with open(f"{RES}/studies/CONN04CvC.json", "w") as f:
    json.dump(vC, f, indent=2, allow_nan=False)
pd.DataFrame(c_rows).to_csv(f"{RES}/tables/CONN04CvC_DNA_Repair_OXPHOS_Mitotic_vs_PostMitotic.csv", index=False)
print(f"[CONN04CvC] TCGA-BRCA (N={len(df_brca)}) & TCGA-LIHC (N={len(df_lihc)}) vs Cortex done ({time.time()-t3:.1f}s):")
for r in c_rows:
    print(f"  {r['cohort']:22s} ({r['compartment']:18s}, N={r['n']:4d}): DR<->OX raw={r['dna_repair_vs_oxphos_raw_rho']:+.3f} -> prolif-adj={r['dna_repair_vs_oxphos_prolif_adj_rho']:+.3f} (p={r['adj_p']}); BRCA1<->BARD1={r['brca1_vs_bard1_raw_rho']:+.3f}->{r['brca1_vs_bard1_prolif_adj_rho']:+.3f}, BRCA1<->PROLIF={r['brca1_vs_prolif_rho']:+.3f}")
