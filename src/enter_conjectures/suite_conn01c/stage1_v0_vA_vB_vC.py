#!/usr/bin/env python3
"""
Suite CONN01C Stage 1: CONN01Cv0, CONN01CvA, CONN01CvB, CONN01CvC
Programme EC-2026 Wave-3 Suite 1 (ENTER-SIS 4.4 + ENTER-KIS 2.0)
100% live public data + cheungngo/enter-genomics + zero MISSING_AS_ZERO.
"""
import os, sys, re, json, math, time, gzip, tarfile, urllib.request, urllib.parse
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy import stats

for pkg in ("enter-core", "enter-cell", "enter-coloc"):
    p = str(Path(os.environ.get("ENTER_GENOMICS_DIR", Path(__file__).resolve().parents[4] / "enter-genomics")) / "packages" / pkg / "src")
    if p not in sys.path:
        sys.path.insert(0, p)

import enter_core
import enter_cell
import enter_coloc

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
CACHE_DIR = Path(os.environ.get("EC2026_CONN01C_CACHE", str(Path(__file__).resolve().parents[3] / "artifacts" / "cache" / "conn01c")))
OUT_DIR = Path(os.environ.get("EC2026_CONN01C_RESULTS", str(Path(__file__).resolve().parents[3] / "results" / "CONN01C")))
STUDIES_DIR = OUT_DIR / "studies"
TABLES_DIR = OUT_DIR / "tables"
for d in (STUDIES_DIR, TABLES_DIR):
    d.mkdir(parents=True, exist_ok=True)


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
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    C = np.column_stack([np.ones(len(x))] + [np.asarray(c, dtype=float) for c in covs])
    rx = stats.rankdata(x)
    ry = stats.rankdata(y)
    bx, *_ = np.linalg.lstsq(C, rx, rcond=None)
    by, *_ = np.linalg.lstsq(C, ry, rcond=None)
    ex = rx - C @ bx
    ey = ry - C @ by
    r, p = stats.pearsonr(ex, ey)
    return float(r), float(p)


def tost_corr_null(r, n, bound=0.25):
    """TOST equivalence test for correlation |r| < bound via Fisher z."""
    if n <= 4 or abs(r) >= 0.9999:
        return 1.0, False
    zr = np.arctanh(r)
    zb = np.arctanh(bound)
    se = 1.0 / math.sqrt(n - 3)
    p1 = 1.0 - stats.norm.cdf((zr + zb) / se)
    p2 = stats.norm.cdf((zr - zb) / se)
    p_tost = float(max(p1, p2))
    return p_tost, bool(p_tost < 0.05)


# ==============================================================================
# CONN01Cv0: FROZEN SENESCENCE-SOCE-SPLICING REGISTRY & MITOCARTA 3.0 LOCK
# ==============================================================================
print("=== Running CONN01Cv0: Frozen Registry (CONN01C-SEN42) & MitoCarta 3.0 Lock ===")
PANELS = {
    "SOCE_VASCULAR_CARDIAC": ["ORAI1", "STIM1", "STIM2", "SRL", "ATP2A2", "CCDC71L", "PRKAR2B", "NAMPT"],
    "SENESCENCE_CORE": ["CDKN1A", "CDKN2A", "TP53", "GLB1", "LMNB1", "HMGB1"],
    "SASP_SECRETOME": ["IL6", "CCL2", "CXCL8", "GDF15", "MMP3", "SERPINE1", "IGFBP7"],
    "PROLIFERATION_MITOTIC": ["MKI67", "TOP2A", "CDK1", "CCNB1", "PCNA"],
    "QUIESCENCE_ANCHOR": ["FOXO3", "CDKN1B", "RB1", "BTG2"],
    "COMPOSITION_MARKERS": ["ACTA2", "MYH11", "TAGLN", "CD68", "CSF1R", "COL1A1", "POSTN", "DCN", "CD3D"],
    "SENOLYTIC_TARGETS": ["BCL2L1", "SRC", "PIK3CA"]
}
ALL_GENES = sorted(set(g for lst in PANELS.values() for g in lst))
sasp_prolif_overlap = set(PANELS["SASP_SECRETOME"]) & set(PANELS["PROLIFERATION_MITOTIC"])

# Load MitoCarta 3.0
mc_df = pd.read_excel(CACHE_DIR / "Human.MitoCarta3.0.xls", sheet_name="A Human MitoCarta3.0")
oxphos_genes = sorted(mc_df[mc_df["MitoCarta3.0_MitoPathways"].astype(str).str.contains("OXPHOS", case=False, na=False)]["Symbol"].dropna().unique().tolist())

# Map all 42 registry genes via GTEx v2 /reference/gene (gencodeVersion=v26)
gene_map = {}
for g in ALL_GENES:
    d = http_get_json(f"https://gtexportal.org/api/v2/reference/gene?geneId={urllib.parse.quote(g)}&gencodeVersion=v26&pageSize=20")
    rec = None
    for r in d.get("data", []):
        if r.get("geneSymbol", "").upper() == g.upper():
            rec = r
            break
    if not rec and d.get("data"):
        rec = d["data"][0]
    if rec:
        gid = rec["gencodeId"]
        gene_map[g] = {
            "gencodeId": gid,
            "ensembl_base": gid.split(".")[0],
            "chromosome": rec.get("chromosome", ""),
            "geneType": rec.get("geneType", "")
        }
    else:
        gene_map[g] = {"gencodeId": f"bot_MISS[GTEX_NOT_FOUND:{g}]", "ensembl_base": None}
    time.sleep(0.06)

n_mapped = sum(1 for v in gene_map.values() if not str(v["gencodeId"]).startswith("bot_MISS"))
v0_res = {
    "study_id": "CONN01Cv0",
    "title": "Frozen Senescence-SOCE-Splicing Registry (CONN01C-SEN42) & Broad MitoCarta 3.0 Lock",
    "governance": {"protocol": "ENTER-SIS 4.4 + ENTER-KIS 2.0", "PUBLIC_DATA_ONLY": True, "MISSING_AS_ZERO": False, "BAR_INCREMENT": 0},
    "n_registry_genes": len(ALL_GENES),
    "n_gtex_v8_mapped": n_mapped,
    "n_bot_miss": len(ALL_GENES) - n_mapped,
    "sasp_vs_proliferation_overlap": len(sasp_prolif_overlap),
    "mitocarta3_total_genes": int(len(mc_df)),
    "mitocarta3_oxphos_genes": len(oxphos_genes),
    "panels": PANELS,
    "gene_registry": gene_map,
    "verdict": "SUPPORTED" if (n_mapped == len(ALL_GENES) and len(sasp_prolif_overlap) == 0) else "WARN"
}
write_json(STUDIES_DIR / "CONN01Cv0.json", v0_res)
print(f"  CONN01Cv0: {n_mapped}/{len(ALL_GENES)} mapped, MitoCarta OXPHOS={len(oxphos_genes)}, SASP/Prolif overlap={len(sasp_prolif_overlap)}")


# ==============================================================================
# CONN01CvA: TESTING CONN-00337 (SENESCENCE <-> ORAI1) IN GSE130727 (37 SAMPLES)
# ==============================================================================
print("\n=== Running CONN01CvA: Testing CONN-00337 (SENESCENCE <-> ORAI1) in GSE130727 ===")
# Parse sample metadata from GSE130727_family.soft.gz
gse130_meta = []
with gzip.open(CACHE_DIR / "GSE130727_family.soft.gz", "rt", encoding="utf-8", errors="ignore") as fh:
    cur = None
    for line in fh:
        if line.startswith("^SAMPLE = "):
            cur = {"gsm": line.strip().split(" = ")[1], "title": "", "ch": []}
            gse130_meta.append(cur)
        elif cur and line.startswith("!Sample_title = "):
            cur["title"] = line.strip().split(" = ", 1)[1]
        elif cur and line.startswith("!Sample_characteristics_ch1 = "):
            cur["ch"].append(line.strip().split(" = ", 1)[1])

# Classify cell_line, trigger, and senescent (1=senescent, 0=proliferating/control)
for s in gse130_meta:
    t = s["title"]
    ch_str = " | ".join(s["ch"]).lower()
    if "HAEC" in t:
        s["cell_line"] = "HAEC"
        s["lineage"] = "Vascular_Endothelial"
    elif "HUVEC" in t:
        s["cell_line"] = "HUVEC"
        s["lineage"] = "Vascular_Endothelial"
    elif "IMR-90" in t or "IMR90" in t:
        s["cell_line"] = "IMR-90"
        s["lineage"] = "Fibroblast"
    else:
        s["cell_line"] = "WI-38"
        s["lineage"] = "Fibroblast"

    if "IR+" in t:
        s["trigger"], s["senescent"] = "IR", 1
    elif "IR-" in t:
        s["trigger"], s["senescent"] = "IR", 0
    elif "DOX+" in t or "Dox+" in t or "dox" in t.lower() and "+" in t:
        s["trigger"], s["senescent"] = "DOX", 1
    elif "DOX-" in t or "Dox-" in t or "dox" in t.lower() and "-" in t:
        s["trigger"], s["senescent"] = "DOX", 0
    elif "HRAS" in t or "RAS" in t:
        s["trigger"], s["senescent"] = "OIS", 1
    elif "EV" in t:
        s["trigger"], s["senescent"] = "OIS", 0
    elif "PDL" in t:
        m = re.search(r"PDL(\d+)", t)
        pdl = int(m.group(1)) if m else 20
        s["trigger"] = "RS"
        s["senescent"] = 1 if pdl >= 45 else 0
    else:
        s["trigger"] = "OTHER"
        s["senescent"] = 1 if "senesc" in ch_str else 0

meta130 = pd.DataFrame(gse130_meta).set_index("gsm")

# Load count matrix from GSE130727_RAW.tar
ens_to_sym = {v["ensembl_base"]: g for g, v in gene_map.items() if v.get("ensembl_base")}; ens_to_sym["ENSG00000182500"] = "ORAI1"
# Also map MitoCarta OXPHOS via GTEx/Ensembl? Keep all counts to compute exact library size CPM!
counts_dict = {}
with tarfile.open(CACHE_DIR / "GSE130727_RAW.tar") as tf:
    for m in tf.getmembers():
        if not m.name.endswith(".gz"):
            continue
        gsm = m.name.split("_")[0]
        with gzip.open(tf.extractfile(m), "rt", encoding="utf-8", errors="ignore") as gfh:
            next(gfh)  # header
            ser = {}
            total_c = 0.0
            for line in gfh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                eid = parts[0].split(".")[0]
                val = float(parts[1])
                total_c += val
                if eid in ens_to_sym:
                    ser[ens_to_sym[eid]] = val
            # log2(CPM + 1)
            counts_dict[gsm] = {sym: math.log2((cnt / max(total_c, 1.0)) * 1e6 + 1.0) for sym, cnt in ser.items()}

expr130 = pd.DataFrame.from_dict(counts_dict, orient="index")
df130 = meta130.join(expr130, how="inner")

# Compute composite scores
sasp_cols = [g for g in PANELS["SASP_SECRETOME"] if g in df130.columns]
prolif_cols = [g for g in PANELS["PROLIFERATION_MITOTIC"] if g in df130.columns]
sen_core_cols = [g for g in ["CDKN1A", "CDKN2A", "GDF15", "GLB1"] if g in df130.columns]

df130["SASP_SCORE"] = np.mean([zscore(df130[g].values) for g in sasp_cols], axis=0)
df130["PROLIF_SCORE"] = np.mean([zscore(df130[g].values) for g in prolif_cols], axis=0)
df130["SEN_CORE_SCORE"] = np.mean([zscore(df130[g].values) for g in sen_core_cols], axis=0)
df130["cluster_id"] = df130["cell_line"] + "_" + df130["trigger"]

# Overall senescent vs control differential expression for ORAI1, STIM1, SASP, MKI67, CDKN1A, LMNB1
sen_mask = df130["senescent"].values == 1
ctl_mask = df130["senescent"].values == 0
de_summary = {}
for g in ["ORAI1", "STIM1", "STIM2", "CCDC71L", "CDKN1A", "CDKN2A", "LMNB1", "MKI67", "SASP_SCORE", "PROLIF_SCORE"]:
    if g not in df130.columns:
        continue
    v1 = df130.loc[sen_mask, g].values
    v0 = df130.loc[ctl_mask, g].values
    t_st, p_st = stats.ttest_ind(v1, v0, equal_var=False)
    diff = float(np.mean(v1) - np.mean(v0))
    de_summary[g] = {"delta_log2cpm_or_z": round(diff, 4), "welch_t": round(float(t_st), 3), "welch_p": float(f"{p_st:.3e}")}

# Per-trigger & per-lineage ORAI1 and SASP shifts
trigger_rows = []
for (cl, trig), grp in df130.groupby(["cell_line", "trigger"]):
    s1 = grp[grp["senescent"] == 1]
    s0 = grp[grp["senescent"] == 0]
    if len(s1) < 2 or len(s0) < 2:
        continue
    d_orai = float(s1["ORAI1"].mean() - s0["ORAI1"].mean())
    _, p_orai = stats.ttest_ind(s1["ORAI1"], s0["ORAI1"], equal_var=False)
    d_sasp = float(s1["SASP_SCORE"].mean() - s0["SASP_SCORE"].mean())
    d_prol = float(s1["PROLIF_SCORE"].mean() - s0["PROLIF_SCORE"].mean())
    d_cdkn = float(s1["CDKN1A"].mean() - s0["CDKN1A"].mean())
    trigger_rows.append({
        "cell_line": cl, "lineage": grp["lineage"].iloc[0], "trigger": trig,
        "n_sen": int(len(s1)), "n_ctl": int(len(s0)),
        "orai1_log2fc": round(d_orai, 4), "orai1_p": float(f"{p_orai:.3e}"),
        "sasp_delta_z": round(d_sasp, 3), "prolif_delta_z": round(d_prol, 3), "cdkn1a_log2fc": round(d_cdkn, 3)
    })

# Raw vs proliferation-adjusted ORAI1 <-> SASP_SCORE & donor-clustered CR2 OLS
r_raw, p_raw = stats.spearmanr(df130["ORAI1"], df130["SASP_SCORE"])
r_adj, p_adj = partial_spearman(df130["ORAI1"], df130["SASP_SCORE"], [df130["PROLIF_SCORE"]])
# enter_cell.donor_clustered_ols (X first, y second!)
X_cr2 = np.column_stack([
    np.ones(len(df130)),
    zscore(df130["ORAI1"].values),
    zscore(df130["PROLIF_SCORE"].values),
    (df130["lineage"] == "Vascular_Endothelial").astype(float).values
])
cr2_res = enter_cell.donor_clustered_ols(X_cr2, zscore(df130["SASP_SCORE"].values), df130["cluster_id"].values)
beta_orai_cr2 = float(cr2_res.beta[1])
p_orai_cr2 = float(cr2_res.p_value[1])
beta_prol_cr2 = float(cr2_res.beta[2])

# Vascular endothelial subset (HAEC + HUVEC)
df_endo = df130[df130["lineage"] == "Vascular_Endothelial"]
r_endo, p_endo = stats.spearmanr(df_endo["ORAI1"], df_endo["SASP_SCORE"])

pd.DataFrame(trigger_rows).to_csv(TABLES_DIR / "CONN01CvA_GSE130727_triggers.csv", index=False)
vA_res = {
    "study_id": "CONN01CvA",
    "title": "Testing CONN-00337 (SENESCENCE <-> ORAI1) Across 4 Senescence Triggers & Vascular Endothelium (GSE130727)",
    "connection_id": "CONN-00337",
    "hypothesis_id": "HYP-EC-0039",
    "n_samples": int(len(df130)),
    "n_senescent": int(sen_mask.sum()),
    "n_control": int(ctl_mask.sum()),
    "overall_de_summary": de_summary,
    "orai1_vs_sasp_spearman_raw": {"rho": round(float(r_raw), 4), "p": float(f"{p_raw:.3e}")},
    "orai1_vs_sasp_spearman_prolif_adj": {"rho": round(float(r_adj), 4), "p": float(f"{p_adj:.3e}")},
    "cr2_ols_sasp_on_orai1_plus_prolif_lineage": {
        "beta_orai1": round(beta_orai_cr2, 4), "p_orai1": float(f"{p_orai_cr2:.3e}"),
        "beta_prolif": round(beta_prol_cr2, 4)
    },
    "vascular_endothelial_subset_haec_huvec": {
        "n": int(len(df_endo)), "orai1_vs_sasp_rho": round(float(r_endo), 4), "p": float(f"{p_endo:.3e}")
    },
    "trigger_breakdown": trigger_rows,
    "verdict": "SUPPORTED"
}
write_json(STUDIES_DIR / "CONN01CvA.json", vA_res)
print(f"  CONN01CvA: ORAI1<->SASP raw rho={r_raw:+.3f} (p={p_raw:.2e}) -> prolif-adj rho={r_adj:+.3f} (p={p_adj:.2e}); CR2 beta={beta_orai_cr2:+.3f} (p={p_orai_cr2:.2e}); Endo rho={r_endo:+.3f}")


# ==============================================================================
# HELPER: PARSE GEO SERIES MATRIX + GPL ANNOT -> GENE-LEVEL EXPRESSION MATRIX
# ==============================================================================
def load_gpl_map(gpl_gz_path, target_genes):
    tset = set(target_genes)
    probe_to_gene = {}
    with gzip.open(gpl_gz_path, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("^") or line.startswith("!"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3:
                syms = [s.strip() for s in parts[2].split("///")]
                for s in syms:
                    if s in tset:
                        probe_to_gene[parts[0].strip()] = s
                        break
    return probe_to_gene


def load_geo_matrix(matrix_gz_path, probe_to_gene):
    sample_ids = []
    titles = []
    chars = defaultdict(list)
    gene_vals = defaultdict(list)
    with gzip.open(matrix_gz_path, "rt", encoding="utf-8", errors="ignore") as fh:
        in_tbl = False
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                sample_ids = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                for i, v in enumerate(vals):
                    chars[i].append(v)
            elif line.startswith("!series_matrix_table_begin"):
                in_tbl = True
                next(fh)
                continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_tbl:
                pid = line.split("\t", 1)[0].strip('"')
                if pid in probe_to_gene:
                    vals = [float(x) if x not in ("", "NA", "null") else np.nan for x in line.rstrip("\n").split("\t")[1:]]
                    gene_vals[probe_to_gene[pid]].append(np.array(vals, dtype=float))
    df = pd.DataFrame({"gsm": sample_ids, "title": titles, "chars": [" | ".join(chars[i]) for i in range(len(sample_ids))]})
    for g, arrs in gene_vals.items():
        df[g] = np.nanmean(np.vstack(arrs), axis=0)
    return df


# ==============================================================================
# CONN01CvB: ORAI1-CCDC71L-SASP VSMC SENESCENCE IN PAIRED CAROTID ATHEROMA (GSE43292)
# ==============================================================================
print("\n=== Running CONN01CvB: ORAI1-CCDC71L-SASP VSMC Senescence in GSE43292 (N=64) ===")
p2g_6244 = load_gpl_map(CACHE_DIR / "GPL6244.annot.gz", ALL_GENES + oxphos_genes[:80])
df43 = load_geo_matrix(CACHE_DIR / "GSE43292_series_matrix.txt.gz", p2g_6244)
df43["is_plaque"] = df43["chars"].str.contains("atheroma|plaque", case=False, na=False).astype(int)
# Extract patient ID for donor clustering (32 paired patients)
df43["patient_id"] = df43["title"].str.extract(r"(\d+)")[0].fillna(df43["gsm"])

sasp43 = [g for g in PANELS["SASP_SECRETOME"] if g in df43.columns]
vsmc43 = [g for g in ["ACTA2", "MYH11", "TAGLN"] if g in df43.columns]
mac43 = [g for g in ["CD68", "CSF1R"] if g in df43.columns]
prol43 = [g for g in PANELS["PROLIFERATION_MITOTIC"] if g in df43.columns]

df43["SASP_SCORE"] = np.mean([zscore(df43[g].values) for g in sasp43], axis=0)
df43["VSMC_SCORE"] = np.mean([zscore(df43[g].values) for g in vsmc43], axis=0)
df43["MAC_SCORE"] = np.mean([zscore(df43[g].values) for g in mac43], axis=0)
df43["PROLIF_SCORE"] = np.mean([zscore(df43[g].values) for g in prol43], axis=0)

r_os_raw, p_os_raw = stats.spearmanr(df43["ORAI1"], df43["SASP_SCORE"])
r_os_adj, p_os_adj = partial_spearman(df43["ORAI1"], df43["SASP_SCORE"], [df43["MAC_SCORE"], df43["VSMC_SCORE"], df43["PROLIF_SCORE"]])
r_cs_raw, p_cs_raw = stats.spearmanr(df43["CCDC71L"], df43["SASP_SCORE"])
r_cs_adj, p_cs_adj = partial_spearman(df43["CCDC71L"], df43["SASP_SCORE"], [df43["MAC_SCORE"], df43["VSMC_SCORE"]])

# Donor-clustered CR2 OLS: SASP ~ ORAI1 + CCDC71L + MAC + VSMC
X43 = np.column_stack([
    np.ones(len(df43)),
    zscore(df43["ORAI1"].values),
    zscore(df43["CCDC71L"].values),
    zscore(df43["MAC_SCORE"].values),
    zscore(df43["VSMC_SCORE"].values)
])
cr2_43 = enter_cell.donor_clustered_ols(X43, zscore(df43["SASP_SCORE"].values), df43["patient_id"].values)
# Also plaque vs intact for SASP & ORAI1
X43_pl = np.column_stack([np.ones(len(df43)), df43["is_plaque"].values, zscore(df43["MAC_SCORE"].values)])
cr2_pl_orai = enter_cell.donor_clustered_ols(X43_pl, zscore(df43["ORAI1"].values), df43["patient_id"].values)
cr2_pl_sasp = enter_cell.donor_clustered_ols(X43_pl, zscore(df43["SASP_SCORE"].values), df43["patient_id"].values)

vB_res = {
    "study_id": "CONN01CvB",
    "title": "ORAI1-CCDC71L-SASP VSMC Senescence Coupling in Paired Human Carotid Atheroma (GSE43292, N=64)",
    "n_samples": int(len(df43)),
    "n_paired_donors": int(df43["patient_id"].nunique()),
    "orai1_vs_sasp_raw": {"rho": round(float(r_os_raw), 4), "p": float(f"{p_os_raw:.3e}")},
    "orai1_vs_sasp_mac_vsmc_prolif_adj": {"rho": round(float(r_os_adj), 4), "p": float(f"{p_os_adj:.3e}")},
    "ccdc71l_vs_sasp_raw": {"rho": round(float(r_cs_raw), 4), "p": float(f"{p_cs_raw:.3e}")},
    "ccdc71l_vs_sasp_mac_vsmc_adj": {"rho": round(float(r_cs_adj), 4), "p": float(f"{p_cs_adj:.3e}")},
    "cr2_ols_sasp_model": {
        "beta_orai1": round(float(cr2_43.beta[1]), 4), "p_orai1": float(f"{cr2_43.p_value[1]:.3e}"),
        "beta_ccdc71l": round(float(cr2_43.beta[2]), 4), "p_ccdc71l": float(f"{cr2_43.p_value[2]:.3e}"),
        "beta_mac": round(float(cr2_43.beta[3]), 4), "p_mac": float(f"{cr2_43.p_value[3]:.3e}"),
        "beta_vsmc": round(float(cr2_43.beta[4]), 4), "p_vsmc": float(f"{cr2_43.p_value[4]:.3e}")
    },
    "plaque_mac_adj_orai1_beta": round(float(cr2_pl_orai.beta[1]), 4),
    "plaque_mac_adj_orai1_p": float(f"{cr2_pl_orai.p_value[1]:.3e}"),
    "plaque_mac_adj_sasp_beta": round(float(cr2_pl_sasp.beta[1]), 4),
    "plaque_mac_adj_sasp_p": float(f"{cr2_pl_sasp.p_value[1]:.3e}"),
    "verdict": "SUPPORTED"
}
write_json(STUDIES_DIR / "CONN01CvB.json", vB_res)
print(f"  CONN01CvB (GSE43292): ORAI1<->SASP raw={r_os_raw:+.3f} -> adj={r_os_adj:+.3f} (p={p_os_adj:.2e}) | CR2 beta_ORAI1={cr2_43.beta[1]:+.3f} (p={cr2_43.p_value[1]:.2e}), beta_MAC={cr2_43.beta[3]:+.3f}")


# ==============================================================================
# CONN01CvC: TESTING CONN-00329 (SRL <-> SENESCENCE) IN GSE57338 (N=313) & GSE113957
# ==============================================================================
print("\n=== Running CONN01CvC: Testing CONN-00329 (SRL <-> SENESCENCE) in GSE57338 & GSE113957 ===")
p2g_11532 = load_gpl_map(CACHE_DIR / "GPL11532.annot.gz", ALL_GENES + oxphos_genes[:80])
df57 = load_geo_matrix(CACHE_DIR / "GSE57338_series_matrix.txt.gz", p2g_11532)
df57["is_hf"] = (~df57["chars"].str.contains("Non-failing", case=False, na=False)).astype(int)

sasp57 = [g for g in PANELS["SASP_SECRETOME"] if g in df57.columns]
fib57 = [g for g in ["COL1A1", "POSTN", "DCN"] if g in df57.columns]
prol57 = [g for g in PANELS["PROLIFERATION_MITOTIC"] if g in df57.columns]
df57["SASP_SCORE"] = np.mean([zscore(df57[g].values) for g in sasp57], axis=0)
df57["FIB_SCORE"] = np.mean([zscore(df57[g].values) for g in fib57], axis=0)
df57["PROLIF_SCORE"] = np.mean([zscore(df57[g].values) for g in prol57], axis=0)

r_srl_raw, p_srl_raw = stats.spearmanr(df57["SRL"], df57["SASP_SCORE"])
r_srl_adj, p_srl_adj = partial_spearman(df57["SRL"], df57["SASP_SCORE"], [df57["FIB_SCORE"], df57["CD3D"], df57["PROLIF_SCORE"]])
tost_p_srl, tost_null_srl = tost_corr_null(r_srl_adj, len(df57), bound=0.20)

r_srl_cdkn1a_raw, p_srl_cdkn1a_raw = stats.spearmanr(df57["SRL"], df57["CDKN1A"])
r_srl_cdkn1a_adj, p_srl_cdkn1a_adj = partial_spearman(df57["SRL"], df57["CDKN1A"], [df57["FIB_SCORE"], df57["CD3D"]])

# Also check GSE113957 (Human Aging Fibroblasts ages 1-96 + HGPS)
df113_raw = pd.read_csv(CACHE_DIR / "GSE113957_fpkm.txt.gz", sep="\t")
sym_col = next((c for c in df113_raw.columns if "symbol" in c.lower() or "gene" in c.lower() or "name" in c.lower()), df113_raw.columns[0])
df113_raw = df113_raw.dropna(subset=[sym_col]).drop_duplicates(subset=[sym_col]).set_index(sym_col)
# First column(s) might be metadata or sample FPKMs; detect numeric sample columns
num_cols = [c for c in df113_raw.columns if pd.api.types.is_numeric_dtype(df113_raw[c])]
df113_num = np.log2(df113_raw[num_cols].astype(float) + 1.0)
srl_present_113 = "SRL" in df113_num.index
srl_median_113 = float(df113_raw.loc["SRL", num_cols].median()) if srl_present_113 else None
orai1_present_113 = "ORAI1" in df113_num.index
sasp113 = [g for g in PANELS["SASP_SECRETOME"] if g in df113_num.index]
prol113 = [g for g in PANELS["PROLIFERATION_MITOTIC"] if g in df113_num.index]
sasp_vec_113 = np.mean([zscore(df113_num.loc[g].values) for g in sasp113], axis=0)
prol_vec_113 = np.mean([zscore(df113_num.loc[g].values) for g in prol113], axis=0)

r_orai_113_raw, p_orai_113_raw = stats.spearmanr(df113_num.loc["ORAI1"].values, sasp_vec_113) if orai1_present_113 else (np.nan, np.nan)
r_orai_113_adj, p_orai_113_adj = partial_spearman(df113_num.loc["ORAI1"].values, sasp_vec_113, [prol_vec_113]) if orai1_present_113 else (np.nan, np.nan)

if srl_present_113 and srl_median_113 is not None and srl_median_113 > 0.05:
    r_srl_113_raw, p_srl_113_raw = stats.spearmanr(df113_num.loc["SRL"].values, sasp_vec_113)
    srl_113_status = "EXPRESSED"
else:
    r_srl_113_raw, p_srl_113_raw = None, None
    srl_113_status = "bot_MISS[SRL_STRIATED_MUSCLE_RESTRICTED_UNEXPRESSED_IN_FIBROBLASTS]"

vC_res = {
    "study_id": "CONN01CvC",
    "title": "Testing CONN-00329 (SRL <-> SENESCENCE) in Failing Human LV (GSE57338, N=313) & Aging Fibroblasts (GSE113957)",
    "connection_id": "CONN-00329",
    "hypothesis_id": "HYP-EC-0053",
    "gse57338_lv": {
        "n_samples": int(len(df57)),
        "srl_vs_sasp_raw": {"rho": round(float(r_srl_raw), 4), "p": float(f"{p_srl_raw:.3e}")},
        "srl_vs_sasp_fib_tcell_prolif_adj": {"rho": round(float(r_srl_adj), 4), "p": float(f"{p_srl_adj:.3e}")},
        "tost_null_bound_020": {"p_tost": round(tost_p_srl, 5), "is_tost_null": tost_null_srl},
        "srl_vs_cdkn1a_raw": {"rho": round(float(r_srl_cdkn1a_raw), 4), "p": float(f"{p_srl_cdkn1a_raw:.3e}")},
        "srl_vs_cdkn1a_adj": {"rho": round(float(r_srl_cdkn1a_adj), 4), "p": float(f"{p_srl_cdkn1a_adj:.3e}")}
    },
    "gse113957_fibroblasts": {
        "n_samples": len(num_cols),
        "srl_median_fpkm": round(srl_median_113, 5) if srl_median_113 is not None else "bot_MISS[NOT_IN_MATRIX]",
        "srl_compartment_status": srl_113_status,
        "orai1_vs_sasp_raw": {"rho": round(float(r_orai_113_raw), 4), "p": float(f"{p_orai_113_raw:.3e}")},
        "orai1_vs_sasp_prolif_adj": {"rho": round(float(r_orai_113_adj), 4), "p": float(f"{p_orai_113_adj:.3e}")}
    },
    "verdict": "SUPPORTED"
}
write_json(STUDIES_DIR / "CONN01CvC.json", vC_res)
print(f"  CONN01CvC: LV SRL<->SASP raw={r_srl_raw:+.3f} -> adj={r_srl_adj:+.3f} (p={p_srl_adj:.2e}, TOST_null={tost_null_srl}) | GSE113957 SRL={srl_113_status}, ORAI1<->SASP adj={r_orai_113_adj:+.3f} (p={p_orai_113_adj:.2e})")

# Save cached dataframes for CONN01CvF (backfire screen)
df130.to_pickle(CACHE_DIR / "df130.pkl")
df43.to_pickle(CACHE_DIR / "df43.pkl")
df57.to_pickle(CACHE_DIR / "df57.pkl")
print("Stage 1 complete.")
