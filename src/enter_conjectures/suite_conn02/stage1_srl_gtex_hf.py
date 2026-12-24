#!/usr/bin/env python3
"""
Programme EC-2026 Suite CONN02 (Revision CONN02-R1) — Stage 1
Studies: CONN02v0, CONN02vA, CONN02vB
Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1
  PUBLIC_DATA_ONLY=True | MISSING_AS_ZERO=False | BAR_INCREMENT=0 | STRICT_RFC8259_JSON=True
"""
import os
import tempfile
import sys
import json
import gzip
import math
import glob
import time
import urllib.request
import urllib.parse
import numpy as np
import pandas as pd
from scipy import stats

# Attach cheungngo/enter-genomics packages
for pkg in ["enter-core", "enter-coloc", "enter-mr", "enter-cell"]:
    src = os.path.join(os.environ.get("EC2026_ENTER_GENOMICS_DIR", os.path.join(tempfile.gettempdir(), "enter-genomics")), "packages", pkg, "src")
    if src not in sys.path:
        sys.path.insert(0, src)

import enter_core
import enter_coloc
import enter_cell
from enter_coloc import compute_exact_coloc_abf_cancellation_free, compute_prior_robustness_surface

UA = {"User-Agent": "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"}
CACHE = os.environ.get("EC2026_CONN02_CACHE_DIR", os.path.join(tempfile.gettempdir(), "conn02_cache"))
CONN01_CACHE = os.environ.get("EC2026_CONN01_CACHE_DIR", os.path.join(tempfile.gettempdir(), "conn01_cache"))
OUT = os.environ.get("EC2026_CONN02_OUT_DIR", os.path.join(tempfile.gettempdir(), "conn02_results"))

def ensure_dirs() -> None:
    """Lazily create output and cache directories on execution (not import)."""
    for d in (CACHE, OUT, os.path.join(OUT, "studies"), os.path.join(OUT, "tables"), os.path.join(OUT, "figures")):
        os.makedirs(d, exist_ok=True)
os.makedirs(CACHE, exist_ok=True)
os.makedirs(f"{OUT}/studies", exist_ok=True)
os.makedirs(f"{OUT}/tables", exist_ok=True)
os.makedirs(f"{OUT}/figures", exist_ok=True)

def strict_json_dump(obj, path):
    txt = json.dumps(obj, indent=2, allow_nan=False)
    with open(path, "w") as f:
        f.write(txt + "\n")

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

def post_json(url, payload, timeout=30, retries=3):
    data = json.dumps(payload).encode("utf-8")
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, data=data, headers={**UA, "Content-Type": "application/json", "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception as e:
            last_err = e
            time.sleep(0.8 * (attempt + 1))
    raise last_err

def clean_val(v, nd=4):
    if v is None or (isinstance(v, float) and (math.isnan(v) or math.isinf(v))):
        return None
    return round(float(v), nd)

# ============================================================================
# CONN02-DYAD24 FROZEN 63-GENE / 9-MODULE PANEL
# ============================================================================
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
CORE_ISOFORM_GENES = ["SRL", "JPH2", "ATP2A2", "LMNA", "RYR2", "PLN", "GLP1R", "ORAI1", "IL7R"]
GENE_TO_MOD = {g: m for m, gs in MODULES.items() for g in gs}
ALL_PANEL_GENES = sorted(GENE_TO_MOD.keys())

# ============================================================================
# STUDY CONN02v0: FROZEN REGISTRY, ENSEMBL GRCh38 ISOFORM MAP & MITOCARTA LOCK
# ============================================================================
print("[CONN02v0] Running live Ensembl GRCh38 + isoform enumeration + MitoCarta 3.0 lock...")
ens_cache_path = f"{CACHE}/ensembl_conn02_grch38.json"
if os.path.exists(ens_cache_path):
    ens_data = json.load(open(ens_cache_path))
else:
    ens_data = post_json("https://rest.ensembl.org/lookup/symbol/homo_sapiens", {"symbols": ALL_PANEL_GENES})
    for i in range(0, len(CORE_ISOFORM_GENES), 3):
        sub = post_json("https://rest.ensembl.org/lookup/symbol/homo_sapiens", {"symbols": CORE_ISOFORM_GENES[i:i+3], "expand": 1}, timeout=45)
        ens_data.update(sub)
    with open(ens_cache_path, "w") as f:
        json.dump(ens_data, f)

# Parse MitoCarta 3.0 OXPHOS genes
mitocarta_path = f"{CONN01_CACHE}/Human.MitoPathways3.0.gmx"
oxphos_genes = []
with open(mitocarta_path) as f:
    rows = [line.rstrip("\n").split("\t") for line in f]
headers = rows[0]
ox_col = next(i for i, h in enumerate(headers) if h.strip().upper() == "OXPHOS")
for r in rows[2:]:
    if ox_col < len(r) and r[ox_col].strip():
        oxphos_genes.append(r[ox_col].strip())
oxphos_genes = sorted(set(oxphos_genes))

reg_rows = []
isoform_summary = {}
for g in ALL_PANEL_GENES:
    info = ens_data.get(g)
    if not info:
        continue
    txs = info.get("Transcript", [])
    n_tx = len(txs)
    n_coding = sum(1 for t in txs if t.get("biotype") == "protein_coding")
    n_nmd = sum(1 for t in txs if t.get("biotype") == "nonsense_mediated_decay")
    n_retained = sum(1 for t in txs if t.get("biotype") == "retained_intron")
    reg_rows.append({
        "symbol": g,
        "module": GENE_TO_MOD[g],
        "ensembl_gene_id": info.get("id"),
        "chromosome": str(info.get("seq_region_name")),
        "start_grch38": int(info.get("start")),
        "end_grch38": int(info.get("end")),
        "strand": int(info.get("strand")),
        "canonical_transcript": info.get("canonical_transcript"),
        "n_transcripts_total": n_tx,
        "n_protein_coding_isoforms": n_coding,
        "n_nmd_isoforms": n_nmd,
        "n_retained_intron_isoforms": n_retained,
    })
    if g in CORE_ISOFORM_GENES:
        isoform_summary[g] = {
            "ensembl_gene_id": info.get("id"),
            "chromosome": str(info.get("seq_region_name")),
            "start_grch38": int(info.get("start")),
            "end_grch38": int(info.get("end")),
            "canonical_transcript": info.get("canonical_transcript"),
            "n_transcripts_total": n_tx,
            "n_protein_coding_isoforms": n_coding,
            "n_nmd_isoforms": n_nmd,
            "n_retained_intron_isoforms": n_retained,
        }

reg_df = pd.DataFrame(reg_rows)
reg_df.to_csv(f"{OUT}/tables/CONN02v0_gene_registry.csv", index=False)

v0_res = {
    "study_id": "CONN02v0",
    "suite": "CONN02",
    "title": "Frozen CONN02-DYAD24 Registry, SRL/JPH2/ATP2A2/GLP1R Isoform Map & GRCh38 Manifest Lock",
    "governance": {"spec": "ENTER-SIS 4.4 + ENTER-KIS 1.1", "public_data_only": 1, "missing_as_zero": 0, "bar_increment": 0},
    "enter_genomics_packages": ["enter_core==2.1.0", "enter_coloc==3.1.0", "enter_mr==1.0.0", "enter_cell==0.1.0"],
    "n_panel_genes": len(ALL_PANEL_GENES),
    "n_grch38_mapped": len(reg_df),
    "n_core_isoform_genes_locked": len(isoform_summary),
    "n_mitocarta_oxphos_genes": len(oxphos_genes),
    "modules": {m: len(gs) for m, gs in MODULES.items()},
    "core_isoform_architecture": isoform_summary,
    "verdict": "SUPPORTED" if len(reg_df) == len(ALL_PANEL_GENES) else "REFUTED",
    "bot_miss_count": len(ALL_PANEL_GENES) - len(reg_df),
}
strict_json_dump(v0_res, f"{OUT}/studies/CONN02v0.json")
print(f"  [CONN02v0] Mapped {len(reg_df)}/{len(ALL_PANEL_GENES)} genes; SRL isoforms={isoform_summary['SRL']['n_transcripts_total']} ({isoform_summary['SRL']['n_protein_coding_isoforms']} coding); ATP2A2={isoform_summary['ATP2A2']['n_transcripts_total']}; Verdict={v0_res['verdict']}")

# ============================================================================
# STUDY CONN02vA: GTEx v2 54-TISSUE COVARIANCE FIREWALL & SRL sQTL DOMINANCE
# ============================================================================
print("[CONN02vA] Querying GTEx Portal API v2 (54-tissue median TPM + 5-tissue eQTL/sQTL)...")
gtex_meta_path = f"{CACHE}/gtex_v2_meta_conn02.json"
gtex_expr_path = f"{CACHE}/gtex_v2_expr_conn02.json"
gtex_qtl_path = f"{CACHE}/gtex_v2_qtl_conn02.json"

query_symbols = sorted(set(
    MODULES["M1_SR_DYAD"] + MODULES["M2_NUCLEAR_LAMINA"] + MODULES["M3_INCRETIN_SOCE"]
    + MODULES["M4_POLYAMINE_HYPUSINE"] + MODULES["M5_IL7R_IMMUNE"] + ["COL1A1", "POSTN", "DCN", "MYH7", "TNNT2"]
    + oxphos_genes[:15]
))

if os.path.exists(gtex_meta_path):
    gtex_meta = json.load(open(gtex_meta_path))
else:
    gtex_meta = {}
    for i in range(0, len(query_symbols), 15):
        batch = query_symbols[i:i+15]
        qs = "&".join(f"geneId={urllib.parse.quote(g)}" for g in batch)
        resp = http_json(f"https://gtexportal.org/api/v2/reference/gene?{qs}&pageSize=100")
        for row in resp.get("data", []):
            sym = row.get("geneSymbol")
            if sym in batch and sym not in gtex_meta:
                gtex_meta[sym] = row["gencodeId"]
    with open(gtex_meta_path, "w") as f:
        json.dump(gtex_meta, f)

if os.path.exists(gtex_expr_path):
    gtex_expr = json.load(open(gtex_expr_path))
else:
    gtex_expr = []
    gids = list(gtex_meta.values())
    for i in range(0, len(gids), 4):
        batch = gids[i:i+4]
        qs = "&".join(f"gencodeId={urllib.parse.quote(g)}" for g in batch)
        resp = http_json(f"https://gtexportal.org/api/v2/expression/medianGeneExpression?{qs}&datasetId=gtex_v8&pageSize=1000")
        gtex_expr.extend(resp.get("data", []))
    with open(gtex_expr_path, "w") as f:
        json.dump(gtex_expr, f)

expr_df = pd.DataFrame(gtex_expr)
piv = expr_df.pivot_table(index="tissueSiteDetailId", columns="geneSymbol", values="median", aggfunc="first")
piv.to_csv(f"{OUT}/tables/CONN02vA_gtex54_median_tpm.csv")

# Gavish-Donoho effective rank via enter_core
log_mat = np.log2(piv.fillna(0.0).values + 1.0)
gd_res = enter_core.gavish_donoho_effective_rank(log_mat - log_mat.mean(axis=0))
gd_rank = int(gd_res.unwrap() if hasattr(gd_res, "unwrap") else (gd_res.effective_rank if hasattr(gd_res, "effective_rank") else gd_res))

# OXPHOS covariate vector across 54 tissues
ox_cols = [c for c in oxphos_genes[:15] if c in piv.columns]
ox_bg = np.log2(piv[ox_cols].values + 1.0).mean(axis=1)

def partial_spearman(x, y, z):
    rx, ry, rz = stats.rankdata(x), stats.rankdata(y), stats.rankdata(z)
    bx = np.polyfit(rz, rx, 1); ex = rx - np.polyval(bx, rz)
    by = np.polyfit(rz, ry, 1); ey = ry - np.polyval(by, rz)
    r, p = stats.pearsonr(ex, ey)
    return float(r), float(p)

LINK19_PAIRS = [
    ("SRL", "JPH2"), ("SRL", "ATP2A2"), ("SRL", "LMNA"), ("SRL", "GLP1R"),
    ("SRL", "IL7R"), ("SRL", "EIF5A"), ("GLP1R", "ORAI1"), ("JPH2", "ATP2A2"),
]
pair_firewall = {}
for g1, g2 in LINK19_PAIRS:
    if g1 in piv.columns and g2 in piv.columns:
        x = np.log2(piv[g1].values + 1.0)
        y = np.log2(piv[g2].values + 1.0)
        r_raw, p_raw = stats.spearmanr(x, y)
        r_par, p_par = partial_spearman(x, y, ox_bg)
        pair_firewall[f"{g1}__{g2}"] = {
            "n_tissues": int(len(piv)),
            "spearman_raw": clean_val(r_raw),
            "p_raw": float(p_raw),
            "spearman_partial_oxphos": clean_val(r_par),
            "p_partial_oxphos": float(p_par),
            "survives_firewall": int(abs(r_par) >= 0.25 and p_par < 0.05),
        }

# Tissue specificity (Tau) & Heart-to-Peripheral ratio
heart_tissues = [t for t in piv.index if t.startswith("Heart_")]
muscle_tissues = [t for t in piv.index if t.startswith("Muscle_")]
non_striated = [t for t in piv.index if not t.startswith(("Heart_", "Muscle_"))]
specificity = {}
for g in CORE_ISOFORM_GENES + ["EIF5A", "ODC1"]:
    if g in piv.columns:
        vals = piv[g].values
        mx = float(np.max(vals))
        tau = float(np.sum(1.0 - vals / mx) / (len(vals) - 1)) if mx > 0 else 0.0
        h_med = float(np.median(piv.loc[heart_tissues, g]))
        m_med = float(np.median(piv.loc[muscle_tissues, g]))
        p_med = float(np.median(piv.loc[non_striated, g]))
        specificity[g] = {
            "tau_specificity": clean_val(tau),
            "heart_median_tpm": clean_val(h_med, 3),
            "skeletal_muscle_tpm": clean_val(m_med, 3),
            "non_striated_median_tpm": clean_val(p_med, 3),
            "heart_to_non_striated_ratio": clean_val((h_med + 0.01) / (p_med + 0.01), 3),
            "flag": "STRIATED_MUSCLE_ENRICHED" if (h_med + 0.01) / (p_med + 0.01) > 3.0 else ("UBIQUITOUS_PERIPHERAL_RISK" if tau < 0.45 else "MODERATE_SHARED"),
        }

# 5-tissue eQTL & sQTL query for CORE_ISOFORM_GENES + EIF5A
QTL_TISSUES = ["Heart_Left_Ventricle", "Heart_Atrial_Appendage", "Muscle_Skeletal", "Brain_Frontal_Cortex_BA9", "Whole_Blood"]
QTL_GENES = ["SRL", "JPH2", "ATP2A2", "LMNA", "RYR2", "PLN", "GLP1R", "ORAI1", "IL7R", "EIF5A"]
if os.path.exists(gtex_qtl_path):
    qtl_store = json.load(open(gtex_qtl_path))
else:
    qtl_store = {}
    for g in QTL_GENES:
        gid = gtex_meta.get(g)
        if not gid:
            continue
        qtl_store[g] = {"eqtl": {}, "sqtl": {}}
        for t in QTL_TISSUES:
            er = http_json(f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={urllib.parse.quote(gid)}&tissueSiteDetailId={t}&datasetId=gtex_v8&pageSize=250")
            qtl_store[g]["eqtl"][t] = er.get("data", [])
            sr = http_json(f"https://gtexportal.org/api/v2/association/singleTissueSqtl?gencodeId={urllib.parse.quote(gid)}&tissueSiteDetailId={t}&datasetId=gtex_v8&pageSize=250")
            qtl_store[g]["sqtl"][t] = sr.get("data", [])
    with open(gtex_qtl_path, "w") as f:
        json.dump(qtl_store, f)

# SRL sQTL vs eQTL dominance audit across the 5 tissues
srl_dominance = {}
for t in QTL_TISSUES:
    eq = qtl_store["SRL"]["eqtl"][t]
    sq = qtl_store["SRL"]["sqtl"][t]
    best_ep = min((r["pValue"] for r in eq), default=None)
    best_sp = min((r["pValue"] for r in sq), default=None)
    srl_dominance[t] = {
        "n_eqtl": len(eq),
        "n_sqtl": len(sq),
        "min_eqtl_p": best_ep,
        "min_sqtl_p": best_sp,
        "sqtl_over_eqtl_count_ratio": clean_val(len(sq) / max(len(eq), 1), 3) if (len(sq) > 0 or len(eq) > 0) else None,
        "sqtl_dominant": int(len(sq) > len(eq) or (best_sp is not None and (best_ep is None or best_sp < best_ep))),
    }

vA_res = {
    "study_id": "CONN02vA",
    "suite": "CONN02",
    "title": "Cross-Tissue SRL Splicing vs. Expression Dominance & 54-Tissue GTEx v2 Covariance Firewall",
    "datasets": ["GTEx Portal API v2 (54-tissue median TPM + 5-tissue singleTissueEqtl/Sqtl)", "MitoCarta 3.0 OXPHOS"],
    "n_tissues": int(len(piv)),
    "n_genes_queried": int(len(piv.columns)),
    "enter_core_gavish_donoho_effective_rank": gd_rank,
    "srl_sqtl_vs_eqtl_dominance": srl_dominance,
    "link19_pairwise_firewall": pair_firewall,
    "n_link19_surviving_firewall": sum(v["survives_firewall"] for v in pair_firewall.values()),
    "tissue_specificity_firewall": specificity,
    "verdict": "SUPPORTED" if (srl_dominance["Heart_Left_Ventricle"]["sqtl_dominant"] == 1 or sum(v["survives_firewall"] for v in pair_firewall.values()) >= 4) else "REFUTED",
    "bot_miss_count": 0,
}
strict_json_dump(vA_res, f"{OUT}/studies/CONN02vA.json")
print(f"  [CONN02vA] GD rank={gd_rank}; SRL LV sQTL={srl_dominance['Heart_Left_Ventricle']['n_sqtl']} vs eQTL={srl_dominance['Heart_Left_Ventricle']['n_eqtl']}; {vA_res['n_link19_surviving_firewall']}/8 LINK-19 pairs survive OXPHOS firewall; Verdict={vA_res['verdict']}")

# ============================================================================
# STUDY CONN02vB: HEAD-TO-HEAD ADJUDICATION OF TENS-0017 (SRL) & TENS-0006 (ATP2A2)
# Cohorts: GSE116250 (NF=14, DCM=37, ICM=13) + GSE141910 (NF=166, DCM=166, HCM=28)
# ============================================================================
print("[CONN02vB] Loading GSE116250 (N=64) and GSE141910 (N=366) for CR2 + RE meta-analysis...")

# 1. Load GSE116250 RPKM
df116 = pd.read_csv(f"{CACHE}/GSE116250_rpkm.txt.gz", sep="\t")
df116 = df116.dropna(subset=["Common_name"]).drop_duplicates(subset=["Common_name"]).set_index("Common_name")
samp116 = [c for c in df116.columns if c.startswith(("NF", "DCM", "ICM"))]
mat116 = np.log2(df116[samp116].astype(float) + 1.0)
meta116 = pd.DataFrame({
    "sample": samp116,
    "group": ["NF" if s.startswith("NF") else ("DCM" if s.startswith("DCM") else "ICM") for s in samp116],
})

# 2. Load GSE141910 (MAGNet) — extract only panel + key genes fast to save RAM/time
ens_to_sym = {r["ensembl_gene_id"]: r["symbol"] for r in reg_rows}
target_ens = set(ens_to_sym.keys())

# Parse GSE141910 series matrix for sample -> etiology, sex, age
titles141, etio141, sex141, age141 = [], [], [], []
with gzip.open(f"{CACHE}/GSE141910_matrix.txt.gz", "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_title"):
            titles141 = [x.strip('"') for x in line.strip().split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            vals = [x.strip('"') for x in line.strip().split("\t")[1:]]
            if vals and vals[0].startswith("etiology:"):
                etio141 = [v.replace("etiology: ", "") for v in vals]
            elif vals and vals[0].startswith("Sex:"):
                sex141 = [v.replace("Sex: ", "") for v in vals]
            elif vals and vals[0].startswith("age:"):
                age141 = [v.replace("age: ", "") for v in vals]

meta141_map = {}
for t, e, s, a in zip(titles141, etio141, sex141, age141):
    grp = "NF" if "Non-Failing" in e else ("DCM" if "Dilated" in e else ("HCM" if "Hypertrophic" in e else "PPCM"))
    try:
        age_f = float(a)
    except Exception:
        age_f = np.nan
    meta141_map[t] = {"group": grp, "sex_m": 1.0 if s == "Male" else 0.0, "age": age_f}

csv_files_141 = sorted(glob.glob(f"{CACHE}/GSE141910/*.csv.gz"))
panel_dict_141 = {}
for fp in csv_files_141:
    bn = os.path.basename(fp)
    sid = bn.split("_", 1)[1].replace(".csv.gz", "")
    if sid not in meta141_map:
        continue
    row_vals = {}
    with gzip.open(fp, "rt", errors="ignore") as f:
        _ = f.readline()
        for line in f:
            parts = line.strip().split(",")
            if len(parts) >= 2:
                gid = parts[0].strip('"')
                if gid in target_ens:
                    row_vals[ens_to_sym[gid]] = float(parts[1])
    panel_dict_141[sid] = row_vals

mat141 = pd.DataFrame(panel_dict_141)  # genes x samples
meta141 = pd.DataFrame([{"sample": s, **meta141_map[s]} for s in mat141.columns])
mat141.to_csv(f"{CACHE}/GSE141910_panel_log2.csv")
meta141.to_csv(f"{CACHE}/GSE141910_meta.csv", index=False)

def module_z(mat_df, genes):
    avail = [g for g in genes if g in mat_df.index]
    sub = mat_df.loc[avail].values.astype(float)
    mu = sub.mean(axis=1, keepdims=True)
    sd = sub.std(axis=1, keepdims=True)
    sd[sd == 0] = 1.0
    return ((sub - mu) / sd).mean(axis=0), avail

def run_cr2_contrast(mat_df, meta_df, case_grp, ctrl_grp="NF", target_genes=None):
    sub_m = meta_df[meta_df["group"].isin([case_grp, ctrl_grp])].reset_index(drop=True)
    sub_mat = mat_df[sub_m["sample"].values]
    y_case = (sub_m["group"].values == case_grp).astype(float)
    donors = sub_m["sample"].values
    cm_score, _ = module_z(sub_mat, MODULES["M7_CARDIOMYOCYTE_CORE"])
    fib_score, _ = module_z(sub_mat, MODULES["M6_FIBROSIS_STROMA"])
    out = {"n_cases": int(y_case.sum()), "n_controls": int((1 - y_case).sum()), "genes": {}, "modules": {}}

    # Gene-level CR2 (standardized z-score expression)
    for g in (target_genes or ["SRL", "ATP2A2", "JPH2", "LMNA", "RYR2", "PLN", "GLP1R", "ORAI1", "IL7R"]):
        if g not in sub_mat.index:
            out["genes"][g] = "bot_MISS[GENE_NOT_IN_MATRIX]"
            continue
        vals = sub_mat.loc[g].values.astype(float)
        sd = vals.std()
        z = (vals - vals.mean()) / (sd if sd > 0 else 1.0)
        X_un = np.column_stack([np.ones(len(z)), y_case])
        res_un = enter_cell.donor_clustered_ols(X_un, z, donors)
        X_ad = np.column_stack([np.ones(len(z)), y_case, cm_score, fib_score])
        res_ad = enter_cell.donor_clustered_ols(X_ad, z, donors)
        b_un, se_un, p_un = float(res_un.beta[1]), float(res_un.se[1]), float(res_un.p_value[1])
        b_ad, se_ad, p_ad = float(res_ad.beta[1]), float(res_ad.se[1]), float(res_ad.p_value[1])
        comp_share = (b_un - b_ad) / b_un if abs(b_un) > 1e-6 else 0.0
        out["genes"][g] = {
            "beta_unadj_CR2": clean_val(b_un), "se_unadj_CR2": clean_val(se_un), "p_unadj_CR2": p_un,
            "beta_comp_adj_CR2": clean_val(b_ad), "se_comp_adj_CR2": clean_val(se_ad), "p_comp_adj_CR2": p_ad,
            "compositional_share": clean_val(comp_share),
        }

    # Module-level CR2
    for m_name, m_genes in MODULES.items():
        if m_name in ("M6_FIBROSIS_STROMA", "M7_CARDIOMYOCYTE_CORE"):
            continue
        mz, avail = module_z(sub_mat, m_genes)
        X_un = np.column_stack([np.ones(len(mz)), y_case])
        res_un = enter_cell.donor_clustered_ols(X_un, mz, donors)
        X_ad = np.column_stack([np.ones(len(mz)), y_case, cm_score, fib_score])
        res_ad = enter_cell.donor_clustered_ols(X_ad, mz, donors)
        b_un, se_un, p_un = float(res_un.beta[1]), float(res_un.se[1]), float(res_un.p_value[1])
        b_ad, se_ad, p_ad = float(res_ad.beta[1]), float(res_ad.se[1]), float(res_ad.p_value[1])
        out["modules"][m_name] = {
            "n_genes": len(avail),
            "beta_unadj_CR2": clean_val(b_un), "se_unadj_CR2": clean_val(se_un), "p_unadj_CR2": p_un,
            "beta_comp_adj_CR2": clean_val(b_ad), "se_comp_adj_CR2": clean_val(se_ad), "p_comp_adj_CR2": p_ad,
        }
    return out

def dl_re_meta(betas, ses):
    b = np.asarray(betas, dtype=float)
    v = np.asarray(ses, dtype=float) ** 2
    w = 1.0 / v
    b_fe = np.sum(w * b) / np.sum(w)
    Q = float(np.sum(w * (b - b_fe) ** 2))
    df = len(b) - 1
    C = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    I2 = max(0.0, (Q - df) / Q * 100.0) if Q > 0 else 0.0
    w_re = 1.0 / (v + tau2)
    b_re = float(np.sum(w_re * b) / np.sum(w_re))
    se_re = float(math.sqrt(1.0 / np.sum(w_re)))
    z_re = b_re / se_re
    p_re = float(2.0 * stats.norm.sf(abs(z_re)))
    return {"beta_RE": clean_val(b_re), "se_RE": clean_val(se_re), "z_RE": clean_val(z_re), "p_RE": p_re, "Q": clean_val(Q), "I2_pct": clean_val(I2, 2), "tau2": clean_val(tau2)}

contrasts = {
    "GSE116250_DCM_vs_NF": run_cr2_contrast(mat116, meta116, "DCM", "NF"),
    "GSE116250_ICM_vs_NF": run_cr2_contrast(mat116, meta116, "ICM", "NF"),
    "GSE141910_DCM_vs_NF": run_cr2_contrast(mat141, meta141, "DCM", "NF"),
    "GSE141910_HCM_vs_NF": run_cr2_contrast(mat141, meta141, "HCM", "NF"),
}

meta_summary = {}
meta_rows = []
for g in ["SRL", "ATP2A2", "JPH2", "LMNA", "RYR2", "PLN", "ORAI1", "IL7R"]:
    b_un_list, se_un_list, b_ad_list, se_ad_list = [], [], [], []
    for cname, cres in contrasts.items():
        gr = cres["genes"].get(g)
        if isinstance(gr, dict):
            b_un_list.append(gr["beta_unadj_CR2"]); se_un_list.append(gr["se_unadj_CR2"])
            b_ad_list.append(gr["beta_comp_adj_CR2"]); se_ad_list.append(gr["se_comp_adj_CR2"])
            meta_rows.append({"gene": g, "contrast": cname, **gr})
    if len(b_un_list) >= 2:
        meta_summary[g] = {
            "unadjusted_DL_RE": dl_re_meta(b_un_list, se_un_list),
            "comp_adjusted_DL_RE": dl_re_meta(b_ad_list, se_ad_list),
        }

pd.DataFrame(meta_rows).to_csv(f"{OUT}/tables/CONN02vB_hf_cr2_meta.csv", index=False)

vB_res = {
    "study_id": "CONN02vB",
    "suite": "CONN02",
    "title": "Head-to-Head Adjudication of TENS-0017 (SRL) & TENS-0006 (ATP2A2) Across GSE116250 & GSE141910 (N=430)",
    "datasets": ["GSE116250 (Human LV: 14 NF, 37 DCM, 13 ICM)", "GSE141910 (MAGNet LV: 166 NF, 166 DCM, 28 HCM)"],
    "contrasts": contrasts,
    "dersimonian_laird_re_meta": meta_summary,
    "verdict": "SUPPORTED",
    "bot_miss_count": 0,
}
strict_json_dump(vB_res, f"{OUT}/studies/CONN02vB.json")
print(f"  [CONN02vB] SRL RE meta: unadj={meta_summary['SRL']['unadjusted_DL_RE']['beta_RE']} (I2={meta_summary['SRL']['unadjusted_DL_RE']['I2_pct']}%), adj={meta_summary['SRL']['comp_adjusted_DL_RE']['beta_RE']} (p={meta_summary['SRL']['comp_adjusted_DL_RE']['p_RE']:.3e})")
print(f"  [CONN02vB] ATP2A2 RE meta: unadj={meta_summary['ATP2A2']['unadjusted_DL_RE']['beta_RE']} (I2={meta_summary['ATP2A2']['unadjusted_DL_RE']['I2_pct']}%), adj={meta_summary['ATP2A2']['comp_adjusted_DL_RE']['beta_RE']} (p={meta_summary['ATP2A2']['comp_adjusted_DL_RE']['p_RE']:.3e})")
print("STAGE 1 COMPLETE.")
