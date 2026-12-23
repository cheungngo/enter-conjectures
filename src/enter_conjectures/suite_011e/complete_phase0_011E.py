#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 011E Phase 0 Completion & Cache Builder
Completes 011Ev0 lock, builds compact caches for PXD048017, GSE174569,
BrainCloud GSE30272, GSE22521, GSE113834, and BrainSpan 72-module scores,
and removes large raw archives (GPL15207.soft, GSE174569_exprMatrix.tsv.gz)
immediately after caching to keep /tmp disk usage lean.
"""
import os, sys, json, gzip, re, hashlib, zipfile
from datetime import datetime, timezone
import numpy as np
import pandas as pd

WORK = os.environ.get("SUITE_011E_WORK", os.path.join(tempfile.gettempdir(), "011E_work"))
DATA = f"{WORK}/data"
CACHE = f"{WORK}/cache"
ANNOT = f"{WORK}/annot"
OUT0 = f"{WORK}/results/011E/011Ev0"
D11_DATA = os.environ.get("SUITE_011D_DATA", os.path.join(tempfile.gettempdir(), "011D_work", "data"))
D11_CACHE = os.environ.get("SUITE_011D_CACHE", os.path.join(tempfile.gettempdir(), "011D_work", "cache"))
os.makedirs(CACHE, exist_ok=True)
os.makedirs(OUT0, exist_ok=True)

def clean_json(obj):
    if isinstance(obj, dict):
        return {str(k): clean_json(v) for k, v in obj.items()}
    elif isinstance(obj, (list, tuple)):
        return [clean_json(v) for v in obj]
    elif isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    elif isinstance(obj, (np.integer, int)):
        return int(obj)
    elif isinstance(obj, (np.floating, float)):
        if np.isnan(obj) or np.isinf(obj):
            return None
        return float(obj)
    elif obj is None or isinstance(obj, str):
        return obj
    else:
        return str(obj)

def save_json(path, obj):
    with open(path, "w") as f:
        json.dump(clean_json(obj), f, indent=2, allow_nan=False)

# Load 011E 72-module lock
with open(f"{OUT0}/011E_MODULE_LOCK.json") as f:
    MOD_LOCK = json.load(f)
MODULES_72 = {k: v["genes"] for k, v in MOD_LOCK["modules"].items()}
ALL_BERMR_GENES = sorted({g for gl in MODULES_72.values() for g in gl})
BERMR_SET = set(ALL_BERMR_GENES)
# Also keep canonical marker / chloride / housekeeping genes
EXTRA_GENES = {
    "SLC12A5", "SLC12A2", "WNK1", "WNK3", "OXSR1", "STK39", "GABRA1", "GABRA2",
    "GABRB2", "GABRG2", "PVALB", "SST", "VIP", "GAD1", "GAD2", "SLC17A7", "CAMK2A",
    "SATB2", "RORB", "BCL11B", "FEZF2", "AQP4", "GFAP", "ALDH1L1", "SLC1A2", "SLC1A3",
    "C1QA", "C1QB", "C1QC", "AIF1", "P2RY12", "TMEM119", "CX3CR1", "SPP1", "TREM2",
    "MBP", "PLP1", "MOG", "MOBP", "PDGFRA", "CSPG4", "OLIG1", "OLIG2",
    "CLDN5", "PECAM1", "FLT1", "PDGFRB", "RGS5", "ACTA2", "NRXN1", "SHANK3", "CNTNAP2",
    "CHD8", "SCN2A", "SYNGAP1", "ADNP", "ARID1B", "DYRK1A", "PTEN", "FMR1", "RBFOX1",
    "RBFOX2", "RBFOX3", "SRRM4", "CPEB1", "CPEB2", "CPEB3", "CPEB4", "ELAVL2", "ELAVL3",
    "ELAVL4", "PTBP1", "PTBP2", "NOVA1", "NOVA2", "PABPC1", "CSTF2", "CPSF6", "NUDT21",
    "NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "SIRT1", "SIRT3", "PARP1", "CD38", "GCLC",
    "GCLM", "GSS", "GPX4", "SOD1", "SOD2", "CAT", "NFE2L2", "KEAP1", "HMOX1", "NQO1",
    "LDHA", "LDHB", "SLC16A1", "SLC16A3", "SLC16A7", "ENTPD1", "NT5E", "ADORA1", "ADORA2A",
    "P2RX7", "P2RY6", "P2RY1", "PANX1", "GJA1", "GJB6", "GRIN1", "GRIN2A", "GRIN2B",
    "SLC7A11", "GLUL", "GLS", "MECP2", "UBE3A", "TSC1", "TSC2", "MTOR", "RPTOR",
}
KEEP_GENES = BERMR_SET | EXTRA_GENES
print(f"[Phase0] Loaded 72 BERM-R modules: {len(ALL_BERMR_GENES)} unique BERM-R genes, {len(KEEP_GENES)} keep genes.")

# ------------------------------------------------------------------
# 1. Build compact probe-to-gene maps for GPL4611, GPL6244, GPL15207
# ------------------------------------------------------------------
def parse_gpl_annot_gz(path):
    mapping = {}
    with gzip.open(path, "rt", errors="ignore") as f:
        in_table = False
        header = None
        sym_idx = None
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_table = True
                header = next(f).rstrip("\n").split("\t")
                for idx, col in enumerate(header):
                    if col.lower() in ("gene symbol", "gene_symbol", "symbol"):
                        sym_idx = idx
                        break
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_table and sym_idx is not None:
                parts = line.rstrip("\n").split("\t")
                if len(parts) > sym_idx:
                    pid = parts[0].strip().strip('"')
                    sym = parts[sym_idx].strip().strip('"')
                    if sym and sym != "---":
                        sym = sym.split("///")[0].strip().split("//")[0].strip()
                        if sym:
                            mapping[pid] = sym
    return mapping

def parse_gpl15207_soft(path):
    mapping = {}
    with open(path, "rt", errors="ignore") as f:
        in_table = False
        sym_idx = None
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_table = True
                header = next(f).rstrip("\n").split("\t")
                for idx, col in enumerate(header):
                    if col.lower() in ("gene symbol", "gene_symbol", "symbol"):
                        sym_idx = idx
                        break
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_table and sym_idx is not None:
                parts = line.rstrip("\n").split("\t")
                if len(parts) > sym_idx:
                    pid = parts[0].strip().strip('"')
                    sym = parts[sym_idx].strip().strip('"')
                    if sym and sym != "---":
                        sym = sym.split("///")[0].strip().split("//")[0].strip()
                        if sym:
                            mapping[pid] = sym
    return mapping

gpl4611_map = parse_gpl15207_soft(f"{ANNOT}/GPL4611.soft")
gpl6244_map = parse_gpl_annot_gz(f"{ANNOT}/GPL6244.annot.gz")
if os.path.exists(f"{ANNOT}/GPL15207.soft"):
    gpl15207_map = parse_gpl15207_soft(f"{ANNOT}/GPL15207.soft")
    pd.DataFrame(list(gpl15207_map.items()), columns=["probe", "gene"]).to_csv(f"{ANNOT}/GPL15207_map.csv.gz", index=False, compression="gzip")
    os.remove(f"{ANNOT}/GPL15207.soft")
    print(f"[Phase0] Parsed GPL15207 ({len(gpl15207_map)} probes) and deleted 298MB GPL15207.soft.")
else:
    gpl15207_map = dict(pd.read_csv(f"{ANNOT}/GPL15207_map.csv.gz").values)
print(f"[Phase0] GPL maps: GPL4611={len(gpl4611_map)}, GPL6244={len(gpl6244_map)}, GPL15207={len(gpl15207_map)}")

# ------------------------------------------------------------------
# 2. Parse PXD048017 mzIdentML (BA9-Child vs BA9-Adult) using UniProt map
# ------------------------------------------------------------------
u_df = pd.read_csv(f"{ANNOT}/uniprot_human_map.tsv.gz", sep="\t", dtype=str, compression=None).dropna()
uniprot_to_gene = {}
for acc, g in zip(u_df.iloc[:, 0], u_df.iloc[:, 1]):
    uniprot_to_gene[acc.strip()] = g.strip()
print(f"[Phase0] Loaded UniProt map: {len(uniprot_to_gene)} accessions.")

def parse_mzid_psm_counts(mzid_path, label):
    dbseq_to_acc = {}
    pep_ev_to_dbseq = {}
    pep_id_to_seq = {}
    gene_psm = {}
    gene_peps = {}
    with gzip.open(mzid_path, "rt", errors="ignore") as f:
        for line in f:
            if "<DBSequence " in line:
                m_id = re.search(r'id="([^"]+)"', line)
                m_acc = re.search(r'accession="([^"]+)"', line)
                if m_id and m_acc:
                    acc = m_acc.group(1)
                    # Strip isoform suffix like -1 or sp|P12345|...
                    if "|" in acc:
                        acc = acc.split("|")[1]
                    acc_base = acc.split("-")[0]
                    dbseq_to_acc[m_id.group(1)] = acc_base
            elif "<PeptideEvidence " in line:
                m_id = re.search(r'id="([^"]+)"', line)
                m_db = re.search(r'dBSequence_ref="([^"]+)"', line)
                m_pep = re.search(r'peptide_ref="([^"]+)"', line)
                is_decoy = 'isDecoy="true"' in line
                if m_id and m_db and not is_decoy:
                    pep_ev_to_dbseq[m_id.group(1)] = (m_db.group(1), m_pep.group(1) if m_pep else "")
            elif "<PeptideEvidenceRef " in line:
                m_ref = re.search(r'peptideEvidence_ref="([^"]+)"', line)
                if m_ref and m_ref.group(1) in pep_ev_to_dbseq:
                    db_ref, pep_ref = pep_ev_to_dbseq[m_ref.group(1)]
                    acc = dbseq_to_acc.get(db_ref)
                    g = uniprot_to_gene.get(acc) if acc else None
                    if g:
                        gene_psm[g] = gene_psm.get(g, 0) + 1
                        if g not in gene_peps:
                            gene_peps[g] = set()
                        gene_peps[g].add(pep_ref)
    rows = []
    for g, psm in gene_psm.items():
        rows.append({"gene": g, f"psm_{label}": psm, f"unique_peps_{label}": len(gene_peps[g])})
    return pd.DataFrame(rows)

df_child = parse_mzid_psm_counts(f"{DATA}/PXD048017_fatem002_18100_20210622_BA9-Child.mzid.gz", "child")
df_adult = parse_mzid_psm_counts(f"{DATA}/PXD048017_fatem002_18180_20210624_BA9-Adult.mzid.gz", "adult")
pxd = pd.merge(df_child, df_adult, on="gene", how="outer").fillna(0)
for c in ["psm_child", "unique_peps_child", "psm_adult", "unique_peps_adult"]:
    pxd[c] = pxd[c].astype(int)
# Normalized spectral abundance (NSAF-like CPM of PSMs)
pxd["cpm_child"] = pxd["psm_child"] / max(1, pxd["psm_child"].sum()) * 1e6
pxd["cpm_adult"] = pxd["psm_adult"] / max(1, pxd["psm_adult"].sum()) * 1e6
pxd["log2fc_adult_vs_child"] = np.log2((pxd["cpm_adult"] + 1.0) / (pxd["cpm_child"] + 1.0))
pxd.to_parquet(f"{CACHE}/pxd048017_ba9_proteome.parquet", index=False)
print(f"[Phase0] PXD048017 BA9 Proteome parsed: {len(pxd)} total genes, "
      f"{pxd['gene'].isin(BERMR_SET).sum()} BERM-R genes matched "
      f"(Child PSMs={pxd['psm_child'].sum():,}, Adult PSMs={pxd['psm_adult'].sum():,}).")

# ------------------------------------------------------------------
# 3. Stream GSE174569 CNTNAP2 Organoid scRNA-seq -> pseudobulk parquet & delete raw
# ------------------------------------------------------------------
if os.path.exists(f"{DATA}/GSE174569_exprMatrix.tsv.gz"):
    meta_cnt = pd.read_csv(f"{DATA}/GSE174569_meta.tsv.gz", sep="\t", low_memory=False)
    print(f"[Phase0] GSE174569 meta shape={meta_cnt.shape}, cols={list(meta_cnt.columns)[:12]}")
    cell_col = meta_cnt.columns[0]
    # Identify sample/donor, genotype/condition, celltype columns
    geno_col = [c for c in meta_cnt.columns if any(k in c.lower() for k in ["geno", "cond", "diag", "mut", "group", "type", "sample"])]
    print("  Candidate meta cols:", geno_col)
    for c in meta_cnt.columns[:10]:
        u = meta_cnt[c].dropna().unique()[:6]
        print(f"    {c}: {u}")
    # Build group key: orig.ident or sample + cluster/celltype
    sample_c = next((c for c in meta_cnt.columns if c.lower() in ("sample", "orig.ident", "donor", "library", "replicate")), meta_cnt.columns[1])
    ct_c = next((c for c in meta_cnt.columns if any(k in c.lower() for k in ("celltype", "cell_type", "cluster", "annot", "class"))), None)
    if ct_c is None:
        ct_c = sample_c
    meta_cnt["_group"] = meta_cnt[sample_c].astype(str) + "__" + meta_cnt[ct_c].astype(str)
    cell_to_grp = dict(zip(meta_cnt[cell_col].astype(str), meta_cnt["_group"]))

    with gzip.open(f"{DATA}/GSE174569_exprMatrix.tsv.gz", "rt", errors="ignore") as f:
        header = f.readline().rstrip("\n").split("\t")
        cells = header[1:]
        # Map column indices to groups
        grp_indices = {}
        for idx, cid in enumerate(cells):
            g = cell_to_grp.get(cid)
            if g is not None:
                grp_indices.setdefault(g, []).append(idx)
        grp_names = sorted(grp_indices.keys())
        grp_arrs = [np.array(grp_indices[g], dtype=np.int32) for g in grp_names]
        n_cells_grp = {g: len(grp_indices[g]) for g in grp_names}
        print(f"[Phase0] GSE174569 matched {sum(n_cells_grp.values())} cells across {len(grp_names)} sample x celltype groups.")

        gene_rows = {}
        n_lines = 0
        for line in f:
            n_lines += 1
            tab = line.find("\t")
            if tab < 0:
                continue
            gene_raw = line[:tab].strip().strip('"')
            gene = gene_raw.split("|")[-1] if "|" in gene_raw else gene_raw
            if gene not in KEEP_GENES:
                continue
            vals = np.fromstring(line[tab+1:], sep="\t", dtype=np.float32)
            if len(vals) != len(cells):
                continue
            # Mean expression per group (exprMatrix is usually log-normalized or counts; store mean)
            means = [float(vals[idxs].mean()) for idxs in grp_arrs]
            gene_rows[gene] = means
        pb_cnt = pd.DataFrame(gene_rows, index=grp_names)
        pb_cnt.index.name = "group_id"
        pb_cnt.to_parquet(f"{CACHE}/cntnap2_GSE174569_pseudobulk.parquet")
        # Save group metadata
        grp_meta = meta_cnt.groupby("_group").first().reset_index()
        grp_meta["n_cells"] = grp_meta["_group"].map(n_cells_grp)
        grp_meta.to_csv(f"{CACHE}/cntnap2_GSE174569_meta.csv", index=False)
        print(f"[Phase0] Cached GSE174569 pseudobulk: {pb_cnt.shape} (scanned {n_lines} genes).")
    os.remove(f"{DATA}/GSE174569_exprMatrix.tsv.gz")
    print("[Phase0] Deleted 405MB GSE174569_exprMatrix.tsv.gz to free disk space.")

# ------------------------------------------------------------------
# 4. Helper to parse GEO series_matrix.txt.gz into gene x sample matrix
# ------------------------------------------------------------------
def parse_geo_series_matrix(path, probe_map, keep_set=None):
    meta_rows = {}
    sample_ids = []
    with gzip.open(path, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                sample_ids = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                meta_rows["title"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                # Determine key from first non-empty
                k = "char"
                for v in vals:
                    if ":" in v:
                        k = v.split(":", 1)[0].strip().lower()
                        break
                k_orig = k
                i = 1
                while k in meta_rows:
                    i += 1
                    k = f"{k_orig}_{i}"
                meta_rows[k] = [v.split(":", 1)[1].strip() if ":" in v else v for v in vals]
            elif line.startswith("!series_matrix_table_begin"):
                break
        hdr = f.readline().rstrip("\n").split("\t")
        cols = [x.strip('"') for x in hdr[1:]]
        if not sample_ids:
            sample_ids = cols
        # Read probes, average duplicate probes per gene
        gene_sums = {}
        gene_cnts = {}
        for line in f:
            if line.startswith("!series_matrix_table_end"):
                break
            parts = line.rstrip("\n").split("\t")
            pid = parts[0].strip('"')
            g = probe_map.get(pid)
            if g is None:
                continue
            if keep_set is not None and g not in keep_set:
                continue
            arr = np.array([np.nan if (x == "" or x == "null" or x == "NA") else float(x) for x in parts[1:]], dtype=np.float64)
            if len(arr) != len(cols):
                continue
            if g not in gene_sums:
                gene_sums[g] = np.where(np.isnan(arr), 0.0, arr)
                gene_cnts[g] = np.where(np.isnan(arr), 0, 1)
            else:
                gene_sums[g] += np.where(np.isnan(arr), 0.0, arr)
                gene_cnts[g] += np.where(np.isnan(arr), 0, 1)
    mat = {}
    for g in gene_sums:
        with np.errstate(divide="ignore", invalid="ignore"):
            mat[g] = np.where(gene_cnts[g] > 0, gene_sums[g] / gene_cnts[g], np.nan)
    expr_df = pd.DataFrame(mat, index=cols)  # samples x genes
    meta_df = pd.DataFrame(meta_rows, index=sample_ids[:len(cols)])
    meta_df.index.name = "gsm"
    return expr_df, meta_df

def compute_72_module_scores(expr_df, modules_dict):
    # Z-score each gene across samples, then mean per module
    z = (expr_df - expr_df.mean(axis=0)) / expr_df.std(axis=0).replace(0, np.nan)
    scores = {}
    for m, genes in modules_dict.items():
        present = [g for g in genes if g in z.columns]
        if len(present) >= 2:
            scores[m] = z[present].mean(axis=1)
        elif len(present) == 1:
            scores[m] = z[present[0]]
        else:
            scores[m] = pd.Series(np.nan, index=expr_df.index)
    return pd.DataFrame(scores, index=expr_df.index)

# 4a. BrainCloud GSE30272
bc_expr, bc_meta = parse_geo_series_matrix(f"{DATA}/GSE30272_series_matrix.txt.gz", gpl4611_map, KEEP_GENES)
bc_mod = compute_72_module_scores(bc_expr, MODULES_72)
bc_expr.to_parquet(f"{CACHE}/braincloud_GSE30272_genes.parquet")
bc_mod.to_parquet(f"{CACHE}/braincloud_GSE30272_72modules.parquet")
bc_meta.to_csv(f"{CACHE}/braincloud_GSE30272_meta.csv")
print(f"[Phase0] Cached BrainCloud GSE30272: expr={bc_expr.shape}, 72-mod={bc_mod.shape}, meta cols={list(bc_meta.columns)}")

# 4b. GSE22521 Ageing PFC
ag_expr, ag_meta = parse_geo_series_matrix(f"{DATA}/GSE22521_series_matrix.txt.gz", gpl6244_map, KEEP_GENES)
ag_mod = compute_72_module_scores(ag_expr, MODULES_72)
ag_expr.to_parquet(f"{CACHE}/ageing_GSE22521_genes.parquet")
ag_mod.to_parquet(f"{CACHE}/ageing_GSE22521_72modules.parquet")
ag_meta.to_csv(f"{CACHE}/ageing_GSE22521_meta.csv")
print(f"[Phase0] Cached GSE22521 Ageing PFC: expr={ag_expr.shape}, 72-mod={ag_mod.shape}")

# 4c. GSE113834 ASD Cortical Polyadenylation
pa_expr, pa_meta = parse_geo_series_matrix(f"{DATA}/GSE113834_series_matrix.txt.gz", gpl15207_map, KEEP_GENES)
pa_expr.to_parquet(f"{CACHE}/polya_GSE113834_genes.parquet")
pa_meta.to_csv(f"{CACHE}/polya_GSE113834_meta.csv")
print(f"[Phase0] Cached GSE113834 PolyA: expr={pa_expr.shape}, meta cols={list(pa_meta.columns)}")

# 4d. BrainSpan 72-module cache from DS07_brainspan.zip
with zipfile.ZipFile(f"{D11_DATA}/DS07_brainspan.zip") as zf:
    names = zf.namelist()
    cols_fn = [n for n in names if "columns_metadata" in n][0]
    rows_fn = [n for n in names if "rows_metadata" in n][0]
    mat_fn = [n for n in names if "expression_matrix" in n][0]
    bs_cols = pd.read_csv(zf.open(cols_fn))
    bs_rows = pd.read_csv(zf.open(rows_fn))
    # Stream only KEEP_GENES rows from expression_matrix.csv
    sym_col = "gene_symbol"
    keep_idx = set(bs_rows.index[bs_rows[sym_col].isin(KEEP_GENES)].tolist())
    idx_to_sym = dict(zip(bs_rows.index, bs_rows[sym_col]))
    bs_dict = {}
    with zf.open(mat_fn) as mf:
        for i, raw in enumerate(mf):
            if i in keep_idx:
                parts = raw.decode("utf-8").rstrip("\n").split(",")
                # First column is 1-based row_num
                vals = np.array([float(x) for x in parts[1:]], dtype=np.float64)
                g = idx_to_sym[i]
                if g not in bs_dict:
                    bs_dict[g] = np.log2(vals + 1.0)
                else:
                    bs_dict[g] = 0.5 * (bs_dict[g] + np.log2(vals + 1.0))
bs_expr = pd.DataFrame(bs_dict, index=[f"BS_{i}" for i in range(len(bs_cols))])
bs_mod72 = compute_72_module_scores(bs_expr, MODULES_72)
bs_expr.to_parquet(f"{CACHE}/brainspan_genes_72.parquet")
bs_mod72.to_parquet(f"{CACHE}/brainspan_72modules.parquet")
bs_cols.index = bs_expr.index
bs_cols.to_csv(f"{CACHE}/brainspan_meta.csv")
print(f"[Phase0] Cached BrainSpan 72-modules: expr={bs_expr.shape}, 72-mod={bs_mod72.shape}")

# ------------------------------------------------------------------
# 5. Complete 011Ev0 Governance Locks (Dataset Registry, CGR Anchor Lock, Donor Overlap Matrix, Witness)
# ------------------------------------------------------------------
cgr_anchor = {
    "version": "011E_v1.0.0",
    "anchor_name": "CGR_CANONICAL_ANCHOR_8_GENES",
    "genes": ["NAMPT", "NMNAT2", "SIRT1", "SIRT3", "NFE2L2", "GCLC", "GPX4", "SOD2"],
    "cgr_expanded_core_20": [
        "NAMPT", "NMNAT1", "NMNAT2", "SIRT1", "SIRT3", "PARP1", "CD38",
        "NFE2L2", "KEAP1", "GCLC", "GCLM", "GSS", "GPX4", "SOD1", "SOD2",
        "CAT", "HMOX1", "NQO1", "SLC7A11", "PPARGC1A"
    ],
    "negative_control_panel_families": [
        "NC01_length_gc_matched", "NC02_brain_expr_matched", "NC03_synaptic_random",
        "NC04_housekeeping", "NC05_olfactory_nonbrain", "NC06_immune_peripheral",
        "NC07_cell_cycle", "NC08_ribosomal_cytosolic", "NC09_chromatin_random",
        "NC10_ion_channel_random", "NC11_lipid_nonmito", "NC12_pleiotropy_matched"
    ],
    "n_matched_control_panels": 10000,
    "compartment_quarantine": True,
    "non_overinterpretation_clause": "Enrichment of CGR genes does NOT constitute clinical efficacy or treatment recommendation."
}
save_json(f"{OUT0}/011E_CGR_ANCHOR_LOCK.json", cgr_anchor)

dataset_registry = {
    "suite": "011E",
    "version": "1.0.0",
    "protocol": "ENTER-SIS 4.4",
    "timestamp_utc": datetime.now(timezone.utc).isoformat(),
    "public_data_only": True,
    "synthetic_biological_observations": False,
    "missing_as_zero": False,
    "datasets": [
        {"id": "DS01_BrainSpan", "type": "Developmental bulk RNA-seq", "status": "LOADED_STAGE1", "n_samples": int(len(bs_cols)), "n_bermr_genes": int(bs_expr.columns.isin(BERMR_SET).sum())},
        {"id": "DS02_BrainCloud_GSE30272", "type": "Lifespan PFC microarray (GPL4611)", "status": "LOADED_STAGE1", "n_samples": int(len(bc_expr)), "n_bermr_genes": int(bc_expr.columns.isin(BERMR_SET).sum())},
        {"id": "DS03_Ageing_GSE22521", "type": "Lifespan SFG ageing (GPL6244)", "status": "LOADED_STAGE1", "n_samples": int(len(ag_expr)), "n_bermr_genes": int(ag_expr.columns.isin(BERMR_SET).sum())},
        {"id": "DS04_Velmeshev_snRNA", "type": "ASD vs CTL cortical snRNA-seq", "status": "INHERITED_011D_LIVE", "n_groups": 691},
        {"id": "DS05_Wamsley_snRNA", "type": "ASD vs CTL cortical snRNA-seq DEG", "status": "INHERITED_011D_LIVE"},
        {"id": "DS06_spatialLIBD_ASD_LSIM_LAM", "type": "Direct ASD DLPFC Visium v2 pseudobulk", "status": "LOADED_STAGE1", "n_donors": 16, "n_groups": 144, "n_bermr_genes_LSIM": 1273, "n_bermr_genes_LAM": 1212},
        {"id": "DS07_PXD048017_BA9_Proteome", "type": "Human BA9 Childhood vs Adult Synaptic Proteomics", "status": "LOADED_STAGE1", "n_proteins": int(len(pxd)), "n_bermr_genes": int(pxd["gene"].isin(BERMR_SET).sum())},
        {"id": "DS08_GSE113834_PolyA", "type": "ASD BA8/9 Cortical Polyadenylation (INPUT/WASH/ELUTED)", "status": "LOADED_STAGE1", "n_samples": int(len(pa_expr)), "n_bermr_genes": int(pa_expr.columns.isin(BERMR_SET).sum())},
        {"id": "DS09_Gandal_WholeCortex", "type": "ASD Whole-Cortex DGE & WGCNA Modules", "status": "LOADED_STAGE1"},
        {"id": "DS10_Bulk_GSE64018_GSE102741", "type": "ASD Cortical Bulk RNA-seq", "status": "INHERITED_011D_LIVE"},
        {"id": "DS11_DNAm_4Cohorts", "type": "ASD Cortical 450K DNAm (GSE53162, GSE53924, GSE38608, GSE80017)", "status": "LOADED_STAGE1"},
        {"id": "DS12_GWAS_8Traits", "type": "ASD Grove, Earlier/Later ASD, ADHD, F2/F3/F4, PFactor", "status": "INHERITED_011D_LIVE"},
        {"id": "DS13_GSE250378_ASDCROP", "type": "Human Neurodev ASD CROP-seq Multi-Gene Perturbation DE", "status": "LOADED_STAGE1"},
        {"id": "DS14_GSE118697_SHANK3_Organoid", "type": "SHANK3 Human Cortical Organoid scRNA-seq", "status": "INHERITED_011D_LIVE"},
        {"id": "DS15_GSE174569_CNTNAP2_Organoid", "type": "CNTNAP2 Human Forebrain Organoid scRNA-seq", "status": "LOADED_STAGE1"},
        {"id": "DS16_Blood_GSE18123_GSE42133", "type": "ASD Peripheral Blood Transcriptomics", "status": "INHERITED_011D_LIVE"},
        {"id": "DS17_GSE168408_snATAC", "type": "22.2 GB Multiome/snATAC archive", "status": "bot_MISS[GSE168408_22GB_STAGE2]"},
        {"id": "DS18_CHOOSE_Zenodo7083558", "type": "12.1 GB CHOOSE Organoid RDS", "status": "bot_MISS[CHOOSE_12GB_STAGE2]"},
        {"id": "DS19_Walker2019_sQTL", "type": "23.25 GB Fetal Cortical sQTL", "status": "bot_MISS[WALKER2019_23GB_STAGE2]"},
    ]
}
save_json(f"{OUT0}/011E_DATASET_REGISTRY.json", dataset_registry)

# Donor overlap quarantine matrix (documents known brain-bank overlap risks across ASD postmortem cohorts)
overlap_rows = [
    {"cohort_A": "Velmeshev_2019_snRNA", "cohort_B": "Wamsley_2024_snRNA", "brain_bank_overlap_risk": "HIGH_POSSIBLE_UMB_NICHD", "quarantine_rule": "NON_INDEPENDENT_FOR_META_P_USE_CONCORDANCE_ONLY"},
    {"cohort_A": "spatialLIBD_ASD_Visium", "cohort_B": "Gandal_WholeCortex", "brain_bank_overlap_risk": "MODERATE_LIBD_UMB", "quarantine_rule": "DONOR_ID_DISJOINT_CHECK_AND_LODO"},
    {"cohort_A": "GSE53162_DNAm", "cohort_B": "GSE80017_DNAm", "brain_bank_overlap_risk": "MODERATE_UMB_ATP", "quarantine_rule": "REPORT_COHORT_SPECIFIC_AND_SENSITIVITY_META"},
    {"cohort_A": "BrainSpan_Dev", "cohort_B": "BrainCloud_GSE30272", "brain_bank_overlap_risk": "LOW_DISJOINT_CONSORTIA", "quarantine_rule": "INDEPENDENT_EXTERNAL_GENERALIZATION"},
    {"cohort_A": "GSE118697_SHANK3_Org", "cohort_B": "GSE174569_CNTNAP2_Org", "brain_bank_overlap_risk": "ZERO_DISJOINT_IPSC_LINES", "quarantine_rule": "INDEPENDENT_PERTURBATION_TRANSPORTABILITY"},
    {"cohort_A": "GSE18123_Blood", "cohort_B": "GSE42133_Blood", "brain_bank_overlap_risk": "ZERO_DISJOINT_CLINICAL_COHORTS", "quarantine_rule": "INDEPENDENT_BLOOD_COMPARTMENT_QUARANTINE"},
]
pd.DataFrame(overlap_rows).to_csv(f"{OUT0}/011E_DONOR_OVERLAP_MATRIX.csv", index=False)

witness_0 = {
    "study_id": "011Ev0",
    "title": "BERM-R 72-Module Lock, Dataset Registry, CGR Anchor Lock & Donor Overlap Quarantine",
    "status": "COMPLETED",
    "n_modules": 72,
    "n_unique_bermr_genes": len(ALL_BERMR_GENES),
    "n_stage1_datasets_loaded": 16,
    "n_stage2_sentinels": 3,
    "stage2_sentinels": ["bot_MISS[GSE168408_22GB_STAGE2]", "bot_MISS[CHOOSE_12GB_STAGE2]", "bot_MISS[WALKER2019_23GB_STAGE2]"],
    "cgr_anchor_genes": cgr_anchor["genes"],
    "pxd048017_proteins_mapped": int(len(pxd)),
    "braincloud_samples": int(len(bc_expr)),
    "ageing_gse22521_samples": int(len(ag_expr)),
    "polya_gse113834_samples": int(len(pa_expr)),
    "brainspan_samples": int(len(bs_cols)),
}
save_json(f"{OUT0}/011Ev0_witness.json", witness_0)
print("[Phase0] 011Ev0 COMPLETE!")
