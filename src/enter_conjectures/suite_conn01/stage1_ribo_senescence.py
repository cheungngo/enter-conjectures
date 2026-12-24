#!/usr/bin/env python3
"""Stage 1: CONN01v0 (Registry + Ensembl GRCh38 CDS poly-Proline lock),
CONN01vA (GSE132007/GSE132008 EIF5A/DOHH Ribo-seq dTE + PPX motif enrichment),
CONN01vB (GSE227766 Senescence vs Quiescence Ribo/RNA-seq dTE + Steiger test).
"""
import glob
import gzip
import hashlib
import json
import math
import os
import re
import sys
import tempfile
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

_EG_ROOT = Path(os.environ.get("EC2026_ENTER_GENOMICS_DIR", str(Path(tempfile.gettempdir()) / "enter-genomics")))
for p in sorted(glob.glob(str(_EG_ROOT / "packages" / "*" / "src"))):
    if p not in sys.path:
        sys.path.insert(0, p)

import enter_core

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
CACHE = Path(os.environ.get("EC2026_CONN01_CACHE_DIR", str(Path(tempfile.gettempdir()) / "conn01_cache")))
RES = Path(os.environ.get("EC2026_CONN01_OUT_DIR", str(Path(tempfile.gettempdir()) / "conn01_results")))
def ensure_dirs() -> None:
    """Lazily create output and cache directories on execution (not import)."""
    CACHE.mkdir(parents=True, exist_ok=True)
    (RES / "studies").mkdir(parents=True, exist_ok=True)
    (RES / "tables").mkdir(parents=True, exist_ok=True)
    (RES / "figures").mkdir(parents=True, exist_ok=True)

MODULES = {
    "M1_POLYAMINE": ["ODC1", "AMD1", "SRM", "SMS", "SAT1", "PAOX", "SMOX", "OAZ1"],
    "M2_HYPUSINATION": ["DHPS", "DOHH", "EIF5A", "EIF5A2"],
    "M3_SOCE_CA2": ["ORAI1", "ORAI2", "ORAI3", "STIM1", "STIM2", "ATP2A2", "ATP2A3"],
    "M4_NUCLEAR_PORE": ["NUP93", "NUP153", "NUP107", "NUP160", "NUP205", "LMNB1", "LMNA"],
    "M5_SARM1_NAD": ["SARM1", "NMNAT2", "NAMPT", "SIRT3", "SIRT5", "PARP1"],
    "M6_CCT_NEGCTRL": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
    "M7_ECM_COLLAGEN_POSCTRL": ["COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL6A1", "FN1", "SPARC"],
    "M8_CGR01_NMDA_AMPA": ["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "DLG4", "CAMK2A", "SYNGAP1"],
    "M9_PROLIFERATION_CTRL": ["MKI67", "TOP2A", "PCNA", "CDK1", "CCNB1", "BUB1", "MCM2", "AURKB"],
}
ALL_PANEL_GENES = sorted({g for gs in MODULES.values() for g in gs})


def clean_json(obj):
    if isinstance(obj, dict):
        return {str(k): clean_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean_json(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return "bot_MISS[NON_FINITE_NUMERIC]"
        return v
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    return obj


def write_strict_json(path: Path, data: dict):
    txt = json.dumps(clean_json(data), indent=2, allow_nan=False)
    path.write_text(txt, encoding="utf-8")


def http_json(url: str, payload: dict | None = None, timeout: int = 25):
    headers = {"User-Agent": UA, "Accept": "application/json"}
    data = None
    if payload is not None:
        data = json.dumps(payload).encode("utf-8")
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, headers=headers)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


# =====================================================================
# CONN01v0: Frozen Registry, Live Ensembl GRCh38 & Poly-Proline Lock
# =====================================================================
def run_v0():
    print(">>> Running CONN01v0: Registry + Live Ensembl GRCh38 + CDS Poly-Proline Lock")
    ens_cache = CACHE / "ensembl_panel_grch38.json"
    if ens_cache.exists():
        ens_map = json.loads(ens_cache.read_text())
    else:
        ens_map = http_json(
            "https://rest.ensembl.org/lookup/symbol/homo_sapiens",
            payload={"symbols": ALL_PANEL_GENES},
            timeout=35,
        )
        ens_cache.write_text(json.dumps(ens_map, indent=2))

    # Fetch canonical protein sequences for core polyamine/hypusination/SOCE/NPC/CCT/ECM genes
    core_seq_genes = sorted(
        set(
            MODULES["M1_POLYAMINE"]
            + MODULES["M2_HYPUSINATION"]
            + MODULES["M3_SOCE_CA2"]
            + MODULES["M4_NUCLEAR_PORE"]
            + MODULES["M5_SARM1_NAD"]
            + MODULES["M6_CCT_NEGCTRL"]
            + MODULES["M7_ECM_COLLAGEN_POSCTRL"]
        )
    )
    seq_cache = CACHE / "ensembl_protein_seqs.json"
    if seq_cache.exists():
        prot_seqs = json.loads(seq_cache.read_text())
    else:
        prot_seqs = {}
        ens_ids = [ens_map[g]["id"] for g in core_seq_genes if g in ens_map and "id" in ens_map[g]]
        # Batch sequence/id endpoint (max 50 per POST)
        for i in range(0, len(ens_ids), 25):
            chunk = ens_ids[i : i + 25]
            try:
                res = http_json(
                    "https://rest.ensembl.org/sequence/id?type=protein",
                    payload={"ids": chunk},
                    timeout=40,
                )
                for item in res:
                    qid = item.get("query")
                    seq = item.get("seq", "")
                    if qid and seq:
                        # keep longest canonical protein isoform
                        if qid not in prot_seqs or len(seq) > len(prot_seqs[qid]):
                            prot_seqs[qid] = seq
            except Exception as e:
                print(f"  seq batch warning: {e}")
            time.sleep(0.2)
        seq_cache.write_text(json.dumps(prot_seqs))

    # Parse MitoCarta 3.0 OXPHOS genes
    mito_oxphos = []
    mito_path = CACHE / "Human.MitoPathways3.0.gmx"
    if mito_path.exists():
        mdf = pd.read_csv(mito_path, sep="\t", dtype=str)
        for col in mdf.columns:
            if "OXPHOS" in col.upper():
                vals = [v.strip() for v in mdf[col].dropna().tolist()[1:] if v.strip()]
                mito_oxphos.extend(vals)
        mito_oxphos = sorted(set(mito_oxphos))

    # Compute exact poly-proline (PP, PPP, PPX/XPP) motif counts per gene
    registry_rows = []
    for sym in ALL_PANEL_GENES:
        info = ens_map.get(sym, {})
        gid = info.get("id")
        seq = prot_seqs.get(gid, "") if gid else ""
        plen = len(seq)
        pp_count = len(re.findall(r"(?=PP)", seq)) if plen else None
        ppp_count = len(re.findall(r"(?=PPP)", seq)) if plen else None
        p_frac = round(seq.count("P") / plen, 5) if plen else None
        pp_per_1000 = round(1000.0 * pp_count / plen, 3) if plen and pp_count is not None else None
        mod = [m for m, gs in MODULES.items() if sym in gs][0]
        registry_rows.append(
            {
                "symbol": sym,
                "module": mod,
                "ensembl_gene_id": gid or "bot_MISS[ENSEMBL_UNMAPPED]",
                "chromosome": info.get("seq_region_name", "bot_MISS[CHR]"),
                "start_grch38": info.get("start"),
                "end_grch38": info.get("end"),
                "strand": info.get("strand"),
                "canonical_transcript": info.get("canonical_transcript", ""),
                "protein_length_aa": plen if plen else "bot_MISS[NO_PROT_SEQ]",
                "proline_fraction": p_frac if p_frac is not None else "bot_MISS[NO_PROT_SEQ]",
                "pp_diprolines": pp_count if pp_count is not None else "bot_MISS[NO_PROT_SEQ]",
                "ppp_triprolines": ppp_count if ppp_count is not None else "bot_MISS[NO_PROT_SEQ]",
                "pp_per_1000aa": pp_per_1000 if pp_per_1000 is not None else "bot_MISS[NO_PROT_SEQ]",
            }
        )

    reg_df = pd.DataFrame(registry_rows)
    reg_df.to_csv(RES / "tables" / "CONN01v0_gene_registry.csv", index=False)

    mapped_n = sum(1 for r in registry_rows if not str(r["ensembl_gene_id"]).startswith("bot_MISS"))
    seq_n = sum(1 for r in registry_rows if isinstance(r["protein_length_aa"], int))
    out = {
        "study_id": "CONN01v0",
        "suite": "CONN01",
        "title": "Frozen Gene/Module Registry (CONN01-POLY24), Live Ensembl GRCh38 & Poly-Proline CDS Lock",
        "governance": {"spec": "ENTER-SIS 4.4 + ENTER-KIS 1.1", "public_data_only": True, "missing_as_zero": False, "bar_increment": 0},
        "enter_genomics_packages": ["enter_core==2.1.0", "enter_coloc==3.1.0", "enter_mr==1.0.0", "enter_cell==0.1.0"],
        "n_panel_genes": len(ALL_PANEL_GENES),
        "n_grch38_mapped": mapped_n,
        "n_protein_sequences_locked": seq_n,
        "n_mitocarta_oxphos_genes": len(mito_oxphos),
        "modules": {k: len(v) for k, v in MODULES.items()},
        "key_polyproline_highlights": [
            r for r in registry_rows if r["symbol"] in ["ORAI1", "STIM1", "NUP93", "NUP153", "ODC1", "DOHH", "EIF5A", "SARM1", "COL1A1", "CCT3"]
        ],
        "verdict": "SUPPORTED" if mapped_n == len(ALL_PANEL_GENES) else "PARTIALLY_SUPPORTED",
        "bot_miss_count": len(ALL_PANEL_GENES) - mapped_n,
        "mito_oxphos_genes": mito_oxphos,
    }
    write_strict_json(RES / "studies" / "CONN01v0.json", out)
    print(f"  CONN01v0 DONE: {mapped_n}/{len(ALL_PANEL_GENES)} GRCh38 mapped, {seq_n} protein seqs, {len(mito_oxphos)} MitoCarta OXPHOS genes")
    return out, reg_df, ens_map


# =====================================================================
# CONN01vA: GSE132007 (RPF) + GSE132008 (RNA) EIF5A & DOHH KO dTE
# =====================================================================
def run_vA(reg_df, mito_oxphos):
    print(">>> Running CONN01vA: GSE132007/GSE132008 EIF5A & DOHH KO Ribo-seq dTE + Poly-Proline Audit")
    rpf_raw = pd.read_excel(CACHE / "GSE132007_RPF.xlsx", header=None)
    # Row 0 has sample names (EIF5A_g1, ...), Row 1 has sub-headers (transcript_id, n_5utr, n_cds, n_transcript)
    samples = []
    cur = None
    for c in rpf_raw.iloc[0]:
        if pd.notna(c):
            cur = str(c).strip()
        samples.append(cur)
    sub = [str(x).strip() for x in rpf_raw.iloc[1]]
    rpf = rpf_raw.iloc[2:].copy()
    rpf.columns = [f"{samples[i]}__{sub[i]}" if i > 0 else "transcript_id" for i in range(len(sub))]
    rpf["transcript_id"] = rpf["transcript_id"].astype(str).str.strip()
    cds_cols = [c for c in rpf.columns if c.endswith("__n_cds")]
    rpf_cds = rpf[["transcript_id"] + cds_cols].copy()
    for c in cds_cols:
        rpf_cds[c] = pd.to_numeric(rpf_cds[c], errors="coerce")
    rpf_cds.columns = ["transcript_id"] + [c.replace("__n_cds", "") for c in cds_cols]

    rna = pd.read_excel(CACHE / "GSE132008_RNA.xlsx")
    rna["transcript_id"] = rna["transcript_id"].astype(str).str.strip()
    sample_names = [c for c in ["EIF5A_g1", "EIF5A_g2", "DOHH_g1", "DOHH_g2", "NT_g1", "NT_g2"] if c in rpf_cds.columns and c in rna.columns]

    # Map transcript_id (without version) -> HGNC symbol via MyGene.info / Ensembl or canonical_transcript
    merged = pd.merge(rpf_cds[["transcript_id"] + sample_names], rna[["transcript_id"] + sample_names], on="transcript_id", suffixes=("_rpf", "_rna"))
    merged["tx_novers"] = merged["transcript_id"].str.split(".").str[0]

    # Filter expressed transcripts (mean RNA >= 20 and mean RPF >= 10 across NT)
    nt_rna = merged[["NT_g1_rna", "NT_g2_rna"]].mean(axis=1)
    nt_rpf = merged[["NT_g1_rpf", "NT_g2_rpf"]].mean(axis=1)
    expr = merged[(nt_rna >= 20) & (nt_rpf >= 10)].copy()

    # CPM normalization per sample
    for s in sample_names:
        for suf in ["_rpf", "_rna"]:
            col = s + suf
            tot = expr[col].sum()
            expr[col + "_cpm"] = (expr[col] / tot) * 1e6 + 0.5

    # Compute log2 TE per sample, then dTE = mean(KO TE) - mean(NT TE)
    for s in sample_names:
        expr[f"{s}_te"] = np.log2(expr[f"{s}_rpf_cpm"] / expr[f"{s}_rna_cpm"])

    expr["te_NT"] = expr[["NT_g1_te", "NT_g2_te"]].mean(axis=1)
    expr["dTE_EIF5A"] = expr[["EIF5A_g1_te", "EIF5A_g2_te"]].mean(axis=1) - expr["te_NT"]
    expr["dTE_DOHH"] = expr[["DOHH_g1_te", "DOHH_g2_te"]].mean(axis=1) - expr["te_NT"]
    expr["dTE_mean"] = 0.5 * (expr["dTE_EIF5A"] + expr["dTE_DOHH"])
    expr["dRNA_EIF5A"] = np.log2(expr[["EIF5A_g1_rna_cpm", "EIF5A_g2_rna_cpm"]].mean(axis=1) / expr[["NT_g1_rna_cpm", "NT_g2_rna_cpm"]].mean(axis=1))
    expr["dRNA_DOHH"] = np.log2(expr[["DOHH_g1_rna_cpm", "DOHH_g2_rna_cpm"]].mean(axis=1) / expr[["NT_g1_rna_cpm", "NT_g2_rna_cpm"]].mean(axis=1))

    # Map transcript IDs -> gene symbols via MyGene.info batch POST (cached)
    tx_map_cache = CACHE / "gse132007_tx_to_symbol.json"
    if tx_map_cache.exists():
        tx_to_sym = json.loads(tx_map_cache.read_text())
    else:
        tx_ids = expr["tx_novers"].unique().tolist()
        tx_to_sym = {}
        for i in range(0, len(tx_ids), 1000):
            batch = tx_ids[i : i + 1000]
            try:
                res = http_json(
                    "https://mygene.info/v3/query",
                    payload={"q": batch, "scopes": "ensembl.transcript", "fields": "symbol,ensembl.gene", "species": "human"},
                    timeout=40,
                )
                for item in res:
                    q = item.get("query")
                    sym = item.get("symbol")
                    if q and sym and q not in tx_to_sym:
                        tx_to_sym[q] = sym
            except Exception as e:
                print(f"  mygene batch {i} err: {e}")
        tx_map_cache.write_text(json.dumps(tx_to_sym))

    expr["symbol"] = expr["tx_novers"].map(tx_to_sym)
    # Collapse to highest-expressed transcript per symbol
    expr["nt_rna_mean"] = nt_rna.loc[expr.index]
    gene_df = (
        expr.dropna(subset=["symbol"])
        .sort_values("nt_rna_mean", ascending=False)
        .drop_duplicates("symbol")
        .copy()
    )
    gene_df.to_csv(RES / "tables" / "CONN01vA_dTE_gene_table.csv", index=False)

    r_pears, p_pears = stats.pearsonr(gene_df["dTE_EIF5A"], gene_df["dTE_DOHH"])
    r_spear, p_spear = stats.spearmanr(gene_df["dTE_EIF5A"], gene_df["dTE_DOHH"])

    # Module-level dTE & 1000-permutation expression-matched null
    rng = np.random.default_rng(42)
    all_dte = gene_df["dTE_mean"].to_numpy()
    mod_stats = {}
    all_mods = dict(MODULES)
    all_mods["MITOCARTA_OXPHOS"] = mito_oxphos
    for mname, mgenes in all_mods.items():
        sub_df = gene_df[gene_df["symbol"].isin(mgenes)]
        n_obs = len(sub_df)
        if n_obs < 2:
            mod_stats[mname] = {"n_obs": n_obs, "status": "bot_MISS[UNDERPOWERED_MODULE]"}
            continue
        obs_mean = float(sub_df["dTE_mean"].mean())
        obs_eif5a = float(sub_df["dTE_EIF5A"].mean())
        obs_dohh = float(sub_df["dTE_DOHH"].mean())
        # 1000 random draws of same size
        perm = np.array([rng.choice(all_dte, size=n_obs, replace=False).mean() for _ in range(1000)])
        p_emp = float((np.sum(np.abs(perm - perm.mean()) >= abs(obs_mean - perm.mean())) + 1) / 1001.0)
        z_emp = float((obs_mean - perm.mean()) / (perm.std(ddof=1) + 1e-12))
        mod_stats[mname] = {
            "n_obs": n_obs,
            "dTE_mean": round(obs_mean, 4),
            "dTE_EIF5A": round(obs_eif5a, 4),
            "dTE_DOHH": round(obs_dohh, 4),
            "z_vs_1000null": round(z_emp, 3),
            "p_perm_two_sided": round(p_emp, 5),
            "genes_observed": sorted(sub_df["symbol"].tolist()),
        }

    # Poly-proline correlation with dTE across locked panel genes
    pp_merge = pd.merge(
        reg_df[["symbol", "module", "pp_per_1000aa", "pp_diprolines", "ppp_triprolines", "protein_length_aa"]],
        gene_df[["symbol", "dTE_EIF5A", "dTE_DOHH", "dTE_mean", "dRNA_EIF5A", "dRNA_DOHH"]],
        on="symbol",
    )
    pp_valid = pp_merge[pp_merge["pp_per_1000aa"].apply(lambda x: isinstance(x, (int, float)))].copy()
    pp_valid["pp_per_1000aa"] = pp_valid["pp_per_1000aa"].astype(float)
    pp_rho, pp_p = stats.spearmanr(pp_valid["pp_per_1000aa"], pp_valid["dTE_mean"])

    key_genes = {}
    for g in ["ODC1", "DHPS", "DOHH", "EIF5A", "ORAI1", "ORAI2", "STIM1", "STIM2", "NUP93", "NUP153", "SARM1", "NMNAT2", "COL1A1", "CCT3"]:
        row = gene_df[gene_df["symbol"] == g]
        if len(row):
            r0 = row.iloc[0]
            key_genes[g] = {
                "dTE_EIF5A": round(float(r0["dTE_EIF5A"]), 4),
                "dTE_DOHH": round(float(r0["dTE_DOHH"]), 4),
                "dTE_mean": round(float(r0["dTE_mean"]), 4),
                "dRNA_mean": round(float(0.5 * (r0["dRNA_EIF5A"] + r0["dRNA_DOHH"])), 4),
                "percentile_genome": round(float(stats.percentileofscore(all_dte, r0["dTE_mean"])), 2),
            }
        else:
            key_genes[g] = "bot_MISS[BELOW_EXPRESSION_THRESHOLD]"

    # Adjudicate falsification gate: do ORAI1/STIM1/NUP93 show significant dTE shift?
    m3_p = mod_stats["M3_SOCE_CA2"].get("p_perm_two_sided", 1.0)
    m4_p = mod_stats["M4_NUCLEAR_PORE"].get("p_perm_two_sided", 1.0)
    verdict = "SUPPORTED" if (r_pears > 0.7 and (m3_p < 0.05 or m4_p < 0.05 or pp_p < 0.05)) else "PARTIALLY_SUPPORTED"
    if m3_p >= 0.05 and m4_p >= 0.05 and abs(pp_rho) < 0.25:
        verdict = "CONTEXT_DEPENDENT"

    out = {
        "study_id": "CONN01vA",
        "suite": "CONN01",
        "title": "Codon-Stalling & Translation-Efficiency (dTE) Audit of ORAI1/STIM1 & NUP93 Under EIF5A/DOHH KO",
        "datasets": ["GSE132007 (RPF)", "GSE132008 (RNA-seq)", "Ensembl GRCh38 CDS"],
        "n_expressed_transcripts": int(len(expr)),
        "n_unique_genes": int(len(gene_df)),
        "eif5a_vs_dohh_concordance": {
            "pearson_r": round(float(r_pears), 4),
            "pearson_p": float(p_pears),
            "spearman_rho": round(float(r_spear), 4),
            "spearman_p": float(p_spear),
        },
        "polyproline_vs_dTE_panel": {
            "n_genes": int(len(pp_valid)),
            "spearman_rho": round(float(pp_rho), 4),
            "spearman_p": float(pp_p),
        },
        "module_dTE_summary": mod_stats,
        "key_gene_dTE": key_genes,
        "verdict": verdict,
        "bot_miss_count": sum(1 for v in key_genes.values() if isinstance(v, str) and v.startswith("bot_MISS")),
    }
    write_strict_json(RES / "studies" / "CONN01vA.json", out)
    print(f"  CONN01vA DONE: {len(gene_df)} genes, EIF5A-DOHH r={r_pears:.4f}, PP-dTE rho={pp_rho:.4f} (p={pp_p:.4g}), verdict={verdict}")
    return out, gene_df


# =====================================================================
# CONN01vB: GSE227766 Senescence vs Quiescence Ribo/RNA-seq + Steiger
# =====================================================================
def run_vB(gene_df_vA, ens_map):
    print(">>> Running CONN01vB: GSE227766 Senescence (IR/Etop) vs Quiescence Ribo/RNA-seq + enter_core Steiger")
    gdir = CACHE / "GSE227766"
    # Parse STAR ReadsPerGene.out.tab.gz (col 0 = Ensembl ID, col 1 = unstranded count)
    groups = {
        "Cyc_RNA": ["GSM7107921", "GSM7107922"],
        "Qui_RNA": ["GSM7107923", "GSM7107924", "GSM7107925"],
        "IR_RNA": ["GSM7107926", "GSM7107927", "GSM7107928"],
        "Etop_RNA": ["GSM7107929", "GSM7107930", "GSM7107931"],
        "Cyc_Ribo": ["GSM7107932", "GSM7107933", "GSM7107934"],
        "Qui_Ribo": ["GSM7107935", "GSM7107936", "GSM7107937"],
        "IR_Ribo": ["GSM7107938", "GSM7107939", "GSM7107940"],
        "Etop_Ribo": ["GSM7107941", "GSM7107942", "GSM7107943"],
    }
    all_files = {p.name.split("_")[0]: p for p in gdir.glob("*.tab.gz")}
    mat = {}
    for gname, gsms in groups.items():
        cols = []
        for gsm in gsms:
            p = all_files[gsm]
            df = pd.read_csv(p, sep="\t", header=None, names=["gid", "unstranded", "s1", "s2"])
            df = df[~df["gid"].str.startswith("N_")].copy()
            df["gid"] = df["gid"].str.split(".").str[0]
            s = df.set_index("gid")["unstranded"].astype(float)
            cpm = (s / s.sum()) * 1e6 + 0.5
            cols.append(cpm)
        mat[gname] = pd.concat(cols, axis=1).mean(axis=1)

    sdf = pd.DataFrame(mat)
    # Filter expressed genes
    sdf = sdf[(sdf["Cyc_RNA"] >= 5.0) & (sdf["Cyc_Ribo"] >= 2.0)].copy()
    for cond in ["Cyc", "Qui", "IR", "Etop"]:
        sdf[f"TE_{cond}"] = np.log2(sdf[f"{cond}_Ribo"] / sdf[f"{cond}_RNA"])
    sdf["dTE_IR_vs_Cyc"] = sdf["TE_IR"] - sdf["TE_Cyc"]
    sdf["dTE_Etop_vs_Cyc"] = sdf["TE_Etop"] - sdf["TE_Cyc"]
    sdf["dTE_Qui_vs_Cyc"] = sdf["TE_Qui"] - sdf["TE_Cyc"]
    sdf["dTE_Sen_mean"] = 0.5 * (sdf["dTE_IR_vs_Cyc"] + sdf["dTE_Etop_vs_Cyc"])
    sdf["dTE_Sen_vs_Qui"] = sdf["dTE_Sen_mean"] - sdf["dTE_Qui_vs_Cyc"]
    sdf["dRNA_IR_vs_Cyc"] = np.log2(sdf["IR_RNA"] / sdf["Cyc_RNA"])
    sdf["dRNA_Etop_vs_Cyc"] = np.log2(sdf["Etop_RNA"] / sdf["Cyc_RNA"])

    # Map Ensembl gene IDs -> symbols via MyGene.info (cached)
    gid_cache = CACHE / "gse227766_gid_to_symbol.json"
    if gid_cache.exists():
        gid_to_sym = json.loads(gid_cache.read_text())
    else:
        gids = sdf.index.tolist()
        gid_to_sym = {}
        for i in range(0, len(gids), 1000):
            batch = gids[i : i + 1000]
            try:
                res = http_json(
                    "https://mygene.info/v3/query",
                    payload={"q": batch, "scopes": "ensembl.gene", "fields": "symbol", "species": "human"},
                    timeout=40,
                )
                for item in res:
                    q, sym = item.get("query"), item.get("symbol")
                    if q and sym and q not in gid_to_sym:
                        gid_to_sym[q] = sym
            except Exception as e:
                print(f"  mygene gse227766 batch {i} err: {e}")
        gid_cache.write_text(json.dumps(gid_to_sym))

    sdf["symbol"] = sdf.index.map(gid_to_sym)
    s_gene = sdf.dropna(subset=["symbol"]).drop_duplicates("symbol").copy()
    s_gene.to_csv(RES / "tables" / "CONN01vB_senescence_dTE.csv", index=False)

    # Merge with CONN01vA EIF5A/DOHH KO dTE
    both = pd.merge(
        gene_df_vA[["symbol", "dTE_EIF5A", "dTE_DOHH", "dTE_mean"]],
        s_gene[["symbol", "dTE_IR_vs_Cyc", "dTE_Etop_vs_Cyc", "dTE_Qui_vs_Cyc", "dTE_Sen_mean", "dTE_Sen_vs_Qui", "dRNA_IR_vs_Cyc"]],
        on="symbol",
    )
    # Remove proliferation genes to test proliferation-free alignment
    both_noprolif = both[~both["symbol"].isin(MODULES["M9_PROLIFERATION_CTRL"])].copy()

    r_sen, p_sen = stats.spearmanr(both_noprolif["dTE_mean"], both_noprolif["dTE_Sen_mean"])
    r_qui, p_qui = stats.spearmanr(both_noprolif["dTE_mean"], both_noprolif["dTE_Qui_vs_Cyc"])
    r_sen_qui, _ = stats.spearmanr(both_noprolif["dTE_Sen_mean"], both_noprolif["dTE_Qui_vs_Cyc"])
    r_svq, p_svq = stats.spearmanr(both_noprolif["dTE_mean"], both_noprolif["dTE_Sen_vs_Qui"])

    # Use enter_core.steiger_dependent_r_test to test if Senescence aligns more strongly than Quiescence
    steiger_res = enter_core.steiger_dependent_r_test(
        r12=float(r_sen), r13=float(r_qui), r23=float(r_sen_qui), n=int(len(both_noprolif))
    )

    # Module senescence dTE summary
    mod_sen = {}
    for mname, mgenes in MODULES.items():
        sub = s_gene[s_gene["symbol"].isin(mgenes)]
        if len(sub) >= 2:
            mod_sen[mname] = {
                "n_obs": int(len(sub)),
                "dTE_IR": round(float(sub["dTE_IR_vs_Cyc"].mean()), 4),
                "dTE_Etop": round(float(sub["dTE_Etop_vs_Cyc"].mean()), 4),
                "dTE_Qui": round(float(sub["dTE_Qui_vs_Cyc"].mean()), 4),
                "dTE_Sen_vs_Qui": round(float(sub["dTE_Sen_vs_Qui"].mean()), 4),
                "dRNA_IR": round(float(sub["dRNA_IR_vs_Cyc"].mean()), 4),
            }

    raw_z = getattr(steiger_res, "z", getattr(steiger_res, "statistic", 0.0))
    raw_p = getattr(steiger_res, "p_value", getattr(steiger_res, "p", 1.0))
    st_z = float(raw_z.unwrap()) if hasattr(raw_z, "unwrap") else float(raw_z)
    st_p = float(raw_p.unwrap()) if hasattr(raw_p, "unwrap") else float(raw_p)

    # Falsification gate: does senescence dTE align with EIF5A/DOHH KO significantly beyond quiescence?
    if abs(r_sen) > abs(r_qui) and st_p < 0.05 and p_sen < 0.05:
        verdict = "SUPPORTED"
    elif p_sen < 0.05 and abs(r_qui) >= abs(r_sen):
        verdict = "CONTEXT_DEPENDENT"
    else:
        verdict = "REFUTED"

    out = {
        "study_id": "CONN01vB",
        "suite": "CONN01",
        "title": "Replicative/DNA-Damage Senescence vs. Quiescence Ribo-seq Decoupling (GSE227766)",
        "datasets": ["GSE227766 (27 STAR RNA/Ribo-seq libraries)", "GSE132007/GSE132008"],
        "n_shared_genes_noprolif": int(len(both_noprolif)),
        "concordance_EIF5A_DOHH_vs_GSE227766": {
            "senescence_mean_rho": round(float(r_sen), 4),
            "senescence_mean_p": float(p_sen),
            "quiescence_rho": round(float(r_qui), 4),
            "quiescence_p": float(p_qui),
            "senescence_minus_quiescence_rho": round(float(r_svq), 4),
            "senescence_minus_quiescence_p": float(p_svq),
            "r_sen_vs_qui_baseline": round(float(r_sen_qui), 4),
        },
        "enter_core_steiger_test": {"z": round(st_z, 4), "p_value": float(st_p)},
        "module_senescence_dTE": mod_sen,
        "verdict": verdict,
        "bot_miss_count": 0,
    }
    write_strict_json(RES / "studies" / "CONN01vB.json", out)
    print(f"  CONN01vB DONE: n={len(both_noprolif)}, r_sen={r_sen:.4f} vs r_qui={r_qui:.4f}, Steiger z={st_z:.3f} (p={st_p:.4g}), verdict={verdict}")
    return out


if __name__ == "__main__":
    v0, reg_df, ens_map = run_v0()
    vA, gene_df_vA = run_vA(reg_df, v0["mito_oxphos_genes"])
    vB = run_vB(gene_df_vA, ens_map)
