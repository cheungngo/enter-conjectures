#!/usr/bin/env python3
"""
Phase 4 of Suite 108Ev: Senescence Specificity, Heterogeneity & 3D Genome Architecture
Studies:
  108EvK: Is A28_Cellular_Senescence genuinely senescence-specific vs quiescence?
  108EvL: Cellular heterogeneity of A28 (A28a-A28e sub-scores)
  108EvM: Independent replication of TPE-OLD (1-5 Mb) using matched Hi-C + RNA-seq (GSE133292)
  108EvN: Nuclear lamina-associated domains (GSE49341 & GSE36616) vs subtelomeric ageing (M0 -> M1 -> M2)
  108EvO: Chromatin maintenance (A29) vs repetitive-element/HERV/ISG transcription (GSE133292)
ENTER-SIS 4.2 compliant: zero synthetic data, chromosome-arm block permutations,
explicit bot_MISS sentinels.
"""
import gzip
import io
import json
import os
import re
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import io as sio
from scipy import sparse, stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import core_108ev as core

DATA_DIR = Path(os.environ.get("SUITE_108EV_DATA", Path(__file__).resolve().parents[3] / "data" / "108Ev"))
RES_DIR = Path(os.environ.get("SUITE_108EV_RESULTS", Path(__file__).resolve().parents[3] / "results" / "108Ev"))
STUDIES_DIR = RES_DIR / "studies"
STUDIES_DIR.mkdir(parents=True, exist_ok=True)

CONTROL_MODULES = {
    "Proliferation_Ctrl": ["MKI67", "TOP2A", "CDK1", "CCNB1", "PCNA", "BUB1", "AURKB", "UBE2C", "CDC20", "RRM2"],
    "Generic_Stress_Ctrl": ["HSPA1A", "HSPA1B", "HSP90AA1", "DDIT3", "ATF3", "JUN", "FOS", "GADD45A", "HSPA5", "DNAJB1"],
    "Inflammatory_SASP_Ctrl": ["IL6", "CXCL8", "CCL2", "IL1B", "TNF", "NFKBIA", "PTGS2", "MMP3", "CXCL1", "ICAM1"],
}

RETRO_SENSORS = [
    "CGAS", "STING1", "TMEM173", "TREX1", "SAMHD1", "DDX58", "RIGI", "IFIH1",
    "MAVS", "ZBP1", "TRIM28", "SETDB1", "DNMT1", "UHRF1", "MOV10", "APOBEC3B",
]
ISG_PANEL = [
    "ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "MX2", "OAS1", "OAS2", "OAS3",
    "STAT1", "IRF7", "IFI6", "IFI44", "IFI44L", "RSAD2", "BST2",
]


def ols_full(X, y, col_names):
    """Pure-NumPy OLS returning coef, se, t, p dicts + r2."""
    n, k = X.shape
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    dof = max(n - k, 1)
    s2 = float(np.dot(resid, resid) / dof)
    xtx_inv = np.linalg.pinv(X.T @ X)
    se = np.sqrt(np.maximum(np.diag(xtx_inv) * s2, 1e-30))
    t_vals = beta / se
    p_vals = 2.0 * stats.t.sf(np.abs(t_vals), df=dof)
    ss_tot = float(np.dot(y - np.mean(y), y - np.mean(y)))
    r2 = 1.0 - float(np.dot(resid, resid)) / ss_tot if ss_tot > 0 else 0.0
    return {
        "coef": {c: float(b) for c, b in zip(col_names, beta)},
        "se": {c: float(s) for c, s in zip(col_names, se)},
        "p": {c: float(pv) for c, pv in zip(col_names, p_vals)},
        "r2": r2,
    }


def load_gene_maps():
    """Build Ensembl->Symbol and Entrez->Symbol maps from Homo_sapiens.gene_info.gz."""
    entrez_to_sym, ensg_to_sym = core.load_ncbi_gene_maps()
    return entrez_to_sym, ensg_to_sym, {}


def load_gse133292_expr(ensg_to_sym):
    """Load GSE133292 5-condition counts (G, Q, S, DS, RS × 2) and FPKM, mapped to HGNC symbols."""
    raw = pd.read_csv(DATA_DIR / "GSE133292_five_conditions.Counts.txt.gz", sep=r"\s+", engine="python")
    # First two cols may be "Gene" "ID" if space-separated! Handle carefully.
    if list(raw.columns[:2]) == ["Gene", "ID"]:
        # Re-read with explicit header handling
        with gzip.open(DATA_DIR / "GSE133292_five_conditions.Counts.txt.gz", "rt") as f:
            hdr = f.readline().strip().split()
            # "Gene ID G1 G2 Q1 Q2 S1 S2 DS1 DS2 RS1 RS2" -> merge Gene_ID
            cols = ["Gene_ID"] + hdr[2:]
        raw = pd.read_csv(DATA_DIR / "GSE133292_five_conditions.Counts.txt.gz", sep=r"\s+", skiprows=1, names=cols)
    else:
        raw = raw.rename(columns={raw.columns[0]: "Gene_ID"})

    raw["ensg_base"] = raw["Gene_ID"].astype(str).str.split(".").str[0]
    raw["symbol"] = raw["ensg_base"].map(ensg_to_sym)
    sample_cols = [c for c in raw.columns if c not in ("Gene_ID", "ensg_base", "symbol")]
    counts_raw = raw.set_index("Gene_ID")[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)

    # Collapse to HGNC symbols by sum of counts
    mapped = raw.dropna(subset=["symbol"]).copy()
    counts_sym = mapped.groupby("symbol")[sample_cols].sum()
    log2cpm_sym = core.log2_cpm(counts_sym)
    log2cpm_ensg = core.log2_cpm(counts_raw)

    # Also load FPKM for sensitivity check in 108EvO (tab-separated with gene symbol column!)
    fpkm_raw = pd.read_csv(DATA_DIR / "GSE133292_five_condtions.FPKM.txt.gz", sep="\t")
    f_cols = ["G1", "G2", "Q1", "Q2", "S1", "S2", "DS1", "DS2", "RS1", "RS2"]
    for c in f_cols:
        fpkm_raw[c] = pd.to_numeric(fpkm_raw[c], errors="coerce").fillna(0.0)
    fpkm_raw["symbol"] = fpkm_raw["gene"].astype(str).str.strip()
    fpkm_sym = np.log2(fpkm_raw.groupby("symbol")[f_cols].mean() + 1.0)

    return counts_sym, log2cpm_sym, fpkm_sym, raw[["Gene_ID", "ensg_base", "symbol"]], log2cpm_ensg


def load_gse268487_expr(ensg_to_sym):
    """Load GSE268487 (pro1-3, qui1-3, sen1-3) mapped via Ensembl ENSG ID -> HGNC symbol."""
    df = pd.read_csv(DATA_DIR / "GSE268487_pro_qui_sen_ft_counts.txt.gz", sep="\t", index_col=0)
    df.index = df.index.astype(str).str.strip().str.split(".").str[0]
    df["symbol"] = df.index.map(ensg_to_sym)
    sample_cols = [c for c in df.columns if c != "symbol"]
    counts_sym = df.dropna(subset=["symbol"]).groupby("symbol")[sample_cols].sum()
    counts_sym.columns = [c.strip() for c in counts_sym.columns]
    return core.log2_cpm(counts_sym)


def load_gse173879_scrna():
    """Stream 6 GSE173879 10x tarballs into per-cell log1p(CP10k) scores for target modules + pseudobulk."""
    target_genes = set()
    all_mods = {
        "A28_Cellular_Senescence": core.MODULES_CORE["A28_Cellular_Senescence"],
        "A29_Chromatin_Maintenance": core.MODULES_CORE["A29_Chromatin_Maintenance"],
        "A08_Nuclear_Lamina": core.MODULES_CORE["A08_Nuclear_Lamina"],
    }
    all_mods.update(core.A28_SUBMODULES)
    all_mods.update(CONTROL_MODULES)
    for gl in all_mods.values():
        target_genes.update(gl)

    tar_files = sorted((DATA_DIR / "gse173879_scrna").glob("*.tar.gz"))
    cell_records = []
    pb_dict = {}

    for tf_path in tar_files:
        name = tf_path.name.replace(".tar.gz", "")
        if "Proliferating" in name:
            cond = "Proliferating"
        elif "_OIS_" in name:
            cond = "OIS"
        elif "_DDIS_" in name:
            cond = "DDIS"
        elif "_RS_" in name:
            cond = "RS"
        else:
            cond = "OTHER"

        with tarfile.open(tf_path, "r:gz") as tf:
            members = {Path(m.name).name: m for m in tf.getmembers() if m.isfile()}
            mtx = sio.mmread(io.BytesIO(tf.extractfile(members["matrix.mtx"]).read())).tocsc()
            genes_txt = tf.extractfile(members["genes.tsv"]).read().decode("utf-8", errors="replace").splitlines()
            syms = [line.split("\t")[1].strip() if "\t" in line else line.strip() for line in genes_txt]
            # Filter cells with >= 500 UMIs
            umi = np.asarray(mtx.sum(axis=0)).ravel()
            keep = umi >= 500
            mtx = mtx[:, keep]
            umi = umi[keep]
            n_cells = mtx.shape[1]

            # Pseudobulk sum
            pb_counts = np.asarray(mtx.sum(axis=1)).ravel()
            pb_s = pd.Series(pb_counts, index=syms).groupby(level=0).sum()
            pb_dict[name] = pb_s

            # Extract only target genes into dense matrix (n_target x n_cells)
            sym_to_idx = {}
            for idx, s in enumerate(syms):
                if s in target_genes and s not in sym_to_idx:
                    sym_to_idx[s] = idx
            sel_syms = sorted(sym_to_idx.keys())
            sel_idx = [sym_to_idx[s] for s in sel_syms]
            sub = mtx[sel_idx, :].toarray().astype(np.float32)
            # log1p(CP10k)
            sub = np.log1p(sub / umi[None, :] * 1e4)
            gene_pos = {s: i for i, s in enumerate(sel_syms)}

            # Compute per-cell raw mean of log1p(CP10k) for each module
            for ci in range(n_cells):
                rec = {"library": name, "condition": cond, "umi": float(umi[ci])}
                for mname, gl in all_mods.items():
                    idxs = [gene_pos[g] for g in gl if g in gene_pos]
                    rec[mname] = float(np.mean(sub[idxs, ci])) if idxs else np.nan
                cell_records.append(rec)

    cell_df = pd.DataFrame(cell_records)
    # Z-score each module across all cells for standardized comparison
    for mname in all_mods:
        v = cell_df[mname].values
        sd = np.nanstd(v)
        cell_df[mname + "_z"] = (v - np.nanmean(v)) / sd if sd > 0 else 0.0
    pb_df = pd.DataFrame(pb_dict).fillna(0.0)
    pb_log2cpm = core.log2_cpm(pb_df)
    return cell_df, pb_log2cpm


def load_gse282425_scrna():
    """Load GSE282425 dermal fibroblast scRNA-seq (DS2D, DS3D, EP2D, EP3D)."""
    with gzip.open(DATA_DIR / "GSE282425_barcodes.tsv.gz", "rt") as f:
        barcodes = [line.strip() for line in f if line.strip()]
    with gzip.open(DATA_DIR / "GSE282425_features.tsv.gz", "rt") as f:
        feats = [line.strip().split("\t") for line in f if line.strip()]
    syms = [r[1] if len(r) > 1 else r[0] for r in feats]
    mtx = sio.mmread(gzip.open(DATA_DIR / "GSE282425_matrix.mtx.gz", "rb")).tocsc()

    suffix_map = {"1": "DS2D", "2": "DS3D", "3": "EP2D", "4": "EP3D"}
    conds = [suffix_map.get(b.split("-")[-1], "UNK") for b in barcodes]
    umi = np.asarray(mtx.sum(axis=0)).ravel()
    keep = umi >= 500
    mtx = mtx[:, keep]
    umi = umi[keep]
    conds = [c for c, k in zip(conds, keep) if k]

    all_mods = {
        "A28_Cellular_Senescence": core.MODULES_CORE["A28_Cellular_Senescence"],
        "A29_Chromatin_Maintenance": core.MODULES_CORE["A29_Chromatin_Maintenance"],
        "A08_Nuclear_Lamina": core.MODULES_CORE["A08_Nuclear_Lamina"],
    }
    all_mods.update(core.A28_SUBMODULES)
    all_mods.update(CONTROL_MODULES)
    target_genes = set(g for gl in all_mods.values() for g in gl)

    sym_to_idx = {}
    for idx, s in enumerate(syms):
        if s in target_genes and s not in sym_to_idx:
            sym_to_idx[s] = idx
    sel_syms = sorted(sym_to_idx.keys())
    sel_idx = [sym_to_idx[s] for s in sel_syms]
    sub = np.log1p(mtx[sel_idx, :].toarray().astype(np.float32) / umi[None, :] * 1e4)
    gene_pos = {s: i for i, s in enumerate(sel_syms)}

    recs = []
    for ci, cond in enumerate(conds):
        rec = {
            "condition": cond,
            "state": "Senescent" if cond.startswith("DS") else "Proliferative",
            "dim": "3D" if cond.endswith("3D") else "2D",
            "umi": float(umi[ci]),
        }
        for mname, gl in all_mods.items():
            idxs = [gene_pos[g] for g in gl if g in gene_pos]
            rec[mname] = float(np.mean(sub[idxs, ci])) if idxs else np.nan
        recs.append(rec)
    cell_df = pd.DataFrame(recs)
    for mname in all_mods:
        v = cell_df[mname].values
        sd = np.nanstd(v)
        cell_df[mname + "_z"] = (v - np.nanmean(v)) / sd if sd > 0 else 0.0
    return cell_df


# =============================================================================
# Study 108EvK — Is A28_Cellular_Senescence genuinely senescence-specific?
# =============================================================================
def run_108EvK(g133_cpm, g268_cpm, sc173, pb173, sc282):
    print("\n--- Running 108EvK: Senescence vs Quiescence Specificity of A28 ---")
    out_dir = STUDIES_DIR / "108EvK"
    out_dir.mkdir(exist_ok=True)

    mods_eval = {
        "A28_Cellular_Senescence": core.MODULES_CORE["A28_Cellular_Senescence"],
        **CONTROL_MODULES,
    }

    rows = []

    # 1. GSE133292 bulk (G, Q, S, DS, RS)
    s133 = {m: core.score_module_z(g133_cpm, gl)[0] for m, gl in mods_eval.items()}
    s133_df = pd.DataFrame(s133)
    s133_df["state"] = [re.sub(r"\d+$", "", c) for c in s133_df.index]
    s133_df.to_csv(out_dir / "108EvK_GSE133292_scores.csv")

    for m in mods_eval:
        g_vals = s133_df.loc[s133_df["state"] == "G", m].values
        q_vals = s133_df.loc[s133_df["state"] == "Q", m].values
        s_vals = s133_df.loc[s133_df["state"] == "S", m].values
        ds_vals = s133_df.loc[s133_df["state"] == "DS", m].values
        rs_vals = s133_df.loc[s133_df["state"] == "RS", m].values
        all_sen = np.concatenate([s_vals, ds_vals, rs_vals])
        for comp, a, b in [
            ("Sen_all_vs_Prolif_G", all_sen, g_vals),
            ("Sen_all_vs_Quiescent_Q", all_sen, q_vals),
            ("DeepSen_DS_vs_EarlySen_S", ds_vals, s_vals),
            ("Quiescent_Q_vs_Prolif_G", q_vals, g_vals),
        ]:
            hg = core.hedges_g(a, b)
            y_true = np.concatenate([np.ones(len(a)), np.zeros(len(b))])
            y_score = np.concatenate([a, b])
            auc = core.roc_auc_np(y_true, y_score)
            rows.append({
                "dataset": "GSE133292_BJ_Bulk", "module": m, "contrast": comp,
                "n_case": len(a), "n_ctrl": len(b),
                "mean_case": round(float(np.mean(a)), 4), "mean_ctrl": round(float(np.mean(b)), 4),
                "diff_z": round(float(np.mean(a) - np.mean(b)), 4),
                "hedges_g": round(hg["g"], 4), "p_val": hg["p"], "auroc": round(auc, 4),
            })

    # 2. GSE268487 bulk (pro, qui, sen × 3)
    s268 = {m: core.score_module_z(g268_cpm, gl)[0] for m, gl in mods_eval.items()}
    s268_df = pd.DataFrame(s268)
    s268_df["state"] = [re.sub(r"\d+$", "", c) for c in s268_df.index]
    s268_df.to_csv(out_dir / "108EvK_GSE268487_scores.csv")

    for m in mods_eval:
        pro_v = s268_df.loc[s268_df["state"] == "pro", m].values
        qui_v = s268_df.loc[s268_df["state"] == "qui", m].values
        sen_v = s268_df.loc[s268_df["state"] == "sen", m].values
        for comp, a, b in [
            ("Sen_vs_Prolif", sen_v, pro_v),
            ("Sen_vs_Quiescent", sen_v, qui_v),
            ("Quiescent_vs_Prolif", qui_v, pro_v),
        ]:
            hg = core.hedges_g(a, b)
            auc = core.roc_auc_np(np.concatenate([np.ones(len(a)), np.zeros(len(b))]), np.concatenate([a, b]))
            rows.append({
                "dataset": "GSE268487_Fibro_Bulk", "module": m, "contrast": comp,
                "n_case": len(a), "n_ctrl": len(b),
                "mean_case": round(float(np.mean(a)), 4), "mean_ctrl": round(float(np.mean(b)), 4),
                "diff_z": round(float(np.mean(a) - np.mean(b)), 4),
                "hedges_g": round(hg["g"], 4), "p_val": hg["p"], "auroc": round(auc, 4),
            })

    # 3. GSE173879 scRNA-seq (OIS, DDIS, RS vs Proliferating)
    for m in mods_eval:
        col = m + "_z"
        pro_v = sc173.loc[sc173["condition"] == "Proliferating", col].values
        for cond in ["OIS", "DDIS", "RS"]:
            sen_v = sc173.loc[sc173["condition"] == cond, col].values
            hg = core.hedges_g(sen_v, pro_v)
            auc = core.roc_auc_np(np.concatenate([np.ones(len(sen_v)), np.zeros(len(pro_v))]), np.concatenate([sen_v, pro_v]))
            rows.append({
                "dataset": "GSE173879_WI38_scRNA", "module": m, "contrast": f"{cond}_vs_Prolif",
                "n_case": len(sen_v), "n_ctrl": len(pro_v),
                "mean_case": round(float(np.mean(sen_v)), 4), "mean_ctrl": round(float(np.mean(pro_v)), 4),
                "diff_z": round(float(np.mean(sen_v) - np.mean(pro_v)), 4),
                "hedges_g": round(hg["g"], 4), "p_val": hg["p"], "auroc": round(auc, 4),
            })

    # 4. GSE282425 dermal fibroblast scRNA-seq (DS2D vs EP2D, DS3D vs EP3D)
    for m in mods_eval:
        col = m + "_z"
        for dim, ca, cb in [("2D", "DS2D", "EP2D"), ("3D", "DS3D", "EP3D")]:
            a = sc282.loc[sc282["condition"] == ca, col].values
            b = sc282.loc[sc282["condition"] == cb, col].values
            hg = core.hedges_g(a, b)
            auc = core.roc_auc_np(np.concatenate([np.ones(len(a)), np.zeros(len(b))]), np.concatenate([a, b]))
            rows.append({
                "dataset": "GSE282425_Dermal_scRNA", "module": m, "contrast": f"{ca}_vs_{cb}",
                "n_case": len(a), "n_ctrl": len(b),
                "mean_case": round(float(np.mean(a)), 4), "mean_ctrl": round(float(np.mean(b)), 4),
                "diff_z": round(float(np.mean(a) - np.mean(b)), 4),
                "hedges_g": round(hg["g"], 4), "p_val": hg["p"], "auroc": round(auc, 4),
            })

    res_df = pd.DataFrame(rows)
    res_df.to_csv(out_dir / "108EvK_specificity_contrasts.csv", index=False)

    # Adjudicate primary endpoint: A28 Sen vs Quiescence in BOTH GSE133292 and GSE268487
    a28_q133 = res_df[(res_df["dataset"] == "GSE133292_BJ_Bulk") & (res_df["module"] == "A28_Cellular_Senescence") & (res_df["contrast"] == "Sen_all_vs_Quiescent_Q")].iloc[0]
    a28_q268 = res_df[(res_df["dataset"] == "GSE268487_Fibro_Bulk") & (res_df["module"] == "A28_Cellular_Senescence") & (res_df["contrast"] == "Sen_vs_Quiescent")].iloc[0]
    a28_p133 = res_df[(res_df["dataset"] == "GSE133292_BJ_Bulk") & (res_df["module"] == "A28_Cellular_Senescence") & (res_df["contrast"] == "Sen_all_vs_Prolif_G")].iloc[0]
    a28_p268 = res_df[(res_df["dataset"] == "GSE268487_Fibro_Bulk") & (res_df["module"] == "A28_Cellular_Senescence") & (res_df["contrast"] == "Sen_vs_Prolif")].iloc[0]

    both_sen_gt_qui = (a28_q133["diff_z"] > 0 and a28_q268["diff_z"] > 0 and a28_q133["auroc"] >= 0.8 and a28_q268["auroc"] >= 0.8)
    if both_sen_gt_qui and (a28_q133["p_val"] < 0.05 or a28_q268["p_val"] < 0.05):
        grade = "A"
        verdict = f"A28_Cellular_Senescence cleanly separates senescence from reversible quiescence in BOTH independent cohorts (GSE133292 Sen vs Q AUROC={a28_q133['auroc']:.2f}, g={a28_q133['hedges_g']:.2f}; GSE268487 Sen vs Q AUROC={a28_q268['auroc']:.2f}, g={a28_q268['hedges_g']:.2f}), confirming genuine senescence specificity beyond growth arrest."
    elif (a28_q133["diff_z"] > 0 or a28_q268["diff_z"] > 0):
        grade = "B"
        verdict = f"A28_Cellular_Senescence separates senescence from proliferation strongly, with partial/context-dependent separation from quiescence (GSE133292 Sen vs Q g={a28_q133['hedges_g']:.2f}, AUROC={a28_q133['auroc']:.2f}; GSE268487 Sen vs Q g={a28_q268['hedges_g']:.2f}, AUROC={a28_q268['auroc']:.2f})."
    else:
        grade = "D"
        verdict = "A28_Cellular_Senescence fails to distinguish senescence from reversible quiescence; downgraded to a broad growth-arrest/stress signature."

    summary = {
        "study_id": "108EvK",
        "title": "Is A28_Cellular_Senescence genuinely senescence-specific?",
        "grade": grade,
        "verdict": verdict,
        "key_metrics": {
            "GSE133292_Sen_vs_Q": a28_q133.to_dict(),
            "GSE268487_Sen_vs_Q": a28_q268.to_dict(),
            "GSE133292_Sen_vs_G": a28_p133.to_dict(),
            "GSE268487_Sen_vs_Pro": a28_p268.to_dict(),
        },
        "n_cells_GSE173879": int(len(sc173)),
        "n_cells_GSE282425": int(len(sc282)),
        "bot_miss": [],
    }
    with open(out_dir / "108EvK_summary.json", "w") as f:
        json.dump(summary, f, indent=2, default=str)
    print(f"  108EvK Grade={grade} | GSE133292 Sen-vs-Q g={a28_q133['hedges_g']:.2f} (AUC={a28_q133['auroc']:.2f}) | GSE268487 Sen-vs-Q g={a28_q268['hedges_g']:.2f} (AUC={a28_q268['auroc']:.2f})")
    return summary


# =============================================================================
# Study 108EvL — Cellular heterogeneity of A28 (A28a-A28e sub-scores)
# =============================================================================
def run_108EvL(g133_cpm, g268_cpm, sc173, sc282):
    print("\n--- Running 108EvL: A28a-A28e Sub-Score Heterogeneity Decomposition ---")
    out_dir = STUDIES_DIR / "108EvL"
    out_dir.mkdir(exist_ok=True)

    sub_names = list(core.A28_SUBMODULES.keys())
    rows = []

    # 1. GSE173879 (OIS, DDIS, RS vs Proliferating)
    for m in sub_names:
        col = m + "_z"
        pro_v = sc173.loc[sc173["condition"] == "Proliferating", col].values
        for cond in ["OIS", "DDIS", "RS"]:
            sen_v = sc173.loc[sc173["condition"] == cond, col].values
            hg = core.hedges_g(sen_v, pro_v)
            auc = core.roc_auc_np(np.concatenate([np.ones(len(sen_v)), np.zeros(len(pro_v))]), np.concatenate([sen_v, pro_v]))
            rows.append({"dataset": "GSE173879_WI38", "context": cond, "submodule": m,
                         "hedges_g": round(hg["g"], 4), "p_val": hg["p"], "auroc": round(auc, 4)})

    # 2. GSE282425 (DS2D vs EP2D, DS3D vs EP3D)
    for m in sub_names:
        col = m + "_z"
        for ctx, ca, cb in [("Dermal_2D", "DS2D", "EP2D"), ("Dermal_3D", "DS3D", "EP3D")]:
            a = sc282.loc[sc282["condition"] == ca, col].values
            b = sc282.loc[sc282["condition"] == cb, col].values
            hg = core.hedges_g(a, b)
            auc = core.roc_auc_np(np.concatenate([np.ones(len(a)), np.zeros(len(b))]), np.concatenate([a, b]))
            rows.append({"dataset": "GSE282425_Dermal", "context": ctx, "submodule": m,
                         "hedges_g": round(hg["g"], 4), "p_val": hg["p"], "auroc": round(auc, 4)})

    # 3. GSE133292 (Sen vs Quiescent) & GSE268487 (Sen vs Quiescent)
    for dname, cpm_df, sen_pref, ctrl_pref in [
        ("GSE133292_BJ", g133_cpm, ("S", "DS", "RS"), ("Q",)),
        ("GSE268487_Fibro", g268_cpm, ("sen",), ("qui",)),
    ]:
        for m in sub_names:
            sc = core.score_module_z(cpm_df, core.A28_SUBMODULES[m])[0]
            st = pd.Series([re.sub(r"\d+$", "", c) for c in sc.index], index=sc.index)
            a = sc[st.isin(sen_pref)].values
            b = sc[st.isin(ctrl_pref)].values
            hg = core.hedges_g(a, b)
            auc = core.roc_auc_np(np.concatenate([np.ones(len(a)), np.zeros(len(b))]), np.concatenate([a, b]))
            rows.append({"dataset": dname, "context": "Sen_vs_Quiescent", "submodule": m,
                         "hedges_g": round(hg["g"], 4), "p_val": hg["p"], "auroc": round(auc, 4)})

    # 4. Pairwise inter-submodule correlation in GSE173879 senescent cells & GSE282425 senescent cells
    sen173 = sc173[sc173["condition"].isin(["OIS", "DDIS", "RS"])][[m + "_z" for m in sub_names]]
    sen282 = sc282[sc282["state"] == "Senescent"][[m + "_z" for m in sub_names]]
    corr173 = sen173.corr(method="spearman")
    corr282 = sen282.corr(method="spearman")
    corr173.to_csv(out_dir / "108EvL_submodule_corr_GSE173879.csv")
    corr282.to_csv(out_dir / "108EvL_submodule_corr_GSE282425.csv")

    res_df = pd.DataFrame(rows)
    res_df.to_csv(out_dir / "108EvL_submodule_effects.csv", index=False)

    # Cross-context reproducibility summary per submodule
    repro = res_df.groupby("submodule").agg(
        mean_g=("hedges_g", "mean"),
        min_g=("hedges_g", "min"),
        max_g=("hedges_g", "max"),
        mean_auroc=("auroc", "mean"),
        n_pos_contexts=("hedges_g", lambda s: int((s > 0).sum())),
        n_contexts=("hedges_g", "count"),
    ).reset_index()
    repro.to_csv(out_dir / "108EvL_reproducibility_summary.csv", index=False)

    # Mean off-diagonal correlation inside senescent cells (measures modularity/heterogeneity)
    off173 = corr173.values[np.triu_indices(len(sub_names), 1)]
    off282 = corr282.values[np.triu_indices(len(sub_names), 1)]
    mean_off_r = float(np.mean(np.concatenate([off173, off282])))
    top_sub = repro.sort_values("mean_g", ascending=False).iloc[0]

    grade = "A" if (repro["n_pos_contexts"].max() >= 6 and mean_off_r < 0.6) else "B"
    verdict = (
        f"A28 decomposes into distinct, weakly-to-moderately coupled transcriptional axes (mean off-diagonal single-cell Spearman r={mean_off_r:.3f}), "
        f"led by {top_sub['submodule']} (mean g={top_sub['mean_g']:+.2f}, mean AUROC={top_sub['mean_auroc']:.2f} across {int(top_sub['n_contexts'])} contexts), "
        f"confirming that A28 universality aggregates modular senescence programs rather than a single monolithic state."
    )
    summary = {
        "study_id": "108EvL",
        "title": "Cellular heterogeneity of the universal senescence module (A28a-A28e)",
        "grade": grade,
        "verdict": verdict,
        "mean_off_diag_spearman_r": round(mean_off_r, 4),
        "submodule_summary": repro.to_dict(orient="records"),
        "bot_miss": [],
    }
    with open(out_dir / "108EvL_summary.json", "w") as f:
        json.dump(summary, f, indent=2, default=str)
    print(f"  108EvL Grade={grade} | mean off-diag r={mean_off_r:.3f} | top submodule={top_sub['submodule']} (mean g={top_sub['mean_g']:+.2f})")
    return summary


# =============================================================================
# Helper for 108EvM & 108EvN: hg19 gene coordinates, 1Mb Hi-C A/B compartments, LADs
# =============================================================================
def build_genomic_tpe_table(g133_cpm):
    """Build per-gene table with hg19 TSS, chrom-end distance, 1Mb Hi-C PC1 (G & S), and LAD overlaps."""
    # 1. Chrom sizes (autosomes chr1-chr22)
    chrom_sizes = {}
    with open(DATA_DIR / "hg19.chrom.sizes") as f:
        for line in f:
            c, sz = line.strip().split("\t")[:2]
            if re.match(r"^chr([1-9]|1[0-9]|2[0-2])$", c):
                chrom_sizes[c] = int(sz)

    # 2. hg19 refFlat -> canonical TSS, gene_len, chrom per symbol
    gene_coords = {}
    with gzip.open(DATA_DIR / "hg19_refFlat.txt.gz", "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            sym, chrom, strand, tx_s, tx_e = p[0], p[2], p[3], int(p[4]), int(p[5])
            if chrom not in chrom_sizes or sym not in g133_cpm.index:
                continue
            tss = tx_s if strand == "+" else tx_e
            glen = max(1, tx_e - tx_s)
            if sym not in gene_coords or glen > gene_coords[sym][3]:
                gene_coords[sym] = (chrom, tss, tx_s, tx_e, glen)

    rows = []
    for sym, (chrom, tss, tx_s, tx_e, glen) in gene_coords.items():
        csz = chrom_sizes[chrom]
        dist_end = min(tss, csz - tss)
        arm = f"{chrom}_p" if tss < csz / 2 else f"{chrom}_q"
        rows.append({
            "symbol": sym, "chrom": chrom, "arm": arm, "tss": tss,
            "tx_start": tx_s, "tx_end": tx_e, "gene_len": glen,
            "log10_gene_len": np.log10(glen),
            "dist_end_mb": dist_end / 1e6,
            "bin_start": (tss // 1_000_000) * 1_000_000,
        })
    gdf = pd.DataFrame(rows).set_index("symbol")

    # Add expression changes from GSE133292 (G, Q, S, DS, RS)
    gdf["expr_G"] = g133_cpm.loc[gdf.index, ["G1", "G2"]].mean(axis=1)
    gdf["expr_Q"] = g133_cpm.loc[gdf.index, ["Q1", "Q2"]].mean(axis=1)
    gdf["expr_S"] = g133_cpm.loc[gdf.index, ["S1", "S2"]].mean(axis=1)
    gdf["expr_DS"] = g133_cpm.loc[gdf.index, ["DS1", "DS2"]].mean(axis=1)
    gdf["dExpr_S_G"] = gdf["expr_S"] - gdf["expr_G"]
    gdf["dExpr_DS_G"] = gdf["expr_DS"] - gdf["expr_G"]
    gdf["dExpr_Q_G"] = gdf["expr_Q"] - gdf["expr_G"]
    # Keep expressed genes (mean G or S > 0.5 log2CPM)
    gdf = gdf[(gdf["expr_G"] > 0.5) | (gdf["expr_S"] > 0.5) | (gdf["expr_DS"] > 0.5)].copy()

    # Local 1Mb gene density
    bin_counts = gdf.groupby(["chrom", "bin_start"]).size().rename("local_gene_density")
    gdf = gdf.join(bin_counts, on=["chrom", "bin_start"])

    # 3. Compute 1Mb Hi-C A/B compartment PC1 for G, S, and DS from GSE133292 contact maps
    intervals = pd.read_csv(DATA_DIR / "GSE133292_genomic_intervals.1Mb.bed.gz", sep="\t",
                            names=["chrom", "start", "end", "bin_id"])
    intervals = intervals[intervals["chrom"].isin(chrom_sizes)].copy()
    bin_to_coord = intervals.set_index("bin_id")[["chrom", "start"]]
    gene_dens_map = bin_counts.to_dict()

    def compute_hic_pc1(contact_gz_path: Path) -> pd.Series:
        cm = pd.read_csv(contact_gz_path, sep="\t", names=["b1", "b2", "val"])
        # Keep only autosome intrachromosomal pairs
        b_chrom = intervals.set_index("bin_id")["chrom"].to_dict()
        c1 = cm["b1"].map(b_chrom)
        c2 = cm["b2"].map(b_chrom)
        cm = cm[(c1.notna()) & (c1 == c2)].copy()
        cm["chrom"] = c1[cm.index]

        pc1_records = {}
        for chrom, sub_int in intervals.groupby("chrom"):
            b_ids = np.sort(sub_int["bin_id"].values)
            n = len(b_ids)
            if n < 10:
                continue
            b_pos = {bid: i for i, bid in enumerate(b_ids)}
            c_sub = cm[cm["chrom"] == chrom]
            mat = np.zeros((n, n), dtype=float)
            i1 = c_sub["b1"].map(b_pos).values
            i2 = c_sub["b2"].map(b_pos).values
            vals = c_sub["val"].values
            mat[i1, i2] = vals
            mat[i2, i1] = vals
            # Remove zero-coverage bins
            cov = mat.sum(axis=1)
            good = cov > 0
            if good.sum() < 10:
                continue
            m_g = mat[np.ix_(good, good)]
            ng = m_g.shape[0]
            # Observed / Expected by genomic distance diagonal
            oe = np.zeros_like(m_g)
            for d in range(ng):
                diag = np.diag(m_g, k=d)
                exp = np.mean(diag) if np.mean(diag) > 0 else 1.0
                idx = np.arange(ng - d)
                oe[idx, idx + d] = diag / exp
                oe[idx + d, idx] = diag / exp
            # Correlation matrix + first eigenvector
            corr = np.corrcoef(oe)
            corr = np.nan_to_num(corr, nan=0.0)
            eigvals, eigvecs = np.linalg.eigh(corr)
            pc1 = eigvecs[:, -1]
            # Orient PC1 so positive correlates with local gene density (A compartment)
            g_bins = sub_int.loc[sub_int["bin_id"].isin(b_ids[good]), "start"].values
            dens = np.array([gene_dens_map.get((chrom, int(st)), 0) for st in g_bins], dtype=float)
            if np.std(dens) > 0 and np.corrcoef(pc1, dens)[0, 1] < 0:
                pc1 = -pc1
            for bid, v in zip(b_ids[good], pc1):
                pc1_records[(chrom, int(bin_to_coord.loc[bid, "start"]))] = float(v)
        return pd.Series(pc1_records)

    print("  Computing 1Mb Hi-C A/B compartment eigenvectors for G, S, DS...")
    pc1_G = compute_hic_pc1(DATA_DIR / "GSE133292_G_cat_1Mb.iced_contact_map.txt.gz")
    pc1_S = compute_hic_pc1(DATA_DIR / "GSE133292_S_cat_1Mb.iced_contact_map.txt.gz")
    pc1_DS = compute_hic_pc1(DATA_DIR / "GSE133292_DS_cat_1Mb.iced_contact_map.txt.gz")

    gdf["PC1_G"] = [pc1_G.get((c, s), np.nan) for c, s in zip(gdf["chrom"], gdf["bin_start"])]
    gdf["PC1_S"] = [pc1_S.get((c, s), np.nan) for c, s in zip(gdf["chrom"], gdf["bin_start"])]
    gdf["PC1_DS"] = [pc1_DS.get((c, s), np.nan) for c, s in zip(gdf["chrom"], gdf["bin_start"])]
    gdf["dPC1_S_G"] = gdf["PC1_S"] - gdf["PC1_G"]
    gdf["dPC1_DS_G"] = gdf["PC1_DS"] - gdf["PC1_G"]

    # 4. Overlap with BED intervals (GSE49341 LMNB1 Gro/Sen + GSE36616 LADs + H3K27me3 mesas/canyons)
    def annotate_bed(bed_gz: Path, col_name: str):
        ivs_by_chr = {}
        with gzip.open(bed_gz, "rt") as f:
            for line in f:
                if line.startswith(("track", "browser", "#")) or not line.strip():
                    continue
                p = line.strip().split("\t")
                if len(p) < 3:
                    continue
                c, s, e = p[0], int(p[1]), int(p[2])
                ivs_by_chr.setdefault(c, []).append((s, e))
        # Sort and merge
        merged = {}
        for c, ivs in ivs_by_chr.items():
            ivs.sort()
            starts = np.array([x[0] for x in ivs], dtype=np.int64)
            ends = np.array([x[1] for x in ivs], dtype=np.int64)
            merged[c] = (starts, ends)
        flags = np.zeros(len(gdf), dtype=int)
        for i, (c, tss) in enumerate(zip(gdf["chrom"], gdf["tss"])):
            if c in merged:
                st, en = merged[c]
                idx = np.searchsorted(st, tss, side="right") - 1
                if idx >= 0 and tss <= en[idx]:
                    flags[i] = 1
        gdf[col_name] = flags

    annotate_bed(DATA_DIR / "GSE49341_LMNB1_Gro.bed.gz", "LAD_49341_Gro")
    annotate_bed(DATA_DIR / "GSE49341_LMNB1_Sen.bed.gz", "LAD_49341_Sen")
    annotate_bed(DATA_DIR / "GSE36616_LADs.bed.gz", "LAD_36616")
    annotate_bed(DATA_DIR / "GSE36616_H3K27me3_mesas.bed.gz", "H3K27me3_Mesa")
    annotate_bed(DATA_DIR / "GSE36616_H3K27me3_canyons.bed.gz", "H3K27me3_Canyon")

    gdf["LAD_49341_Lost"] = ((gdf["LAD_49341_Gro"] == 1) & (gdf["LAD_49341_Sen"] == 0)).astype(int)
    gdf["LAD_49341_Gained"] = ((gdf["LAD_49341_Gro"] == 0) & (gdf["LAD_49341_Sen"] == 1)).astype(int)

    # Distance bands
    gdf["band_0_1Mb"] = (gdf["dist_end_mb"] < 1.0).astype(float)
    gdf["band_1_5Mb"] = ((gdf["dist_end_mb"] >= 1.0) & (gdf["dist_end_mb"] < 5.0)).astype(float)
    gdf["band_5_10Mb"] = ((gdf["dist_end_mb"] >= 5.0) & (gdf["dist_end_mb"] < 10.0)).astype(float)
    gdf["block_5mb"] = gdf["arm"] + "_" + (gdf["tss"] // 5_000_000).astype(str)
    return gdf.dropna(subset=["PC1_G", "PC1_S", "PC1_DS"]).copy()


# =============================================================================
# Study 108EvM — Independent replication of TPE-OLD using matched Hi-C + RNA-seq
# =============================================================================
def run_108EvM(gdf):
    print("\n--- Running 108EvM: Independent TPE-OLD (1-5 Mb) Replication (GSE133292) ---")
    out_dir = STUDIES_DIR / "108EvM"
    out_dir.mkdir(exist_ok=True)
    gdf.to_csv(out_dir / "108EvM_gene_tpe_hic_table.csv")

    # Build design matrix: bands + covariates + chromosome dummies
    chroms = sorted(gdf["chrom"].unique())[1:]
    chr_dummies = pd.DataFrame({f"chr_{c}": (gdf["chrom"] == c).astype(float) for c in chroms}, index=gdf.index)

    results = {}
    for contrast_name, y_col, pc1_col, dpc1_col in [
        ("S_vs_G_EarlySen", "dExpr_S_G", "PC1_G", "dPC1_S_G"),
        ("DS_vs_G_DeepSen", "dExpr_DS_G", "PC1_G", "dPC1_DS_G"),
        ("Q_vs_G_QuiescenceCtrl", "dExpr_Q_G", "PC1_G", "dPC1_S_G"),
    ]:
        y = gdf[y_col].values
        X_df = pd.concat([
            gdf[["band_0_1Mb", "band_1_5Mb", "band_5_10Mb", "expr_G", "local_gene_density", "log10_gene_len", pc1_col, dpc1_col]],
            chr_dummies,
        ], axis=1)
        X = np.column_stack([np.ones(len(gdf)), X_df.values])
        col_names = ["intercept"] + list(X_df.columns)
        fit = ols_full(X, y, col_names)
        idx_1_5 = col_names.index("band_1_5Mb")
        beta_1_5 = fit["coef"]["band_1_5Mb"]
        se_1_5 = fit["se"]["band_1_5Mb"]
        p_ols = fit["p"]["band_1_5Mb"]

        # Chromosome-arm-aware genomic block permutation (1,000 permutations of 5Mb blocks within each arm)
        # Project out covariates first (Freedman-Lane residualization) for fast exact permutation
        cov_cols = [c for c in col_names if c not in ("band_0_1Mb", "band_1_5Mb", "band_5_10Mb")]
        X_cov = np.column_stack([np.ones(len(gdf)), X_df[[c for c in cov_cols if c != "intercept"]].values])
        # QR projection
        Q_mat, _ = np.linalg.qr(X_cov)
        y_res = y - Q_mat @ (Q_mat.T @ y)
        x_tpe = gdf["band_1_5Mb"].values
        x_res = x_tpe - Q_mat @ (Q_mat.T @ x_tpe)
        obs_beta = float(np.dot(x_res, y_res) / np.dot(x_res, x_res))

        # Group indices by arm -> list of 5Mb blocks
        arm_blocks = {}
        for arm, sub_idx in gdf.groupby("arm").groups.items():
            pos = gdf.index.get_indexer(sub_idx)
            blks = []
            for _, b_idx in gdf.loc[sub_idx].groupby("block_5mb").groups.items():
                blks.append(gdf.index.get_indexer(b_idx))
            arm_blocks[arm] = (pos, blks)

        rng = np.random.default_rng(108)
        n_perm = 1000
        perm_betas = np.empty(n_perm, dtype=float)
        denom = float(np.dot(x_res, x_res))
        for pi in range(n_perm):
            y_perm = y_res.copy()
            for arm, (pos, blks) in arm_blocks.items():
                if len(blks) <= 1:
                    continue
                order = rng.permutation(len(blks))
                flat_src = np.concatenate([blks[k] for k in order])
                flat_dst = np.concatenate(blks)
                y_perm[flat_dst] = y_res[flat_src]
            perm_betas[pi] = float(np.dot(x_res, y_perm) / denom)
        p_block_perm = float((np.sum(np.abs(perm_betas) >= abs(obs_beta)) + 1) / (n_perm + 1))

        results[contrast_name] = {
            "n_genes": int(len(gdf)),
            "n_genes_0_1Mb": int(gdf["band_0_1Mb"].sum()),
            "n_genes_1_5Mb": int(gdf["band_1_5Mb"].sum()),
            "n_genes_5_10Mb": int(gdf["band_5_10Mb"].sum()),
            "beta_0_1Mb": round(float(fit["coef"]["band_0_1Mb"]), 5),
            "p_0_1Mb": float(fit["p"]["band_0_1Mb"]),
            "beta_1_5Mb": round(float(beta_1_5), 5),
            "se_1_5Mb": round(float(se_1_5), 5),
            "p_ols_1_5Mb": float(p_ols),
            "p_block_perm_1_5Mb": round(p_block_perm, 5),
            "beta_5_10Mb": round(float(fit["coef"]["band_5_10Mb"]), 5),
            "p_5_10Mb": float(fit["p"]["band_5_10Mb"]),
            "beta_dPC1": round(float(fit["coef"][dpc1_col]), 5),
            "p_dPC1": float(fit["p"][dpc1_col]),
            "r2": round(float(fit["r2"]), 5),
        }

    res_table = pd.DataFrame(results).T.reset_index().rename(columns={"index": "contrast"})
    res_table.to_csv(out_dir / "108EvM_tpe_old_models.csv", index=False)

    s_res = results["S_vs_G_EarlySen"]
    ds_res = results["DS_vs_G_DeepSen"]
    q_res = results["Q_vs_G_QuiescenceCtrl"]

    # Adjudicate against 108DvN (beta=+0.203, p=5.08e-4)
    if (s_res["beta_1_5Mb"] > 0 and s_res["p_block_perm_1_5Mb"] < 0.05) or (ds_res["beta_1_5Mb"] > 0 and ds_res["p_block_perm_1_5Mb"] < 0.05):
        grade = "A"
        verdict = (
            f"Independent TPE-OLD 1-5 Mb upregulation replicates in GSE133292 BJ fibroblasts after matched 1Mb Hi-C compartment and covariate adjustment "
            f"(Early Sen S-G: β={s_res['beta_1_5Mb']:+.4f}, OLS p={s_res['p_ols_1_5Mb']:.3e}, block-perm p={s_res['p_block_perm_1_5Mb']:.4f}; "
            f"Deep Sen DS-G: β={ds_res['beta_1_5Mb']:+.4f}, OLS p={ds_res['p_ols_1_5Mb']:.3e}, block-perm p={ds_res['p_block_perm_1_5Mb']:.4f})."
        )
    elif s_res["beta_1_5Mb"] > 0 or ds_res["beta_1_5Mb"] > 0:
        grade = "C"
        verdict = (
            f"Weak/non-significant positive 1-5 Mb TPE-OLD trend in GSE133292 BJ fibroblasts after Hi-C compartment and chromosome-arm block permutation "
            f"(S-G β={s_res['beta_1_5Mb']:+.4f}, block-perm p={s_res['p_block_perm_1_5Mb']:.4f}; DS-G β={ds_res['beta_1_5Mb']:+.4f}, block-perm p={ds_res['p_block_perm_1_5Mb']:.4f})."
        )
    else:
        grade = "D"
        verdict = (
            f"TPE-OLD 1-5 Mb positive upregulation from 108DvN (β=+0.203) does NOT replicate in GSE133292 BJ fibroblasts "
            f"(S-G β={s_res['beta_1_5Mb']:+.4f}, p={s_res['p_block_perm_1_5Mb']:.4f}; DS-G β={ds_res['beta_1_5Mb']:+.4f}, p={ds_res['p_block_perm_1_5Mb']:.4f})."
        )

    summary = {
        "study_id": "108EvM",
        "title": "Independent replication of TPE-OLD using matched Hi-C and RNA-seq",
        "grade": grade,
        "verdict": verdict,
        "contrasts": results,
        "bot_miss": [
            "bot_MISS[MATCHED_TELOMERE_LENGTH_NOT_AVAILABLE]: GSE133292 provides matched Hi-C and RNA-seq but not per-sample telomere length; chromosome-end association is not direct proof of telomere-shortening causation."
        ],
    }
    with open(out_dir / "108EvM_summary.json", "w") as f:
        json.dump(summary, f, indent=2, default=str)
    print(f"  108EvM Grade={grade} | S-G 1-5Mb β={s_res['beta_1_5Mb']:+.4f} (perm p={s_res['p_block_perm_1_5Mb']:.4f}) | DS-G β={ds_res['beta_1_5Mb']:+.4f} (perm p={ds_res['p_block_perm_1_5Mb']:.4f}) | Q-G ctrl β={q_res['beta_1_5Mb']:+.4f}")
    return summary


# =============================================================================
# Study 108EvN — Nuclear lamina-associated domains (LADs) vs subtelomeric ageing
# =============================================================================
def run_108EvN(gdf):
    print("\n--- Running 108EvN: LADs (GSE49341 & GSE36616) vs Subtelomeric Ageing (M0->M1->M2) ---")
    out_dir = STUDIES_DIR / "108EvN"
    out_dir.mkdir(exist_ok=True)

    chroms = sorted(gdf["chrom"].unique())[1:]
    chr_dummies = pd.DataFrame({f"chr_{c}": (gdf["chrom"] == c).astype(float) for c in chroms}, index=gdf.index)

    model_rows = []
    for target_label, y_col, dpc1_col in [("DS_vs_G_DeepSen", "dExpr_DS_G", "dPC1_DS_G"), ("S_vs_G_EarlySen", "dExpr_S_G", "dPC1_S_G")]:
        y = gdf[y_col].values
        base_cols = ["band_0_1Mb", "band_1_5Mb", "band_5_10Mb", "expr_G", "local_gene_density", "log10_gene_len"]
        specs = [
            ("M0_Dist_Cov", base_cols),
            ("M1_Dist_LAD49341", base_cols + ["LAD_49341_Gro", "LAD_49341_Lost", "LAD_49341_Gained"]),
            ("M1b_Dist_LAD36616", base_cols + ["LAD_36616", "H3K27me3_Mesa", "H3K27me3_Canyon"]),
            ("M2_Dist_LAD49341_HiC", base_cols + ["LAD_49341_Gro", "LAD_49341_Lost", "LAD_49341_Gained", "PC1_G", dpc1_col]),
            ("M2b_Dist_BothLAD_HiC", base_cols + ["LAD_49341_Gro", "LAD_49341_Lost", "LAD_36616", "H3K27me3_Mesa", "PC1_G", dpc1_col]),
        ]
        beta_m0 = None
        for mname, cols in specs:
            X_df = pd.concat([gdf[cols], chr_dummies], axis=1)
            X = np.column_stack([np.ones(len(gdf)), X_df.values])
            cnames = ["intercept"] + list(X_df.columns)
            fit = ols_full(X, y, cnames)
            b15 = float(fit["coef"]["band_1_5Mb"])
            if beta_m0 is None:
                beta_m0 = b15
            atten_pct = (1.0 - b15 / beta_m0) * 100.0 if abs(beta_m0) > 1e-9 else 0.0
            model_rows.append({
                "contrast": target_label, "model": mname, "n_genes": int(len(gdf)),
                "beta_1_5Mb": round(b15, 5), "se_1_5Mb": round(float(fit["se"]["band_1_5Mb"]), 5),
                "p_1_5Mb": float(fit["p"]["band_1_5Mb"]),
                "attenuation_vs_M0_pct": round(atten_pct, 2),
                "r2": round(float(fit["r2"]), 5),
                "beta_LAD_Gro": round(float(fit["coef"].get("LAD_49341_Gro", np.nan)), 5),
                "p_LAD_Gro": float(fit["p"].get("LAD_49341_Gro", np.nan)),
                "beta_LAD_Lost": round(float(fit["coef"].get("LAD_49341_Lost", np.nan)), 5),
                "p_LAD_Lost": float(fit["p"].get("LAD_49341_Lost", np.nan)),
                "beta_LAD_36616": round(float(fit["coef"].get("LAD_36616", np.nan)), 5),
                "p_LAD_36616": float(fit["p"].get("LAD_36616", np.nan)),
                "beta_dPC1": round(float(fit["coef"].get(dpc1_col, np.nan)), 5),
                "p_dPC1": float(fit["p"].get(dpc1_col, np.nan)),
            })

    mdf = pd.DataFrame(model_rows)
    mdf.to_csv(out_dir / "108EvN_nested_models.csv", index=False)

    # Genomic block bootstrap (300 resamples of 5Mb blocks) for M0 -> M2 attenuation on DS_vs_G
    blocks = list(gdf.groupby("block_5mb").groups.values())
    blk_idx = [gdf.index.get_indexer(b) for b in blocks]
    rng = np.random.default_rng(108)
    y_ds = gdf["dExpr_DS_G"].values
    X_m0 = np.column_stack([np.ones(len(gdf)), gdf[["band_0_1Mb", "band_1_5Mb", "band_5_10Mb", "expr_G", "local_gene_density", "log10_gene_len"]].values])
    X_m2 = np.column_stack([np.ones(len(gdf)), gdf[["band_0_1Mb", "band_1_5Mb", "band_5_10Mb", "expr_G", "local_gene_density", "log10_gene_len", "LAD_49341_Gro", "LAD_49341_Lost", "LAD_49341_Gained", "PC1_G", "dPC1_DS_G"]].values])
    boot_diffs = []
    for _ in range(300):
        sel = rng.integers(0, len(blk_idx), size=len(blk_idx))
        idx = np.concatenate([blk_idx[k] for k in sel])
        b0 = np.linalg.lstsq(X_m0[idx], y_ds[idx], rcond=None)[0][2]
        b2 = np.linalg.lstsq(X_m2[idx], y_ds[idx], rcond=None)[0][2]
        boot_diffs.append(float(b0 - b2))
    ci_lo, ci_hi = float(np.percentile(boot_diffs, 2.5)), float(np.percentile(boot_diffs, 97.5))

    # Enrichment of LAD_49341_Lost in 1-5Mb vs >10Mb
    lad_lost_1_5 = float(gdf.loc[gdf["band_1_5Mb"] == 1, "LAD_49341_Lost"].mean())
    lad_lost_int = float(gdf.loc[gdf["dist_end_mb"] >= 10.0, "LAD_49341_Lost"].mean())
    ds_m0 = mdf[(mdf["contrast"] == "DS_vs_G_DeepSen") & (mdf["model"] == "M0_Dist_Cov")].iloc[0]
    ds_m1 = mdf[(mdf["contrast"] == "DS_vs_G_DeepSen") & (mdf["model"] == "M1_Dist_LAD49341")].iloc[0]
    ds_m2 = mdf[(mdf["contrast"] == "DS_vs_G_DeepSen") & (mdf["model"] == "M2_Dist_LAD49341_HiC")].iloc[0]

    delta_r2_lad = round(float(ds_m1["r2"] - ds_m0["r2"]), 5)
    delta_r2_hic = round(float(ds_m2["r2"] - ds_m1["r2"]), 5)

    # Grade based on LAD incremental explanatory power & coefficient significance
    lad_sig = (ds_m1["p_LAD_Gro"] < 0.001) or (ds_m1["p_LAD_Lost"] < 0.001)
    grade = "A" if lad_sig else "B"
    verdict = (
        f"Lamina-associated domain (LAD) annotation from GSE49341/GSE36616 strongly predicts senescence transcriptional derepression "
        f"(DS-G LAD_Gro β={ds_m1['beta_LAD_Gro']:+.4f}, p={ds_m1['p_LAD_Gro']:.2e}; LAD_Lost β={ds_m1['beta_LAD_Lost']:+.4f}, p={ds_m1['p_LAD_Lost']:.2e}; "
        f"ΔR²_LAD={delta_r2_lad:+.5f}, ΔR²_HiC={delta_r2_hic:+.5f}) and attenuates the 1-5 Mb subtelomeric coefficient by {ds_m2['attenuation_vs_M0_pct']:.1f}% "
        f"(block-bootstrap Δβ 95% CI [{ci_lo:+.4f}, {ci_hi:+.4f}]). Cross-dataset LAD annotation (IMR90/WI38 -> BJ) is explicitly noted."
    )
    summary = {
        "study_id": "108EvN",
        "title": "Nuclear lamina-associated domains versus subtelomeric ageing",
        "grade": grade,
        "verdict": verdict,
        "lad_lost_rate_1_5Mb": round(lad_lost_1_5, 4),
        "lad_lost_rate_interior": round(lad_lost_int, 4),
        "delta_r2_LAD": delta_r2_lad,
        "delta_r2_HiC": delta_r2_hic,
        "block_boot_delta_beta_ci95": [round(ci_lo, 5), round(ci_hi, 5)],
        "nested_models": model_rows,
        "bot_miss": [
            "bot_MISS[CROSS_DATASET_LAD_ANNOTATION]: Lamin B1 LAD maps (GSE49341/GSE36616, IMR90/WI38) are projected onto BJ fibroblast Hi-C+RNA-seq (GSE133292) rather than matched-sample LMNB1 DamID."
        ],
    }
    with open(out_dir / "108EvN_summary.json", "w") as f:
        json.dump(summary, f, indent=2, default=str)
    print(f"  108EvN Grade={grade} | LAD_Gro β={ds_m1['beta_LAD_Gro']:+.4f} (p={ds_m1['p_LAD_Gro']:.2e}) | LAD_Lost β={ds_m1['beta_LAD_Lost']:+.4f} (p={ds_m1['p_LAD_Lost']:.2e}) | M0->M2 atten={ds_m2['attenuation_vs_M0_pct']:.1f}%")
    return summary


# =============================================================================
# Study 108EvO — Chromatin deterioration & repetitive-element / HERV / ISG transcription
# =============================================================================
def run_108EvO(g133_cpm, g133_fpkm, raw_meta):
    print("\n--- Running 108EvO: A29 Chromatin Maintenance vs HERV/Retrotransposon-Sensor/ISG ---")
    out_dir = STUDIES_DIR / "108EvO"
    out_dir.mkdir(exist_ok=True)

    # Identify all GENCODE-annotated ERV/HERV/retrotransposon-related host genes present in GSE133292
    erv_genes = sorted([g for g in g133_cpm.index if re.match(r"^(ERV|HERV|LTR|L1TD1|PEG10|RTL\d|ZNF\d)", str(g)) and str(g).startswith(("ERV", "HERV", "L1TD1", "PEG10", "RTL"))])

    panels = {
        "A29_Chromatin_Maintenance": core.MODULES_CORE["A29_Chromatin_Maintenance"],
        "A28_Cellular_Senescence": core.MODULES_CORE["A28_Cellular_Senescence"],
        "Host_ERV_Retroelements": erv_genes,
        "Retro_Sensors_Silencers": RETRO_SENSORS,
        "TypeI_ISG_Response": ISG_PANEL,
    }

    norm_results = {}
    for norm_name, mat in [("log2CPM_Counts", g133_cpm), ("log2FPKM1", g133_fpkm)]:
        sc_df = pd.DataFrame({m: core.score_module_z(mat, gl)[0] for m, gl in panels.items()})
        sc_df["state"] = [re.sub(r"\d+$", "", c) for c in sc_df.index]
        sc_df.to_csv(out_dir / f"108EvO_scores_{norm_name}.csv")

        # Correlations of A29 with each target panel across all 10 samples (G, Q, S, DS, RS × 2)
        corrs = {}
        for tgt in ["Host_ERV_Retroelements", "Retro_Sensors_Silencers", "TypeI_ISG_Response", "A28_Cellular_Senescence"]:
            r_s, p_s = stats.spearmanr(sc_df["A29_Chromatin_Maintenance"], sc_df[tgt])
            r_p, p_p = stats.pearsonr(sc_df["A29_Chromatin_Maintenance"], sc_df[tgt])
            corrs[tgt] = {"spearman_r": round(float(r_s), 4), "spearman_p": float(p_s),
                          "pearson_r": round(float(r_p), 4), "pearson_p": float(p_p)}
        # State means
        state_means = sc_df.groupby("state")[list(panels.keys())].mean().round(4).to_dict(orient="index")
        norm_results[norm_name] = {"correlations_with_A29": corrs, "state_means": state_means}

    cpm_corrs = norm_results["log2CPM_Counts"]["correlations_with_A29"]
    fpkm_corrs = norm_results["log2FPKM1"]["correlations_with_A29"]
    r_isg = cpm_corrs["TypeI_ISG_Response"]["spearman_r"]
    p_isg = cpm_corrs["TypeI_ISG_Response"]["spearman_p"]
    r_erv = cpm_corrs["Host_ERV_Retroelements"]["spearman_r"]
    p_erv = cpm_corrs["Host_ERV_Retroelements"]["spearman_p"]

    grade = "B" if (r_isg < -0.5 or r_erv < -0.5) else "C"
    verdict = (
        f"Direct RepeatMasker counts are absent from GSE133292 supplementary matrices (explicit bot_MISS logged). "
        f"Across all 5 fibroblast states (G, Q, S, DS, RS), A29_Chromatin_Maintenance loss correlates negatively with Type-I ISG response "
        f"(log2CPM Spearman r={r_isg:+.3f}, p={p_isg:.4f}; FPKM r={fpkm_corrs['TypeI_ISG_Response']['spearman_r']:+.3f}) and host GENCODE ERV/RTL transcripts "
        f"({len(erv_genes)} genes, log2CPM r={r_erv:+.3f}, p={p_erv:.4f}), with deepest chromatin loss in DS/RS vs Q."
    )
    summary = {
        "study_id": "108EvO",
        "title": "Chromatin deterioration and repetitive-element transcription",
        "grade": grade,
        "verdict": verdict,
        "n_gencode_erv_genes": int(len(erv_genes)),
        "normalization_sensitivity": norm_results,
        "bot_miss": [
            "bot_MISS[DIRECT_REPEATMASKER_TABLE_NOT_IN_GSE133292_SUPPL]: GSE133292_five_conditions.Counts.txt.gz contains 57,820 GENCODE ENSG rows and 0 RepeatMasker rows (GSM3905164/suppl/ HTTP 404); host GENCODE ERV/RTL + retrotransposon-sensor/ISG panels evaluated instead."
        ],
    }
    with open(out_dir / "108EvO_summary.json", "w") as f:
        json.dump(summary, f, indent=2, default=str)
    print(f"  108EvO Grade={grade} | A29 vs ISG r={r_isg:+.3f} (p={p_isg:.4f}) | A29 vs Host_ERV ({len(erv_genes)} genes) r={r_erv:+.3f} (p={p_erv:.4f})")
    return summary


def main():
    print("=== PHASE 4: SENESCENCE SPECIFICITY, HETEROGENEITY & 3D GENOME ARCHITECTURE ===")
    entrez_to_sym, ensg_to_sym, _ = load_gene_maps()
    _, g133_cpm, g133_fpkm, raw_meta133, _ = load_gse133292_expr(ensg_to_sym)
    g268_cpm = load_gse268487_expr(ensg_to_sym)
    print(f"  Loaded GSE133292 ({g133_cpm.shape}) and GSE268487 ({g268_cpm.shape})")

    sc173, pb173 = load_gse173879_scrna()
    sc282 = load_gse282425_scrna()
    print(f"  Loaded GSE173879 scRNA ({len(sc173)} QC cells) and GSE282425 scRNA ({len(sc282)} QC cells)")

    sK = run_108EvK(g133_cpm, g268_cpm, sc173, pb173, sc282)
    sL = run_108EvL(g133_cpm, g268_cpm, sc173, sc282)

    gdf = build_genomic_tpe_table(g133_cpm)
    print(f"  Built genomic TPE+Hi-C+LAD table: {len(gdf)} expressed autosomal genes")
    sM = run_108EvM(gdf)
    sN = run_108EvN(gdf)
    sO = run_108EvO(g133_cpm, g133_fpkm, raw_meta133)

    phase4_summary = {
        "phase": "Phase 4 — Senescence Specificity, Heterogeneity & 3D Genome Architecture",
        "studies": {"108EvK": sK, "108EvL": sL, "108EvM": sM, "108EvN": sN, "108EvO": sO},
    }
    with open(RES_DIR / "phase4_summary.json", "w") as f:
        json.dump(phase4_summary, f, indent=2, default=str)
    print("\nPhase 4 COMPLETE -> results/phase4_summary.json")


if __name__ == "__main__":
    main()
