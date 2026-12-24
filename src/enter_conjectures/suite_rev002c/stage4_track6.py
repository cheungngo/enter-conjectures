#!/usr/bin/env python3
"""
Programme REV002C (REV002C-R1) — Stage 4: Track VI (REV002CvV - REV002CvZ)
Mechanistic Deep-Dives Inspired by ENTER-CONNECTIONS & CGR-v2:
  - REV002CvV: Mitochondrial 8-Process Translation Firewall (F16)
  - REV002CvW: NAD+ Salvage (NAMPT/NMNAT1-3) & SARM1/STMN2/SIRT3-5 Axonal Maintenance (F17)
  - REV002CvX: ER Calcium-Bioenergetic Coupling vs Expression-Matched Background Pairs (F18)
  - REV002CvY: Polyamine (ODC1/AMD1/SRM/SMS) x Hypusine (EIF5A/DHPS/DOHH) Axis (F19)
  - REV002CvZ: Kennedy Phospholipid (CHKA/PCYT1A/CEPT1/CHPT1) x Synaptic/Myelin Resilience (F20)

All analyses run on 100% live public datasets:
  - GSE87610 (286 L3/L5 pyramidal neuron samples, 76 donors, 19,930 genes)
  - GSE213982 (471 donor x cell-type pseudobulk profiles, 71 donors, 8 cell types)
  - GSE102556 (Labonte et al. 6-region human postmortem MDD RNA-seq, human samples only)
"""

import gzip
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))

from rev002c_common import (
    ASTRO_SUBMODULES,
    DATA_ROOT,
    MITO_FIREWALL_SUBMODULES,
    PANEL_A_PREDECESSOR,
    PANEL_B_CGR_INSPIRED,
    PANEL_C_ENTER_CONNECTIONS,
    PANEL_E_CONTROLS,
    RANDOM_SEED,
    RESULTS_DIR,
    REV002B_RESULTS,
    bh_fdr,
    download_file,
    evaluate_directional_verdict,
    get_all_locked_genes,
    log_missing_evidence,
    parse_geo_series_matrix,
    score_modules,
    write_json,
)

# Build flat module dictionary
MODS = {}
for _d in (
    PANEL_A_PREDECESSOR,
    PANEL_B_CGR_INSPIRED,
    PANEL_C_ENTER_CONNECTIONS,
    ASTRO_SUBMODULES,
    MITO_FIREWALL_SUBMODULES,
    PANEL_E_CONTROLS,
):
    MODS.update(_d)

MODS["IM_burden"] = sorted(set(
    PANEL_A_PREDECESSOR["HIMS_Cytokine"]
    + PANEL_A_PREDECESSOR["Appetite_Metabolic"]
    + PANEL_A_PREDECESSOR["Insulin_Glycemic"]
))
MODS["Polyamine_Core"] = ["ODC1", "AMD1", "SRM", "SMS", "SAT1", "PAOX", "OAZ1", "SMOX"]
MODS["Hypusine_Translation"] = ["EIF5A", "EIF5A2", "DHPS", "DOHH"]
MODS["Myelin_Integrity"] = ["MBP", "PLP1", "MOG", "MAG", "CNP", "CLDN11", "MOBP", "OLIG1", "OLIG2", "SOX10"]
MODS["NAD_Salvage_Core"] = ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NAPRT", "NMRK1"]
MODS["Axonal_SARM1_SIRT"] = ["STMN2", "SARM1", "SIRT3", "SIRT5", "PPARGC1A", "NEFL", "NEFM", "NEFH"]
MODS["Kennedy_Core"] = ["CHKA", "CHKB", "PCYT1A", "PCYT1B", "CEPT1", "CHPT1", "ETNK1", "PCYT2", "PEMT"]


def load_gse87610():
    """Load cached GSE87610 gene matrix (19,930 genes x 286 samples) + metadata."""
    g_pkl = DATA_ROOT / "geo" / "GSE87610_collapsed_genes.pkl"
    m_pkl = DATA_ROOT / "geo" / "GSE87610_unit_meta.pkl"
    if g_pkl.exists() and m_pkl.exists():
        expr = pd.read_pickle(g_pkl)
        meta = pd.read_pickle(m_pkl)
        return expr, meta
    return pd.DataFrame(), pd.DataFrame()


def load_gse213982():
    """Load GSE213982 donor x celltype pseudobulk (genes x profiles)."""
    pb_path = REV002B_RESULTS / "REV002BvK_pseudobulk.tsv"
    if not pb_path.exists():
        return pd.DataFrame(), pd.DataFrame()
    expr = pd.read_csv(pb_path, sep="\t", index_col=0).apply(pd.to_numeric, errors="coerce")
    meta = pd.DataFrame(
        [c.split("__", 1) if "__" in c else [c, "Unknown"] for c in expr.columns],
        columns=["donor", "cell_type"],
        index=expr.index if False else expr.columns,
    )
    meta["sex"] = meta["donor"].str[0].map({"M": "Male", "F": "Female"}).fillna("Unknown")
    return expr, meta


def load_gse102556():
    """Download & parse GSE102556 (Labonte 6-region human MDD RNA-seq — human samples only)."""
    geo_dir = DATA_ROOT / "geo"
    geo_dir.mkdir(parents=True, exist_ok=True)
    cache_expr = geo_dir / "GSE102556_human_genes.pkl"
    cache_meta = geo_dir / "GSE102556_human_meta.pkl"
    if cache_expr.exists() and cache_meta.exists():
        return pd.read_pickle(cache_expr), pd.read_pickle(cache_meta)

    sm_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102556/matrix/GSE102556-GPL11154_series_matrix.txt.gz"
    fpkm_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102556/suppl/GSE102556_HumanMDD_fpkmtab.txt.gz"
    hgnc_url = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"

    sm_path = geo_dir / "GSE102556-GPL11154_series_matrix.txt.gz"
    fpkm_path = geo_dir / "GSE102556_HumanMDD_fpkmtab.txt.gz"
    hgnc_path = geo_dir / "hgnc_complete_set.txt"

    dl_sm = download_file(sm_url, sm_path, timeout=120)
    dl_fp = download_file(fpkm_url, fpkm_path, timeout=180)
    dl_hg = download_file(hgnc_url, hgnc_path, timeout=120)

    if not (dl_fp["ok"] and dl_hg["ok"]):
        log_missing_evidence("REV002CvAE", "GSE102556_HumanMDD_fpkmtab", "PUBLIC_FILE_UNAVAILABLE", "GSE102556 FPKM or HGNC unavailable")
        return pd.DataFrame(), pd.DataFrame()

    # Build Ensembl -> HGNC symbol map
    hgnc = pd.read_csv(hgnc_path, sep="\t", usecols=["symbol", "ensembl_gene_id"], low_memory=False).dropna()
    ens2sym = dict(zip(hgnc["ensembl_gene_id"].astype(str).str.split(".").str[0], hgnc["symbol"].astype(str)))
    hgnc_path.unlink(missing_ok=True)

    # Parse human series matrix metadata
    meta_by_title = {}
    if dl_sm["ok"]:
        with gzip.open(sm_path, "rt", errors="replace") as fh:
            gsms, titles, chars_list = [], [], []
            for line in fh:
                if line.startswith("!Sample_geo_accession"):
                    gsms = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                elif line.startswith("!Sample_title"):
                    titles = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                elif line.startswith("!Sample_characteristics_ch1"):
                    chars_list.append([x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]])
        for i, gsm in enumerate(gsms):
            ch = " | ".join(c[i] for c in chars_list if i < len(c))
            chu = ch.upper()
            title = titles[i] if i < len(titles) else gsm
            dx = "MDD" if ("PHENOTYPE: MDD" in chu or "MAJOR DEPRESS" in chu or "DEPRESS" in chu) else (
                "CTRL" if ("PHENOTYPE: CTRL" in chu or "CONTROL" in chu) else "Unknown"
            )
            sex = "Female" if ("GENDER: FEMALE" in chu or "SEX: FEMALE" in chu or "FEMALE" in chu) else (
                "Male" if ("GENDER: MALE" in chu or "SEX: MALE" in chu or "MALE" in chu) else "Unknown"
            )
            region = "Unknown"
            age = np.nan
            for c in chars_list:
                if i < len(c):
                    cl = c[i].lower()
                    if "tissue:" in cl or "region:" in cl:
                        region = c[i].split(":", 1)[1].strip()
                    elif "age:" in cl:
                        try:
                            age = float(c[i].split(":", 1)[1].strip())
                        except ValueError:
                            pass
            rec = {"gsm": gsm, "title": title, "dx": dx, "sex": sex, "region": region, "age": age}
            meta_by_title[title] = rec
            # Also map "<donor>.<region>" suffix if title has prefix
            toks = title.replace("_", ".").split()
            for tok in toks:
                meta_by_title[tok] = rec
        sm_path.unlink(missing_ok=True)

    # Read FPKM table
    fpkm = pd.read_csv(fpkm_path, sep="\t", index_col=0)
    fpkm_path.unlink(missing_ok=True)
    fpkm.index = fpkm.index.astype(str).str.split(".").str[0]
    fpkm["Symbol"] = fpkm.index.map(ens2sym)
    fpkm = fpkm.dropna(subset=["Symbol"])
    expr = np.log2(fpkm.groupby("Symbol").mean(numeric_only=True).clip(lower=0) + 1.0)

    # Align metadata to FPKM columns (e.g. "14.AntIns")
    m_rows = []
    for col in expr.columns:
        donor = col.split(".")[0] if "." in col else col
        reg_col = col.split(".", 1)[1] if "." in col else "Unknown"
        rec = meta_by_title.get(col)
        if rec is None:
            # Try matching donor number + region token in titles
            for k, v in meta_by_title.items():
                if (donor in k.split(".") or k.startswith(donor + ".") or k.startswith(donor + "_")) and reg_col.lower()[:3] in k.lower():
                    rec = v
                    break
        if rec is None:
            rec = {"gsm": col, "title": col, "dx": "Unknown", "sex": "Unknown", "region": reg_col, "age": np.nan}
        m_rows.append({
            "sample": col,
            "donor": donor,
            "region": reg_col,
            "dx": rec["dx"],
            "sex": rec["sex"],
            "age": rec["age"],
        })
    meta_df = pd.DataFrame(m_rows).set_index("sample")
    expr.astype(np.float32).to_pickle(cache_expr)
    meta_df.to_pickle(cache_meta)
    print(f"  GSE102556 Human MDD FPKM loaded: {expr.shape[0]} genes x {expr.shape[1]} samples; dx={meta_df['dx'].value_counts().to_dict()}, sex={meta_df['sex'].value_counts().to_dict()}")
    return expr, meta_df


def partial_ols(df: pd.DataFrame, y_col: str, x_col: str, covs: list):
    cols = [y_col, x_col] + [c for c in covs if c in df.columns and c != y_col and c != x_col]
    sub = df[cols].dropna()
    if len(sub) < len(cols) + 8:
        return None
    X = sm.add_constant(sub[[x_col] + [c for c in cols[2:]]])
    fit = sm.OLS(sub[y_col], X).fit()
    return {
        "beta": float(fit.params[x_col]),
        "se": float(fit.bse[x_col]),
        "t": float(fit.tvalues[x_col]),
        "p": float(fit.pvalues[x_col]),
        "r2": float(fit.rsquared),
        "n": int(len(sub)),
    }


def run_stage4():
    print("[Stage 4 / Track VI] Loading GSE87610, GSE213982, and GSE102556 (human only)...")
    e87, m87 = load_gse87610()
    e21, m21 = load_gse213982()
    e10, m10 = load_gse102556()
    print(f"  GSE87610: {e87.shape}; GSE213982: {e21.shape}; GSE102556: {e10.shape}")

    sc87 = score_modules(e87, MODS, min_genes=2) if not e87.empty else pd.DataFrame()
    sc21 = score_modules(e21, MODS, min_genes=2) if not e21.empty else pd.DataFrame()
    sc10 = score_modules(e10, MODS, min_genes=2) if not e10.empty else pd.DataFrame()

    # =========================================================================
    # REV002CvV — Mitochondrial 8-Process Translation Firewall (F16)
    # =========================================================================
    print("[REV002CvV] Running Mitochondrial 8-Process Translation Firewall...")
    mito_targets = [
        "Mito_Ribosome",
        "Mito_aaRS",
        "Mito_RNA_Processing",
        "Mito_Protein_Import",
        "Mito_Dynamics",
        "EC_Mito_Translation",
    ]
    firewall_covs = ["Mito_OXPHOS_I_V", "Cytosolic_Ribosome", "Housekeeping"]
    vV_results = {}
    for cname, sc in [("GSE87610_L3L5_Pyr", sc87), ("GSE102556_Human6Reg", sc10), ("GSE213982_snRNA_All", sc21)]:
        if sc.empty or "IM_burden" not in sc.columns:
            continue
        c_res = {}
        for mt in mito_targets:
            if mt not in sc.columns:
                continue
            r_unadj = partial_ols(sc, mt, "IM_burden", [])
            r_fw = partial_ols(sc, mt, "IM_burden", firewall_covs)
            c_res[mt] = {"unadjusted": r_unadj, "firewall_adjusted": r_fw}
        vV_results[cname] = c_res

    # Check if any mito translation submodule survives firewall adjustment (p < 0.05) across >= 2 cohorts
    surviving = []
    for mt in mito_targets:
        n_sig = 0
        for cname, cdict in vV_results.items():
            fw = (cdict.get(mt) or {}).get("firewall_adjusted")
            if fw and fw["p"] < 0.05:
                n_sig += 1
        if n_sig >= 2:
            surviving.append(mt)

    verdict_vV = "SUPPORTED" if len(surviving) >= 2 else ("PARTIAL" if len(surviving) == 1 else "NOT_SUPPORTED")
    res_vV = {
        "study_id": "REV002CvV",
        "title": "Mitochondrial 8-Process Translation Firewall (Controlling for OXPHOS, Cytosolic Ribosome & Housekeeping)",
        "track": "Track VI",
        "execution_grade": "E4",
        "scientific_verdict": verdict_vV,
        "falsification_id": "F16",
        "metrics": {
            "firewall_covariates": firewall_covs,
            "cohorts": vV_results,
            "submodules_surviving_firewall_ge2_cohorts": surviving,
            "n_surviving": len(surviving),
        },
        "headline": (
            f"Mitochondrial translation firewall across 3 brain cohorts (controlling for OXPHOS, cytosolic ribosome, housekeeping): "
            f"{len(surviving)}/{len(mito_targets)} submodules survive in >=2 cohorts ({', '.join(surviving) if surviving else 'none'})."
        ),
    }
    write_json(RESULTS_DIR / "REV002CvV_summary.json", res_vV)
    print(f"  -> vV done: {len(surviving)}/{len(mito_targets)} survive firewall across >=2 cohorts, verdict={verdict_vV}")

    # =========================================================================
    # REV002CvW — NAD+ Salvage & SARM1/STMN2/SIRT3-5 Axonal Maintenance (F17)
    # =========================================================================
    print("[REV002CvW] Running NAD+ Salvage & SARM1/STMN2/SIRT3-5 Axonal Maintenance...")
    vW_results = {}
    for cname, sc in [("GSE87610_L3L5_Pyr", sc87), ("GSE102556_Human6Reg", sc10), ("GSE213982_snRNA_All", sc21)]:
        if sc.empty or "IM_burden" not in sc.columns:
            continue
        c_res = {}
        for tgt in ("NAD_Salvage_Core", "EC_NAD_Salvage", "Axonal_SARM1_SIRT", "EC_Axonal_Maintenance"):
            if tgt not in sc.columns:
                continue
            r_raw = partial_ols(sc, tgt, "IM_burden", [])
            r_adj = partial_ols(sc, tgt, "IM_burden", ["Mito_OXPHOS_I_V", "Housekeeping"])
            c_res[tgt] = {"unadjusted": r_raw, "oxphos_adjusted": r_adj}
        # Also NAD_Salvage -> Axonal_SARM1_SIRT controlling for OXPHOS
        if "NAD_Salvage_Core" in sc.columns and "Axonal_SARM1_SIRT" in sc.columns:
            c_res["NAD_to_Axonal_oxphos_adj"] = partial_ols(sc, "Axonal_SARM1_SIRT", "NAD_Salvage_Core", ["Mito_OXPHOS_I_V", "Housekeeping"])
        vW_results[cname] = c_res

    nad_sig_cohorts = sum(
        1 for cdict in vW_results.values()
        if ((cdict.get("NAD_Salvage_Core") or {}).get("oxphos_adjusted") or {}).get("p", 1.0) < 0.05
    )
    ax_sig_cohorts = sum(
        1 for cdict in vW_results.values()
        if ((cdict.get("Axonal_SARM1_SIRT") or {}).get("oxphos_adjusted") or {}).get("p", 1.0) < 0.05
    )
    verdict_vW = "SUPPORTED" if (nad_sig_cohorts >= 2 or ax_sig_cohorts >= 2) else ("PARTIAL" if (nad_sig_cohorts + ax_sig_cohorts) >= 1 else "NOT_SUPPORTED")
    res_vW = {
        "study_id": "REV002CvW",
        "title": "NAD+ Salvage (NAMPT/NMNAT1-3) and SARM1/STMN2/SIRT3-5 Axonal Maintenance Beyond Generic OXPHOS",
        "track": "Track VI",
        "execution_grade": "E4",
        "scientific_verdict": verdict_vW,
        "falsification_id": "F17",
        "metrics": {
            "cohorts": vW_results,
            "nad_salvage_sig_cohorts_oxphos_adj": nad_sig_cohorts,
            "axonal_sarm1_sirt_sig_cohorts_oxphos_adj": ax_sig_cohorts,
        },
        "headline": (
            f"NAD+ salvage survives OXPHOS+housekeeping control in {nad_sig_cohorts}/3 cohorts; "
            f"SARM1/STMN2/SIRT3-5 axonal maintenance survives in {ax_sig_cohorts}/3 cohorts (verdict={verdict_vW})."
        ),
    }
    write_json(RESULTS_DIR / "REV002CvW_summary.json", res_vW)
    print(f"  -> vW done: NAD_sig={nad_sig_cohorts}/3, Axonal_sig={ax_sig_cohorts}/3, verdict={verdict_vW}")

    # =========================================================================
    # REV002CvX — ER Calcium-Bioenergetic Coupling vs Expression-Matched Background (F18)
    # =========================================================================
    print("[REV002CvX] Testing ER Calcium-Bioenergetic gene pairs vs 500 expression-matched background pairs...")
    target_pairs = [
        ("ATP2A2", "NAMPT"),
        ("ATP2A2", "NDUFS1"),
        ("ORAI1", "CCDC71L"),
        ("STIM1", "ATP2A2"),
        ("CACNA1C", "LARS2"),
        ("CACNA1C", "MRPL11"),
    ]
    vX_cohorts = {}
    rng = np.random.default_rng(RANDOM_SEED)
    for cname, expr in [("GSE87610_L3L5_Pyr", e87), ("GSE102556_Human6Reg", e10)]:
        if expr.empty or expr.shape[0] < 1000:
            continue
        gene_means = expr.mean(axis=1)
        all_genes = gene_means.index.to_numpy()
        pair_res = {}
        for g1, g2 in target_pairs:
            if g1 not in expr.index or g2 not in expr.index:
                continue
            v1 = expr.loc[g1].values.astype(float)
            v2 = expr.loc[g2].values.astype(float)
            mask = np.isfinite(v1) & np.isfinite(v2)
            if mask.sum() < 20:
                continue
            r_obs, p_obs = stats.pearsonr(v1[mask], v2[mask])
            # Build expression-matched null pool (within +/- 0.5 SD of mean expression for g1 and g2)
            sd_m = float(gene_means.std())
            pool1 = all_genes[np.abs(gene_means.values - gene_means[g1]) <= 0.5 * sd_m]
            pool2 = all_genes[np.abs(gene_means.values - gene_means[g2]) <= 0.5 * sd_m]
            if len(pool1) < 30:
                pool1 = all_genes
            if len(pool2) < 30:
                pool2 = all_genes
            idx1 = rng.choice(pool1, size=500, replace=True)
            idx2 = rng.choice(pool2, size=500, replace=True)
            M1 = expr.loc[idx1].values.astype(float)
            M2 = expr.loc[idx2].values.astype(float)
            # Vectorized Pearson r across 500 matched random pairs
            M1c = M1 - M1.mean(axis=1, keepdims=True)
            M2c = M2 - M2.mean(axis=1, keepdims=True)
            num = np.sum(M1c * M2c, axis=1)
            den = np.sqrt(np.sum(M1c ** 2, axis=1) * np.sum(M2c ** 2, axis=1))
            valid_d = den > 0
            null_r = num[valid_d] / den[valid_d]
            p_emp = float((1 + np.sum(np.abs(null_r) >= abs(r_obs))) / (len(null_r) + 1))
            pct_rank = float(np.mean(np.abs(null_r) < abs(r_obs)))
            pair_res[f"{g1}__{g2}"] = {
                "r_obs": float(r_obs),
                "p_pearson": float(p_obs),
                "null_abs_r_median": float(np.median(np.abs(null_r))),
                "null_abs_r_95pct": float(np.percentile(np.abs(null_r), 95)),
                "p_emp_matched_bg": p_emp,
                "abs_r_percentile": pct_rank,
                "n_samples": int(mask.sum()),
            }
        vX_cohorts[cname] = pair_res

    # Count pairs beating expression-matched background (p_emp < 0.05) in both cohorts
    pairs_sig_both = []
    for g1, g2 in target_pairs:
        pk = f"{g1}__{g2}"
        n_c = sum(1 for cdict in vX_cohorts.values() if (cdict.get(pk) or {}).get("p_emp_matched_bg", 1.0) < 0.05)
        if n_c >= 2:
            pairs_sig_both.append(pk)
    verdict_vX = "SUPPORTED" if len(pairs_sig_both) >= 2 else ("PARTIAL" if len(pairs_sig_both) == 1 else "NOT_SUPPORTED")
    res_vX = {
        "study_id": "REV002CvX",
        "title": "ER Calcium-Bioenergetic Coupling (ATP2A2/ORAI1/STIM1/CACNA1C) vs Expression-Matched Background Pairs",
        "track": "Track VI",
        "execution_grade": "E4",
        "scientific_verdict": verdict_vX,
        "falsification_id": "F18",
        "metrics": {
            "n_matched_bg_pairs": 500,
            "cohorts": vX_cohorts,
            "pairs_beating_bg_in_both_cohorts": pairs_sig_both,
        },
        "headline": (
            f"ER Ca2+-bioenergetic gene pairs vs 500 expression-matched background pairs across GSE87610 & GSE102556: "
            f"{len(pairs_sig_both)}/{len(target_pairs)} pairs beat matched background in both cohorts ({', '.join(pairs_sig_both) if pairs_sig_both else 'none'})."
        ),
    }
    write_json(RESULTS_DIR / "REV002CvX_summary.json", res_vX)
    print(f"  -> vX done: {len(pairs_sig_both)}/{len(target_pairs)} pairs beat matched background in both cohorts, verdict={verdict_vX}")

    # =========================================================================
    # REV002CvY — Polyamine-Hypusine Translation Axis (F19)
    # =========================================================================
    print("[REV002CvY] Running Polyamine x Hypusine Translation Axis audit...")
    vY_cohorts = {}
    for cname, sc in [("GSE87610_L3L5_Pyr", sc87), ("GSE102556_Human6Reg", sc10), ("GSE213982_snRNA_All", sc21)]:
        if sc.empty:
            continue
        c_res = {}
        if "Polyamine_Core" in sc.columns and "Hypusine_Translation" in sc.columns:
            c_res["Polyamine_to_Hypusine_adj"] = partial_ols(sc, "Hypusine_Translation", "Polyamine_Core", ["Housekeeping", "Cytosolic_Ribosome"])
        if "IM_burden" in sc.columns and "Polyamine_Core" in sc.columns:
            c_res["IM_to_Polyamine_adj"] = partial_ols(sc, "Polyamine_Core", "IM_burden", ["Housekeeping"])
        if "IM_burden" in sc.columns and "Hypusine_Translation" in sc.columns:
            c_res["IM_to_Hypusine_adj"] = partial_ols(sc, "Hypusine_Translation", "IM_burden", ["Housekeeping", "Cytosolic_Ribosome"])
        if "Hypusine_Translation" in sc.columns and "Mito_Ribosome" in sc.columns:
            c_res["Hypusine_to_MitoRibo_adj"] = partial_ols(sc, "Mito_Ribosome", "Hypusine_Translation", ["Housekeeping", "Cytosolic_Ribosome"])
        vY_cohorts[cname] = c_res

    poly_sig = sum(
        1 for cdict in vY_cohorts.values()
        if ((cdict.get("IM_to_Polyamine_adj") or {}).get("p", 1.0) < 0.05)
        or ((cdict.get("Polyamine_to_Hypusine_adj") or {}).get("p", 1.0) < 0.05)
    )
    verdict_vY = "SUPPORTED" if poly_sig >= 2 else ("PARTIAL" if poly_sig == 1 else "NOT_SUPPORTED")
    res_vY = {
        "study_id": "REV002CvY",
        "title": "Polyamine Metabolism (ODC1/AMD1/SRM/SMS) x Hypusine-Translation (EIF5A/DHPS/DOHH) Axis",
        "track": "Track VI",
        "execution_grade": "E4",
        "scientific_verdict": verdict_vY,
        "falsification_id": "F19",
        "metrics": {
            "cohorts": vY_cohorts,
            "n_cohorts_with_adj_polyamine_or_hypusine_signal": poly_sig,
        },
        "headline": (
            f"Polyamine-hypusine axis survives housekeeping+cytosolic-ribosome control in {poly_sig}/3 human brain cohorts (verdict={verdict_vY})."
        ),
    }
    write_json(RESULTS_DIR / "REV002CvY_summary.json", res_vY)
    print(f"  -> vY done: sig_cohorts={poly_sig}/3, verdict={verdict_vY}")

    # =========================================================================
    # REV002CvZ — Kennedy Phospholipid Pathway x Synaptic/Myelin Resilience (F20)
    # =========================================================================
    print("[REV002CvZ] Running Kennedy Phospholipid x Synaptic/Myelin Resilience audit...")
    vZ_cohorts = {}
    for cname, sc in [("GSE87610_L3L5_Pyr", sc87), ("GSE102556_Human6Reg", sc10), ("GSE213982_snRNA_All", sc21)]:
        if sc.empty or "Kennedy_Core" not in sc.columns:
            continue
        c_res = {}
        for tgt in ("CGR_Synaptic_Plasticity", "Adhesion_PSD", "Myelin_Integrity", "IM_burden"):
            if tgt in sc.columns:
                c_res[f"Kennedy_to_{tgt}_adj"] = partial_ols(sc, tgt, "Kennedy_Core", ["Housekeeping"])
        vZ_cohorts[cname] = c_res

    # Also test Oligodendrocyte & OPC specific Kennedy -> Myelin in GSE213982
    if not sc21.empty and not m21.empty and "Kennedy_Core" in sc21.columns and "Myelin_Integrity" in sc21.columns:
        for ct in ("Oligodendrocytes", "OPCs", "Excitatory"):
            idx_ct = m21[m21["cell_type"] == ct].index
            if len(idx_ct) >= 20:
                sub = sc21.loc[idx_ct]
                vZ_cohorts[f"GSE213982_{ct}"] = {
                    "Kennedy_to_Myelin_adj": partial_ols(sub, "Myelin_Integrity", "Kennedy_Core", ["Housekeeping"]),
                    "Kennedy_to_Synaptic_adj": partial_ols(sub, "CGR_Synaptic_Plasticity", "Kennedy_Core", ["Housekeeping"]) if "CGR_Synaptic_Plasticity" in sub.columns else None,
                }

    ken_sig = sum(
        1 for cname in ("GSE87610_L3L5_Pyr", "GSE102556_Human6Reg", "GSE213982_snRNA_All")
        if ((vZ_cohorts.get(cname, {}).get("Kennedy_to_CGR_Synaptic_Plasticity_adj") or {}).get("p", 1.0) < 0.05)
        or ((vZ_cohorts.get(cname, {}).get("Kennedy_to_Myelin_Integrity_adj") or {}).get("p", 1.0) < 0.05)
    )
    verdict_vZ = "SUPPORTED" if ken_sig >= 2 else ("PARTIAL" if ken_sig == 1 else "NOT_SUPPORTED")
    res_vZ = {
        "study_id": "REV002CvZ",
        "title": "Kennedy Phospholipid Pathway (CHKA/PCYT1A/CEPT1/CHPT1) x Synaptic and Myelin Resilience",
        "track": "Track VI",
        "execution_grade": "E4",
        "scientific_verdict": verdict_vZ,
        "falsification_id": "F20",
        "metrics": {
            "cohorts": vZ_cohorts,
            "n_cohorts_kennedy_resilience_sig": ken_sig,
        },
        "headline": (
            f"Kennedy phospholipid pathway shows housekeeping-adjusted coupling with synaptic/myelin resilience in {ken_sig}/3 brain cohorts (verdict={verdict_vZ})."
        ),
    }
    write_json(RESULTS_DIR / "REV002CvZ_summary.json", res_vZ)
    print(f"  -> vZ done: sig_cohorts={ken_sig}/3, verdict={verdict_vZ}")
    print("[STAGE 4 COMPLETE] Track VI (REV002CvV-vZ) finished cleanly.")


if __name__ == "__main__":
    run_stage4()
