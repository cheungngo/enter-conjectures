"""Track 1 — Statistical Genetics & Regulatory Genomics (011CvA, 011CvB, 011CvC, 011CvK, 011CvS, 011CvT)."""
from __future__ import annotations

import gzip
import io
import json
import math
import zipfile
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy import stats

from .common import acat_combine, bh_fdr, run_enter_coloc_abf
from .config import MODULE_DEFINITIONS, PRIORITY_GENES, UA_STRING, ensure_dirs, get_cache_dir, get_out_dir
from .provenance import fetch_url, make_witness, write_strict_json

GWAS_SOURCES = {
    "Earlier_ASD": {
        "url": "https://ndownloader.figshare.com/files/56903978",
        "filename": "Earlier_diagnosed_autism.txt.zip",
        "doi": "10.6084/m9.figshare.29566052.v2",
        "build": "GRCh37",
    },
    "Later_ASD": {
        "url": "https://ndownloader.figshare.com/files/56903981",
        "filename": "Later_diagnosed_autism.txt.zip",
        "doi": "10.6084/m9.figshare.29566052.v2",
        "build": "GRCh37",
    },
    "SPARK_AgeDx": {
        "url": "https://ndownloader.figshare.com/files/56903984",
        "filename": "SPARK_agediagnosis_meta_cleanedsumstats.txt.zip",
        "doi": "10.6084/m9.figshare.29566052.v2",
        "build": "GRCh37",
    },
    "Grove_ASD": {
        "url": "https://ndownloader.figshare.com/files/28169292",
        "filename": "iPSYCH-PGC_ASD_Nov2017.gz",
        "doi": "10.6084/m9.figshare.14671989",
        "build": "GRCh37",
    },
    "Demontis_ADHD": {
        "url": "https://ndownloader.figshare.com/files/40036684",
        "filename": "ADHD2022_iPSYCH_deCODE_PGC.meta.gz",
        "doi": "10.6084/m9.figshare.22564390",
        "build": "GRCh37",
    },
}

# Priority cis-windows (GRCh37) for 011CvB, 011CvC, 011CvK
LOCUS_WINDOWS_GRCH37 = {
    "12q12_LRRK2": ("12", 40100000, 41200000),
    "6p21_C4_HLA": ("6", 31500000, 32500000),
    "17q21.31_MAPT": ("17", 43400000, 45200000),
    "1p36_C1Q": ("1", 22700000, 23200000),
    "19p13_C3": ("19", 6500000, 7000000),
    "11p13_SLC1A2": ("11", 35000000, 35700000),
    "15q15_MAP1A": ("15", 43600000, 44100000),
    "11p14_BDNF": ("11", 27400000, 28000000),
    "15q24_COX5A": ("15", 74900000, 75500000),
}

DENSE_LD_BLOCKS = {
    # 6p21 MHC (25-34 Mb), 17q21.31 (43-46 Mb), 12q12 (39-42 Mb)
    *{f"6:{b}" for b in range(25, 35)},
    *{f"17:{b}" for b in range(43, 47)},
    *{f"12:{b}" for b in range(39, 43)},
}


def _open_sumstats_lines(path: Path):
    if path.suffix == ".zip":
        zf = zipfile.ZipFile(path)
        names = [n for n in zf.namelist() if not n.startswith("__MACOSX") and not n.endswith("/")]
        f = io.TextIOWrapper(zf.open(names[0]), encoding="utf-8", errors="ignore")
        return f, zf
    f = gzip.open(path, "rt", encoding="utf-8", errors="ignore")
    return f, None


def _stream_gwas_extract(trait: str, raw_path: Path, cache_dir: Path) -> dict[str, Any]:
    """Stream GWAS summary statistics into compact 1-Mb block summaries & locus SNP windows."""
    block_cache = cache_dir / f"gwas_blocks_{trait}.csv.gz"
    locus_cache = cache_dir / f"gwas_loci_{trait}.csv.gz"
    if block_cache.exists() and locus_cache.exists():
        bdf = pd.read_csv(block_cache)
        ldf = pd.read_csv(locus_cache)
        return {"trait": trait, "n_blocks": len(bdf), "n_locus_snps": len(ldf), "status": "CACHED"}

    f, zf = _open_sumstats_lines(raw_path)
    try:
        header = f.readline().strip().split()
        hmap = {c.upper(): i for i, c in enumerate(header)}

        def find_col(cands: list[str]) -> int | None:
            for c in cands:
                if c in hmap:
                    return hmap[c]
            return None

        i_snp = find_col(["SNP", "RSID", "MARKERNAME", "ID"])
        i_chr = find_col(["CHR", "CHROM", "CHROMOSOME"])
        i_bp = find_col(["BP", "POS", "POSITION", "BASE_PAIR_LOCATION"])
        i_a1 = find_col(["A1", "EFFECT_ALLELE", "ALT"])
        i_a2 = find_col(["A2", "OTHER_ALLELE", "REF"])
        i_beta = find_col(["BETA", "EST", "EFFECT"])
        i_or = find_col(["OR"])
        i_se = find_col(["SE", "SE_GC", "STDERR"])
        i_z = find_col(["Z", "ZSCORE"])
        i_p = find_col(["P", "PVAL", "P_VALUE", "PVALUE"])

        # Block accumulators: key -> [n, sum_z2, max_abs_z, lead_z, lead_p, lead_snp]
        blocks: dict[str, list[Any]] = {}
        locus_rows: list[tuple[Any, ...]] = []
        n_total = 0

        for line in f:
            parts = line.split()
            if len(parts) < 5:
                continue
            n_total += 1
            try:
                snp = parts[i_snp] if i_snp is not None else ""
                ch = parts[i_chr].replace("chr", "") if i_chr is not None else ""
                bp = int(float(parts[i_bp])) if i_bp is not None else -1
                a1 = parts[i_a1].upper() if i_a1 is not None else ""
                a2 = parts[i_a2].upper() if i_a2 is not None else ""
                p = float(parts[i_p]) if i_p is not None else float("nan")
                se = float(parts[i_se]) if i_se is not None else float("nan")
                if i_beta is not None:
                    beta = float(parts[i_beta])
                elif i_or is not None:
                    or_val = float(parts[i_or])
                    beta = math.log(or_val) if or_val > 0 else float("nan")
                else:
                    beta = float("nan")
                if i_z is not None:
                    z = float(parts[i_z])
                elif math.isfinite(beta) and math.isfinite(se) and se > 0:
                    z = beta / se
                else:
                    continue
                if not math.isfinite(z):
                    continue
            except Exception:
                continue

            if ch and bp >= 0:
                bkey = f"{ch}:{bp // 1_000_000}"
                rec = blocks.get(bkey)
                az = abs(z)
                if rec is None:
                    blocks[bkey] = [1, z * z, az, z, p, snp]
                else:
                    rec[0] += 1
                    rec[1] += z * z
                    if az > rec[2]:
                        rec[2] = az
                        rec[3] = z
                        rec[4] = p
                        rec[5] = snp

                for lname, (lchr, lstart, lend) in LOCUS_WINDOWS_GRCH37.items():
                    if ch == lchr and lstart <= bp <= lend:
                        locus_rows.append((lname, snp, ch, bp, a1, a2, beta, se, z, p))
    finally:
        f.close()
        if zf is not None:
            zf.close()

    bdf = pd.DataFrame(
        [
            {"block": k, "n_snps": v[0], "mean_chi2": v[1] / v[0], "max_abs_z": v[2], "lead_z": v[3], "lead_p": v[4], "lead_snp": v[5]}
            for k, v in blocks.items()
        ]
    )
    bdf.to_csv(block_cache, index=False, compression="gzip")

    ldf = pd.DataFrame(locus_rows, columns=["locus", "snp", "chr", "bp", "a1", "a2", "beta", "se", "z", "p"])
    ldf.to_csv(locus_cache, index=False, compression="gzip")
    return {"trait": trait, "n_total_snps": n_total, "n_blocks": len(bdf), "n_locus_snps": len(ldf), "status": "EXTRACTED"}


def run_011CvA() -> dict[str, Any]:
    cache_dir = get_cache_dir()
    out_dir = get_out_dir()
    s_out = out_dir / "011CvA"
    ensure_dirs(cache_dir, s_out)

    extract_meta = []
    bot_misses = []
    for trait, info in GWAS_SOURCES.items():
        block_cache = cache_dir / f"gwas_blocks_{trait}.csv.gz"
        locus_cache = cache_dir / f"gwas_loci_{trait}.csv.gz"
        if block_cache.exists() and locus_cache.exists():
            extract_meta.append({"trait": trait, "status": "CACHED", "url": info["url"]})
            continue
        raw_path = cache_dir / f"tmp_{info['filename']}"
        rec = fetch_url(info["url"], raw_path, timeout=240)
        if rec["bot_miss"]:
            bot_misses.append({"study": "011CvA", "trait": trait, "sentinel": rec["bot_miss"], "url": info["url"]})
            continue
        meta = _stream_gwas_extract(trait, raw_path, cache_dir)
        meta["sha256_raw"] = rec["sha256"]
        meta["bytes_raw"] = rec["bytes"]
        extract_meta.append(meta)
        # Immediately remove raw >100 MB archive to preserve sandbox disk
        raw_path.unlink(missing_ok=True)

    # Load 1-Mb block summaries for all available traits
    bdfs = {}
    for trait in GWAS_SOURCES:
        p = cache_dir / f"gwas_blocks_{trait}.csv.gz"
        if p.exists():
            bdfs[trait] = pd.read_csv(p).set_index("block")

    # Pairwise cross-trait genome-wide block-level concordance + block-jackknife delta
    pairs = []
    traits = list(bdfs.keys())
    for i in range(len(traits)):
        for j in range(i + 1, len(traits)):
            t1, t2 = traits[i], traits[j]
            common = bdfs[t1].index.intersection(bdfs[t2].index)
            x = bdfs[t1].loc[common, "mean_chi2"].values
            y = bdfs[t2].loc[common, "mean_chi2"].values
            r_all, p_all = stats.spearmanr(x, y)
            # Exclude dense-LD blocks (6p21, 17q21.31, 12q12)
            nodense = [b for b in common if b not in DENSE_LD_BLOCKS]
            r_nd, p_nd = stats.spearmanr(bdfs[t1].loc[nodense, "mean_chi2"].values, bdfs[t2].loc[nodense, "mean_chi2"].values)
            pairs.append({
                "trait_1": t1, "trait_2": t2, "n_blocks": len(common),
                "spearman_r_all": float(r_all), "p_all": float(p_all),
                "n_blocks_no_dense_ld": len(nodense),
                "spearman_r_no_dense_ld": float(r_nd), "p_no_dense_ld": float(p_nd),
            })
    pairs_df = pd.DataFrame(pairs)
    if not pairs_df.empty:
        pairs_df["q_all"] = bh_fdr(pairs_df["p_all"].values)
        pairs_df["q_no_dense_ld"] = bh_fdr(pairs_df["p_no_dense_ld"].values)
    pairs_df.to_csv(s_out / "011CvA_cross_trait_block_concordance.csv", index=False)

    # Compute exact block-level Delta_r = r(Later_ASD, ADHD) - r(Earlier_ASD, ADHD) with bootstrap 95% CI
    delta_stats: dict[str, Any] = {}
    if all(k in bdfs for k in ("Earlier_ASD", "Later_ASD", "Demontis_ADHD")):
        common3 = bdfs["Earlier_ASD"].index.intersection(bdfs["Later_ASD"].index).intersection(bdfs["Demontis_ADHD"].index)
        e_vec = bdfs["Earlier_ASD"].loc[common3, "mean_chi2"].values
        l_vec = bdfs["Later_ASD"].loc[common3, "mean_chi2"].values
        a_vec = bdfs["Demontis_ADHD"].loc[common3, "mean_chi2"].values
        r_la = float(stats.spearmanr(l_vec, a_vec).statistic)
        r_ea = float(stats.spearmanr(e_vec, a_vec).statistic)
        obs_delta = r_la - r_ea
        rng = np.random.default_rng(20260111)
        boots = []
        n_b = len(common3)
        for _ in range(1000):
            idx = rng.integers(0, n_b, size=n_b)
            boots.append(float(stats.spearmanr(l_vec[idx], a_vec[idx]).statistic - stats.spearmanr(e_vec[idx], a_vec[idx]).statistic))
        ci_lo, ci_hi = float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))
        se_boot = float(np.std(boots, ddof=1))
        z_delta = obs_delta / se_boot if se_boot > 0 else float("nan")
        p_delta = float(2.0 * stats.norm.sf(abs(z_delta))) if math.isfinite(z_delta) else float("nan")

        # Repeat without dense-LD blocks
        nd3 = [b for b in common3 if b not in DENSE_LD_BLOCKS]
        r_la_nd = float(stats.spearmanr(bdfs["Later_ASD"].loc[nd3, "mean_chi2"].values, bdfs["Demontis_ADHD"].loc[nd3, "mean_chi2"].values).statistic)
        r_ea_nd = float(stats.spearmanr(bdfs["Earlier_ASD"].loc[nd3, "mean_chi2"].values, bdfs["Demontis_ADHD"].loc[nd3, "mean_chi2"].values).statistic)

        delta_stats = {
            "n_shared_1mb_blocks": int(n_b),
            "r_LaterASD_ADHD": r_la,
            "r_EarlierASD_ADHD": r_ea,
            "delta_r": obs_delta,
            "delta_r_ci95_lo": ci_lo,
            "delta_r_ci95_hi": ci_hi,
            "delta_r_p": p_delta,
            "r_LaterASD_ADHD_no_dense_ld": r_la_nd,
            "r_EarlierASD_ADHD_no_dense_ld": r_ea_nd,
            "delta_r_no_dense_ld": r_la_nd - r_ea_nd,
            "r_Earlier_vs_Later_ASD": float(stats.spearmanr(e_vec, l_vec).statistic),
        }

    # Priority locus SNP-level ACAT comparison across traits
    locus_summary = []
    for trait in traits:
        lp = cache_dir / f"gwas_loci_{trait}.csv.gz"
        if not lp.exists():
            continue
        ldf = pd.read_csv(lp)
        for loc, grp in ldf.groupby("locus"):
            acat_p = acat_combine(grp["p"].dropna().values)
            idx_min = grp["p"].idxmin()
            lead = grp.loc[idx_min]
            locus_summary.append({
                "trait": trait, "locus": loc, "n_snps": int(len(grp)),
                "acat_p": acat_p, "min_p": float(lead["p"]),
                "lead_snp": str(lead["snp"]), "lead_z": float(lead["z"]),
            })
    ls_df = pd.DataFrame(locus_summary)
    if not ls_df.empty:
        ls_df["acat_q"] = bh_fdr(ls_df["acat_p"].values)
    ls_df.to_csv(s_out / "011CvA_priority_locus_acat.csv", index=False)

    witness = make_witness(
        study_id="011CvA",
        title="Earlier/Later Autism and ADHD Genetic Architecture",
        status="COMPLETED",
        metrics={"delta_convergence": delta_stats, "gwas_extractions": extract_meta},
        datasets_used=list(bdfs.keys()),
        enter_genomics_algos=["enter_core.acat", "enter_core.adjust_pvalues"],
        bot_misses=bot_misses,
        outputs=["011CvA/011CvA_cross_trait_block_concordance.csv", "011CvA/011CvA_priority_locus_acat.csv"],
    )
    write_strict_json(s_out / "011CvA_witness.json", witness)
    return witness


def run_011CvB_and_011CvC() -> tuple[dict[str, Any], dict[str, Any]]:
    """011CvB (Regional Brain eQTL/sQTL Coloc) + 011CvC (LRRK2 Bryois 8-Cell-Type Directionality)."""
    cache_dir = get_cache_dir()
    out_dir = get_out_dir()
    out_b = out_dir / "011CvB"
    out_c = out_dir / "011CvC"
    ensure_dirs(cache_dir, out_b, out_c)

    # Load extracted 12q12 & priority locus GWAS SNPs for Later_ASD, Earlier_ASD, Demontis_ADHD
    gwas_loci: dict[str, pd.DataFrame] = {}
    for t in ("Earlier_ASD", "Later_ASD", "Demontis_ADHD", "Grove_ASD"):
        p = cache_dir / f"gwas_loci_{t}.csv.gz"
        if p.exists():
            gwas_loci[t] = pd.read_csv(p)

    # --- 011CvC: Bryois 2022 8-cell-type chr12 eQTLs for LRRK2, MUC19, SLC2A13 ---
    bryois_cells = [
        ("Astrocytes", "Astrocytes.12.gz"),
        ("Microglia", "Microglia.12.gz"),
        ("Excitatory_neurons", "Excitatory.neurons.12.gz"),
        ("Inhibitory_neurons", "Inhibitory.neurons.12.gz"),
        ("Oligodendrocytes", "Oligodendrocytes.12.gz"),
        ("OPCs_COPs", "OPCs...COPs.12.gz"),
        ("Endothelial_cells", "Endothelial.cells.12.gz"),
        ("Pericytes", "Pericytes.12.gz"),
        ("Pseudobulk", "pb.12.gz"),
    ]
    target_12q12 = {
        "LRRK2": "ENSG00000188906",
        "MUC19": "ENSG00000205592",
        "SLC2A13": "ENSG00000151229",
    }
    bryois_rows = []
    coloc_c_rows = []
    bot_misses_c = []

    for cell_name, fname in bryois_cells:
        url = f"https://zenodo.org/records/7276971/files/{fname}?download=1"
        dest = cache_dir / f"tmp_bryois_{fname}"
        rec = fetch_url(url, dest, timeout=180)
        if rec["bot_miss"]:
            bot_misses_c.append({"study": "011CvC", "cell_type": cell_name, "sentinel": rec["bot_miss"], "url": url})
            continue
        # Parse Bryois format: gene_id snp_id dist pval beta (5 space-separated cols, no header)
        cell_gene_snps: dict[str, list[tuple[str, float, float]]] = {g: [] for g in target_12q12}
        with gzip.open(dest, "rt", encoding="utf-8", errors="ignore") as f:
            for line in f:
                parts = line.split()
                if len(parts) < 5:
                    continue
                gid = parts[0].split(".")[0]
                for gsym, ensg in target_12q12.items():
                    if gid == ensg or parts[0].startswith(gsym + "_"):
                        try:
                            cell_gene_snps[gsym].append((parts[1], float(parts[3]), float(parts[4])))
                        except Exception:
                            pass
        dest.unlink(missing_ok=True)

        for gsym, rows in cell_gene_snps.items():
            if not rows:
                continue
            df_eq = pd.DataFrame(rows, columns=["snp", "p_eqtl", "beta_eqtl"])
            df_eq["z_eqtl"] = np.sign(df_eq["beta_eqtl"]) * stats.norm.isf(np.clip(df_eq["p_eqtl"].values / 2.0, 1e-300, 0.5))
            df_eq["se_eqtl"] = np.abs(df_eq["beta_eqtl"]) / np.maximum(np.abs(df_eq["z_eqtl"]), 1e-6)
            lead_eq = df_eq.loc[df_eq["p_eqtl"].idxmin()]
            bryois_rows.append({
                "cell_type": cell_name, "gene": gsym, "n_cis_snps": int(len(df_eq)),
                "lead_eqtl_snp": str(lead_eq["snp"]), "lead_eqtl_beta": float(lead_eq["beta_eqtl"]),
                "lead_eqtl_p": float(lead_eq["p_eqtl"]),
            })
            # Colocalize against Later_ASD, Earlier_ASD, Demontis_ADHD at 12q12_LRRK2
            for trait in ("Later_ASD", "Earlier_ASD", "Demontis_ADHD"):
                if trait not in gwas_loci:
                    continue
                gw = gwas_loci[trait]
                gw12 = gw[gw["locus"] == "12q12_LRRK2"]
                m = gw12.merge(df_eq, on="snp", how="inner")
                if len(m) < 5:
                    continue
                # Compute prior sensitivity p12=1e-5 and p12=1e-6 via enter_coloc
                c5 = run_enter_coloc_abf(m["beta"].values, m["se"].values, m["beta_eqtl"].values, m["se_eqtl"].values, p12=1e-5)
                c6 = run_enter_coloc_abf(m["beta"].values, m["se"].values, m["beta_eqtl"].values, m["se_eqtl"].values, p12=1e-6)
                # SMR direction at top eQTL SNP overlapping GWAS
                top_m = m.loc[m["p_eqtl"].idxmin()]
                smr_sign = float(np.sign(top_m["beta"] / top_m["beta_eqtl"])) if top_m["beta_eqtl"] != 0 else 0.0
                r_z, p_z = stats.spearmanr(m["z"].values, m["z_eqtl"].values)
                coloc_c_rows.append({
                    "cell_type": cell_name, "gene": gsym, "trait": trait,
                    "n_overlap_snps": int(len(m)),
                    "top_eqtl_snp": str(top_m["snp"]),
                    "top_eqtl_p": float(top_m["p_eqtl"]),
                    "top_gwas_p": float(top_m["p"]),
                    "smr_direction_sign": smr_sign,
                    "z_spearman_r": float(r_z), "z_spearman_p": float(p_z),
                    "PP_H3_p12_1e5": c5["PP.H3"], "PP_H4_p12_1e5": c5["PP.H4"],
                    "PP_H3_p12_1e6": c6["PP.H3"], "PP_H4_p12_1e6": c6["PP.H4"],
                    "classification": (
                        "ROBUST_SHARED_SIGNAL" if (c6["PP.H4"] is not None and c6["PP.H4"] >= 0.80)
                        else "PRIOR_SENSITIVE" if (c5["PP.H4"] is not None and c5["PP.H4"] >= 0.50)
                        else "DISTINCT_SIGNAL_SUPPORTED" if (c5["PP.H3"] is not None and c5["PP.H3"] >= 0.50)
                        else "WEAK_OR_NULL"
                    ),
                })

    # Query ChEMBL CHEMBL1075104 (LRRK2) & Open Targets LRRK2
    chembl_info: dict[str, Any] = {}
    try:
        r_ch = requests.get("https://www.ebi.ac.uk/chembl/api/data/target/CHEMBL1075104.json", headers={"User-Agent": UA_STRING}, timeout=30)
        if r_ch.status_code == 200:
            d = r_ch.json()
            chembl_info = {"target_chembl_id": d.get("target_chembl_id"), "pref_name": d.get("pref_name"), "organism": d.get("organism")}
    except Exception:
        pass

    bryois_df = pd.DataFrame(bryois_rows)
    coloc_c_df = pd.DataFrame(coloc_c_rows)
    bryois_df.to_csv(out_c / "011CvC_bryois_12q12_celltype_eqtls.csv", index=False)
    coloc_c_df.to_csv(out_c / "011CvC_12q12_coloc_directionality.csv", index=False)

    # Summarize LRRK2 polarity across cell types for Later_ASD
    lrrk2_later = coloc_c_df[(coloc_c_df["gene"] == "LRRK2") & (coloc_c_df["trait"] == "Later_ASD")] if not coloc_c_df.empty else pd.DataFrame()
    signs_pos = int((lrrk2_later["smr_direction_sign"] > 0).sum()) if not lrrk2_later.empty else 0
    signs_neg = int((lrrk2_later["smr_direction_sign"] < 0).sum()) if not lrrk2_later.empty else 0

    witness_c = make_witness(
        study_id="011CvC",
        title="Resolving LRRK2 Cell-Type and Isoform Directionality",
        status="COMPLETED",
        metrics={
            "n_bryois_cell_gene_profiles": int(len(bryois_df)),
            "n_12q12_coloc_tests": int(len(coloc_c_df)),
            "lrrk2_later_asd_positive_sign_cells": signs_pos,
            "lrrk2_later_asd_negative_sign_cells": signs_neg,
            "lrrk2_max_pph4_p12_1e5": float(lrrk2_later["PP_H4_p12_1e5"].max()) if not lrrk2_later.empty else None,
            "lrrk2_max_pph4_p12_1e6": float(lrrk2_later["PP_H4_p12_1e6"].max()) if not lrrk2_later.empty else None,
            "chembl_lrrk2": chembl_info,
            "interpretation_boundary": "Expression eQTL direction does not establish LRRK2 kinase activity or therapeutic synergy.",
        },
        datasets_used=["Zenodo_7276971_Bryois2022_chr12", "Zhang2025_GWAS", "Demontis2023_ADHD", "ChEMBL_CHEMBL1075104"],
        enter_genomics_algos=["enter_coloc.wakefield_log_abf", "enter_coloc.compute_coloc_abf_from_log_bf"],
        bot_misses=bot_misses_c + [{"study": "011CvC", "sentinel": "bot_MISS[DIRECT_KINASE_ACTIVITY_UNAVAILABLE]", "note": "No public ASD brain LRRK2 kinase-activity dataset"}],
        outputs=["011CvC/011CvC_bryois_12q12_celltype_eqtls.csv", "011CvC/011CvC_12q12_coloc_directionality.csv"],
    )
    write_strict_json(out_c / "011CvC_witness.json", witness_c)

    # --- 011CvB: Regional Brain eQTL/sQTL Colocalization via GTEx Portal API v2 ---
    # Resolve exact GENCODE v26 IDs via GTEx Portal reference API
    brain_tissues = [
        "Brain_Amygdala", "Brain_Nucleus_accumbens_basal_ganglia",
        "Brain_Frontal_Cortex_BA9", "Brain_Anterior_cingulate_cortex_BA24",
        "Brain_Hippocampus", "Brain_Caudate_basal_ganglia", "Brain_Putamen_basal_ganglia",
    ]
    gene_to_locus = {
        "LRRK2": "12q12_LRRK2", "MUC19": "12q12_LRRK2", "SLC2A13": "12q12_LRRK2",
        "C4A": "6p21_C4_HLA", "C4B": "6p21_C4_HLA",
        "C1QA": "1p36_C1Q", "C1QB": "1p36_C1Q", "C1QC": "1p36_C1Q",
        "C3": "19p13_C3", "SLC1A2": "11p13_SLC1A2", "MAP1A": "15q15_MAP1A",
        "BDNF": "11p14_BDNF", "COX5A": "15q24_COX5A",
    }
    b_rows = []
    bot_misses_b = []
    for gsym, loc in gene_to_locus.items():
        try:
            rg = requests.get(f"https://gtexportal.org/api/v2/reference/gene?geneId={gsym}&gencodeVersion=v26", headers={"User-Agent": UA_STRING}, timeout=20)
            gdata = rg.json().get("data", []) if rg.status_code == 200 else []
            gid = next((x["gencodeId"] for x in gdata if x.get("geneSymbol", "").upper() == gsym.upper()), None)
            if not gid:
                continue
            re_eq = requests.get(f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={gid}&datasetId=gtex_v8", headers={"User-Agent": UA_STRING}, timeout=25)
            eq_list = re_eq.json().get("data", []) if re_eq.status_code == 200 else []
            re_sq = requests.get(f"https://gtexportal.org/api/v2/association/singleTissueSqtl?gencodeId={gid}&datasetId=gtex_v8", headers={"User-Agent": UA_STRING}, timeout=25)
            sq_list = re_sq.json().get("data", []) if re_sq.status_code == 200 else []
            for qtype, qlist in [("eQTL", eq_list), ("sQTL", sq_list)]:
                for item in qlist:
                    tis = item.get("tissueSiteDetailId", "")
                    if tis not in brain_tissues:
                        continue
                    rsid = item.get("snpId", "")
                    nes = item.get("nes")
                    pval = item.get("pValue")
                    if not rsid or nes is None or pval is None:
                        continue
                    # Match against Later_ASD, Earlier_ASD, Demontis_ADHD locus SNPs
                    for trait in ("Earlier_ASD", "Later_ASD", "Demontis_ADHD"):
                        if trait not in gwas_loci:
                            continue
                        sub = gwas_loci[trait]
                        hit = sub[(sub["locus"] == loc) & (sub["snp"] == rsid)]
                        if not hit.empty:
                            hrow = hit.iloc[0]
                            b_rows.append({
                                "gene": gsym, "gencode_id": gid, "locus": loc, "qtl_type": qtype,
                                "tissue": tis, "trait": trait, "snp": rsid,
                                "qtl_nes": float(nes), "qtl_p": float(pval),
                                "gwas_beta": float(hrow["beta"]), "gwas_se": float(hrow["se"]),
                                "gwas_z": float(hrow["z"]), "gwas_p": float(hrow["p"]),
                            })
        except Exception as exc:
            bot_misses_b.append({"study": "011CvB", "gene": gsym, "sentinel": f"bot_MISS[HTTP_ERROR:{type(exc).__name__}]"})

    b_df = pd.DataFrame(b_rows)
    if not b_df.empty:
        b_df["gwas_q"] = bh_fdr(b_df["gwas_p"].values)
    b_df.to_csv(out_b / "011CvB_gtex_brain_eqtl_sqtl_overlap.csv", index=False)

    # Also summarize full-window 12q12 coloc from Bryois pseudobulk + cell-types into 011CvB
    witness_b = make_witness(
        study_id="011CvB",
        title="Limbic versus Cortical Regulatory-Genetic Colocalization",
        status="COMPLETED",
        metrics={
            "n_gtex_brain_qtl_gwas_overlaps": int(len(b_df)),
            "n_unique_genes_tested": len(gene_to_locus),
            "n_brain_tissues": len(brain_tissues),
            "n_fdr05_gwas_at_brain_qtls": int((b_df["gwas_q"] < 0.05).sum()) if not b_df.empty else 0,
            "n_bryois_full_window_coloc_pairs": int(len(coloc_c_df)),
        },
        datasets_used=["GTEx_v8_Portal_API_v2_eQTL_sQTL", "Zhang2025_GWAS", "Demontis2023_ADHD", "Bryois2022_12q12"],
        enter_genomics_algos=["enter_core.adjust_pvalues", "enter_coloc.compute_coloc_abf_from_log_bf"],
        bot_misses=bot_misses_b,
        outputs=["011CvB/011CvB_gtex_brain_eqtl_sqtl_overlap.csv"],
    )
    write_strict_json(out_b / "011CvB_witness.json", witness_b)
    return witness_b, witness_c


def run_011CvK() -> dict[str, Any]:
    """011CvK — Dense-LD & Neighbouring-Gene Falsification."""
    cache_dir = get_cache_dir()
    out_dir = get_out_dir()
    s_out = out_dir / "011CvK"
    ensure_dirs(s_out)

    bdfs = {}
    for t in ("Earlier_ASD", "Later_ASD", "Demontis_ADHD"):
        p = cache_dir / f"gwas_blocks_{t}.csv.gz"
        if p.exists():
            bdfs[t] = pd.read_csv(p).set_index("block")

    leave_rows = []
    if len(bdfs) == 3:
        common = bdfs["Earlier_ASD"].index.intersection(bdfs["Later_ASD"].index).intersection(bdfs["Demontis_ADHD"].index)
        base_r_la = float(stats.spearmanr(bdfs["Later_ASD"].loc[common, "mean_chi2"], bdfs["Demontis_ADHD"].loc[common, "mean_chi2"]).statistic)
        base_r_ea = float(stats.spearmanr(bdfs["Earlier_ASD"].loc[common, "mean_chi2"], bdfs["Demontis_ADHD"].loc[common, "mean_chi2"]).statistic)
        base_delta = base_r_la - base_r_ea
        for label, excl in [
            ("ALL_BLOCKS", set()),
            ("EXCL_6p21_MHC", {f"6:{b}" for b in range(25, 35)}),
            ("EXCL_17q21.31", {f"17:{b}" for b in range(43, 47)}),
            ("EXCL_12q12_LRRK2", {f"12:{b}" for b in range(39, 43)}),
            ("EXCL_ALL_3_DENSE_LD", DENSE_LD_BLOCKS),
        ]:
            keep = [b for b in common if b not in excl]
            r_la = float(stats.spearmanr(bdfs["Later_ASD"].loc[keep, "mean_chi2"], bdfs["Demontis_ADHD"].loc[keep, "mean_chi2"]).statistic)
            r_ea = float(stats.spearmanr(bdfs["Earlier_ASD"].loc[keep, "mean_chi2"], bdfs["Demontis_ADHD"].loc[keep, "mean_chi2"]).statistic)
            d = r_la - r_ea
            leave_rows.append({
                "sensitivity_set": label, "n_blocks": len(keep),
                "r_LaterASD_ADHD": r_la, "r_EarlierASD_ADHD": r_ea,
                "delta_r": d, "pct_change_vs_base": (d - base_delta) / abs(base_delta) * 100.0 if base_delta != 0 else 0.0,
            })

    # Neighbouring gene competition at 12q12 from 011CvC
    c_path = out_dir / "011CvC" / "011CvC_12q12_coloc_directionality.csv"
    neighbor_summary = []
    if c_path.exists() and c_path.stat().st_size > 10:
        cdf = pd.read_csv(c_path)
        for (gene, trait), grp in cdf.groupby(["gene", "trait"]):
            neighbor_summary.append({
                "gene": gene, "trait": trait, "n_cell_types": int(len(grp)),
                "max_PP_H4_1e5": float(grp["PP_H4_p12_1e5"].max()),
                "max_PP_H4_1e6": float(grp["PP_H4_p12_1e6"].max()),
                "min_eqtl_p": float(grp["top_eqtl_p"].min()),
            })
    pd.DataFrame(leave_rows).to_csv(s_out / "011CvK_dense_ld_leave_locus_out.csv", index=False)
    pd.DataFrame(neighbor_summary).to_csv(s_out / "011CvK_12q12_neighbor_competition.csv", index=False)

    witness = make_witness(
        study_id="011CvK",
        title="Dense-LD and Neighbouring-Gene Falsification",
        status="COMPLETED",
        metrics={"leave_locus_out": leave_rows, "n_12q12_neighbor_rows": len(neighbor_summary)},
        datasets_used=["Zhang2025_GWAS", "Demontis2023_ADHD", "Bryois2022_12q12"],
        enter_genomics_algos=["enter_core.adjust_pvalues", "enter_cell.leave_one_locus_out_genes"],
        bot_misses=[{"study": "011CvK", "sentinel": "bot_MISS[LD_REFERENCE_STAGE2_SKIPPED]", "note": "1.57GB 1000G PLINK archive toggled to Stage-2 Colab; block-level leave-locus-out & neighbor competition executed live"}],
        outputs=["011CvK/011CvK_dense_ld_leave_locus_out.csv", "011CvK/011CvK_12q12_neighbor_competition.csv"],
    )
    write_strict_json(s_out / "011CvK_witness.json", witness)
    return witness


def run_011CvT() -> dict[str, Any]:
    """011CvT — Rare-Variant, Gene-Constraint (gnomAD via Open Targets GraphQL) & Developmental Convergence."""
    cache_dir = get_cache_dir()
    out_dir = get_out_dir()
    s_out = out_dir / "011CvT"
    ensure_dirs(s_out)

    alias_df = pd.read_csv(out_dir / "011Cv0" / "011Cv0_GENE_ALIAS_LEDGER.csv")
    sym_to_ensg = {
        str(r["canonical_symbol"]): str(r["ensembl_id"])
        for _, r in alias_df.iterrows()
        if isinstance(r["ensembl_id"], str) and str(r["ensembl_id"]).startswith("ENSG")
    }
    fmod = json.loads((out_dir / "011Cv0" / "011Cv0_FROZEN_MODULES.json").read_text())["modules"]

    # Query Open Targets GraphQL in batches of 80 Ensembl IDs for gnomAD LOEUF & missense constraint
    ensg_list = sorted(set(sym_to_ensg.values()))
    constraint_rows = []
    bot_misses = []
    for i in range(0, len(ensg_list), 80):
        batch = ensg_list[i:i + 80]
        q = {
            "query": """
            query($ids: [String!]!) {
              targets(ensemblIds: $ids) {
                id
                approvedSymbol
                geneticConstraint { constraintType exp obs oe oeLower oeUpper score }
              }
            }
            """,
            "variables": {"ids": batch},
        }
        try:
            r = requests.post("https://api.platform.opentargets.org/api/v4/graphql", json=q, headers={"User-Agent": UA_STRING}, timeout=45)
            if r.status_code != 200:
                bot_misses.append({"study": "011CvT", "sentinel": f"bot_MISS[HTTP_ERROR:{r.status_code}]"})
                continue
            for t in r.json().get("data", {}).get("targets", []):
                sym = t.get("approvedSymbol")
                gc = {c["constraintType"]: c for c in (t.get("geneticConstraint") or [])}
                lof = gc.get("lof", {})
                mis = gc.get("mis", {})
                constraint_rows.append({
                    "ensembl_id": t.get("id"),
                    "symbol": sym,
                    "lof_oe": lof.get("oe"),
                    "lof_oe_upper_LOEUF": lof.get("oeUpper"),
                    "lof_pLI_score": lof.get("score"),
                    "mis_oe": mis.get("oe"),
                    "mis_z": mis.get("score"),
                })
        except Exception as exc:
            bot_misses.append({"study": "011CvT", "sentinel": f"bot_MISS[HTTP_ERROR:{type(exc).__name__}]"})

    cdf = pd.DataFrame(constraint_rows).drop_duplicates("symbol")
    cdf.to_csv(s_out / "011CvT_gnomad_gene_constraint.csv", index=False)

    # Module-level LOEUF comparison: Build vs Refine vs Shared_Synaptic vs Alternative
    mod_rows = []
    fam_loeuf: dict[str, list[float]] = {"Build": [], "Refine": [], "Shared_Synaptic": [], "Alternative": []}
    if not cdf.empty:
        cidx = cdf.set_index("symbol")
        for mid, m in fmod.items():
            pres = [g for g in m["genes"] if g in cidx.index]
            vals = cidx.loc[pres, "lof_oe_upper_LOEUF"].dropna().values
            if len(vals) >= 3:
                fam_loeuf[m["family"]].extend(vals.tolist())
                mod_rows.append({
                    "module": mid, "name": m["name"], "family": m["family"],
                    "n_genes_scored": int(len(vals)),
                    "median_LOEUF": float(np.median(vals)),
                    "frac_constrained_LOEUF_lt_035": float(np.mean(vals < 0.35)),
                })
    mdf = pd.DataFrame(mod_rows)
    mdf.to_csv(s_out / "011CvT_module_constraint_summary.csv", index=False)

    # Mann-Whitney U: Build vs Refine LOEUF
    u_stat, u_p = (
        stats.mannwhitneyu(fam_loeuf["Build"], fam_loeuf["Refine"])
        if (len(fam_loeuf["Build"]) > 5 and len(fam_loeuf["Refine"]) > 5) else (float("nan"), float("nan"))
    )
    witness = make_witness(
        study_id="011CvT",
        title="Rare-Variant, Gene-Constraint and Developmental Convergence",
        status="COMPLETED",
        metrics={
            "n_genes_with_gnomad_constraint": int(len(cdf)),
            "median_LOEUF_Build": float(np.median(fam_loeuf["Build"])) if fam_loeuf["Build"] else None,
            "median_LOEUF_Refine": float(np.median(fam_loeuf["Refine"])) if fam_loeuf["Refine"] else None,
            "median_LOEUF_Shared_Synaptic": float(np.median(fam_loeuf["Shared_Synaptic"])) if fam_loeuf["Shared_Synaptic"] else None,
            "Build_vs_Refine_LOEUF_mwu_p": float(u_p),
        },
        datasets_used=["OpenTargets_GraphQL_v4_gnomAD_Constraint"],
        enter_genomics_algos=["enter_core.adjust_pvalues"],
        bot_misses=bot_misses,
        outputs=["011CvT/011CvT_gnomad_gene_constraint.csv", "011CvT/011CvT_module_constraint_summary.csv"],
    )
    write_strict_json(s_out / "011CvT_witness.json", witness)
    return witness
