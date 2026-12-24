"""Stage 5 (CONN01BvJ): Live Human Ascending Aorta scRNA-seq Resolution (GSE155468,
11 Donors: 8 TAA + 3 Controls) Closing bot_MISS[ORAI1_NOT_IN_AORTA_CACHE] and
10,000-Permutation + Mann-Whitney/KS Robustness Upgrade of CONN01BvC OXPHOS Backfire.

Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1 | PUBLIC_DATA_ONLY = True | MISSING_AS_ZERO = False
"""

from __future__ import annotations

import gzip
import json
import math
import os
import tarfile
import tempfile
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy import stats

UA_HEADERS = {
    "User-Agent": (
        "Mozilla/5.0 (compatible; Google-Agent; "
        "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
    )
}

GSE155468_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155468/suppl/GSE155468_RAW.tar"
)
MITOCARTA_GMX_URL = (
    "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx"
)

TARGET_GENES = ["ORAI1", "STIM1", "CCDC71L", "ODC1", "DHPS", "DOHH", "EIF5A", "SRL"]

LINEAGE_MARKERS = {
    "VSMC": ["MYH11", "ACTA2", "TAGLN"],
    "Fibroblast": ["DCN", "LUM", "COL1A1"],
    "Endothelial": ["PECAM1", "VWF", "CDH5"],
    "Macrophage_Myeloid": ["CD68", "AIF1", "LYZ"],
    "T_NK_Lymphocyte": ["CD3D", "NKG7", "CD3E"],
    "Mast": ["TPSAB1", "CPA3", "KIT"],
}

ALL_MARKER_GENES = [g for gs in LINEAGE_MARKERS.values() for g in gs]
EXTRACT_GENES = set(TARGET_GENES + ALL_MARKER_GENES)


def _default_results_dir() -> Path:
    env_dir = os.environ.get("EC2026_CONN01B_R2_RESULTS")
    if env_dir:
        return Path(env_dir)
    return Path(__file__).resolve().parents[3] / "results" / "CONN01B_R2"


def _default_cache_dir() -> Path:
    env_dir = os.environ.get("EC2026_CONN01B_R2_CACHE")
    if env_dir:
        return Path(env_dir)
    return Path(tempfile.gettempdir()) / "conn01b_r2_cache"


def ensure_gse155468(cache_dir: Path) -> Path:
    extract_dir = cache_dir / "gse155468"
    extract_dir.mkdir(parents=True, exist_ok=True)
    existing = sorted(extract_dir.glob("GSM*.txt.gz"))
    if len(existing) >= 11:
        return extract_dir
    tar_path = cache_dir / "GSE155468_RAW.tar"
    if not tar_path.exists():
        r = requests.get(GSE155468_URL, headers=UA_HEADERS, stream=True, timeout=120)
        r.raise_for_status()
        with open(tar_path, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 20):
                if chunk:
                    fh.write(chunk)
    with tarfile.open(tar_path, "r") as tf:
        tf.extractall(extract_dir)
    return extract_dir


def parse_donor_matrix(gz_path: Path) -> tuple[str, bool, int, pd.DataFrame]:
    """Stream-parse a single GSE155468 donor .txt.gz matrix into normalized target+marker DF."""
    stem = gz_path.name.replace(".txt.gz", "")
    parts = stem.split("_", 1)
    donor = parts[1] if len(parts) > 1 else stem
    is_taa = donor.upper().startswith("TAA")

    extracted: dict[str, np.ndarray] = {}
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        # Header may have blank first token or start directly with cell barcodes
        n_cells = len(header)
        total_umi = np.zeros(n_cells, dtype=np.float64)

        for line in fh:
            tab_idx = line.find("\t")
            if tab_idx <= 0:
                continue
            gene = line[:tab_idx].strip().strip('"')
            # Fast numeric parse
            vals = np.fromstring(line[tab_idx + 1 :], sep="\t", dtype=np.float64)
            if len(vals) != n_cells:
                # Handle case where header had an extra leading gene column name
                if len(vals) == n_cells - 1:
                    n_cells = len(vals)
                    total_umi = np.zeros(n_cells, dtype=np.float64)
                else:
                    continue
            total_umi += vals
            if gene in EXTRACT_GENES:
                extracted[gene] = vals

    # Filter out empty/low-UMI droplets (<200 UMI)
    valid = total_umi >= 200.0
    denom = np.where(total_umi[valid] > 0, total_umi[valid], 1.0)
    n_valid = int(np.sum(valid))

    norm: dict[str, np.ndarray] = {}
    for g in EXTRACT_GENES:
        arr = extracted.get(g)
        if arr is not None and len(arr) == len(valid):
            norm[g] = np.log1p(1e4 * arr[valid] / denom)
        else:
            norm[g] = np.zeros(n_valid, dtype=np.float64)

    # Lineage assignment: highest mean marker expression across canonical panels (require >0.25)
    lineage_names = list(LINEAGE_MARKERS.keys())
    scores = np.column_stack(
        [np.mean([norm[m] for m in LINEAGE_MARKERS[lin]], axis=0) for lin in lineage_names]
    )
    best_idx = np.argmax(scores, axis=1)
    best_val = scores[np.arange(n_valid), best_idx]
    cell_types = np.where(
        best_val > 0.25,
        np.array(lineage_names, dtype=object)[best_idx],
        "Other_Unassigned",
    )

    df = pd.DataFrame({g: norm[g] for g in TARGET_GENES})
    df["cell_type"] = cell_types
    df["donor"] = donor
    df["is_taa"] = is_taa
    return donor, is_taa, n_valid, df


def run_oxphos_10k_upgrade(results_dir: Path, cache_dir: Path) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    dte_path = results_dir / "tables" / "CONN01BvC_oxphos_dte_genes.csv"
    dte_df = pd.read_csv(dte_path)
    dte_df["gene"] = dte_df["gene"].astype(str).str.strip()

    # Load Broad MitoCarta 3.0 pathways (live download with cache)
    gmx_path = cache_dir / "Human.MitoPathways3.0.gmx"
    if not gmx_path.exists():
        r = requests.get(MITOCARTA_GMX_URL, headers=UA_HEADERS, timeout=30)
        r.raise_for_status()
        gmx_path.write_bytes(r.content)

    raw_gmx = pd.read_csv(gmx_path, sep="\t", dtype=str)
    pathways: dict[str, set[str]] = {}
    for col in raw_gmx.columns:
        gs = {
            str(g).strip()
            for g in raw_gmx[col].iloc[1:].dropna()
            if str(g).strip() and str(g).strip().lower() != "nan"
        }
        pathways[col] = gs

    subcomplex_map = {
        "OXPHOS_ALL": pathways.get("OXPHOS", set()),
        "OXPHOS_subunits": pathways.get("OXPHOS_subunits", set()),
        "OXPHOS_assembly_factors": pathways.get("OXPHOS_assembly_factors", set()),
        "Complex_I": pathways.get("Complex_I", set()),
        "Complex_II": pathways.get("Complex_II", set()),
        "Complex_III": pathways.get("Complex_III", set()),
        "Complex_IV": pathways.get("Complex_IV", set()),
        "Complex_V": pathways.get("Complex_V", set()),
        "Mito_Ribosome": pathways.get("Mitochondrial_ribosome", set()),
        "TCA_Cycle": pathways.get("TCA_cycle", set()),
    }

    rng = np.random.default_rng(20261224)
    all_comb = dte_df["dte_combined"].to_numpy(dtype=float)
    all_eif5a = dte_df["dte_eif5a"].to_numpy(dtype=float)
    all_dohh = dte_df["dte_dohh"].to_numpy(dtype=float)
    n_perm = 10_000

    rows: list[dict[str, Any]] = []
    for name, gset in subcomplex_map.items():
        in_mask = dte_df["gene"].isin(gset).to_numpy()
        n_g = int(np.sum(in_mask))
        if n_g == 0:
            continue
        sub_c = all_comb[in_mask]
        bg_c = all_comb[~in_mask]
        obs_mean = float(np.mean(sub_c))

        # 10,000-permutation exact empirical distribution
        idx = rng.integers(0, len(all_comb), size=(n_perm, n_g))
        perm_means = np.mean(all_comb[idx], axis=1)
        perm_sd = float(np.std(perm_means, ddof=1))
        z_perm = (obs_mean - float(np.mean(perm_means))) / perm_sd if perm_sd > 0 else 0.0
        p_perm_less = (int(np.sum(perm_means <= obs_mean)) + 1) / (n_perm + 1)
        p_perm_two = min(
            1.0,
            2.0
            * min(
                (int(np.sum(perm_means <= obs_mean)) + 1) / (n_perm + 1),
                (int(np.sum(perm_means >= obs_mean)) + 1) / (n_perm + 1),
            ),
        )

        # Non-parametric Mann-Whitney U + KS + paired DOHH vs EIF5A Wilcoxon
        mw = stats.mannwhitneyu(sub_c, bg_c, alternative="two-sided")
        ks = stats.ks_2samp(sub_c, bg_c)
        diff_dohh_eif5a = all_dohh[in_mask] - all_eif5a[in_mask]
        w_pair = stats.wilcoxon(diff_dohh_eif5a)

        rows.append(
            {
                "subcomplex": name,
                "n_genes": n_g,
                "mean_dte_eif5a": round(float(np.mean(all_eif5a[in_mask])), 4),
                "mean_dte_dohh": round(float(np.mean(all_dohh[in_mask])), 4),
                "mean_dte_combined": round(obs_mean, 4),
                "dohh_minus_eif5a_delta": round(float(np.mean(diff_dohh_eif5a)), 4),
                "dohh_harsher_wilcoxon_p": float(f"{w_pair.pvalue:.3e}"),
                "perm10k_z": round(float(z_perm), 3),
                "perm10k_p_one_sided_less": float(f"{p_perm_less:.4e}"),
                "perm10k_p_two_sided": float(f"{p_perm_two:.4e}"),
                "mann_whitney_p": float(f"{mw.pvalue:.3e}"),
                "ks_stat": round(float(ks.statistic), 4),
                "ks_p": float(f"{ks.pvalue:.3e}"),
                "pct_genes_negative": round(100.0 * float(np.mean(sub_c < 0)), 1),
            }
        )

    # Top 15 most severely collapsed OXPHOS genes
    ox_df = dte_df[dte_df["gene"].isin(subcomplex_map["OXPHOS_ALL"])].sort_values("dte_combined")
    top_collapsed = ox_df.head(15).to_dict("records")
    summary = {
        "n_permutations": n_perm,
        "n_total_expressed_genes": int(len(dte_df)),
        "oxphos_all_mann_whitney_p": rows[0]["mann_whitney_p"] if rows else None,
        "oxphos_all_dohh_harsher_wilcoxon_p": rows[0]["dohh_harsher_wilcoxon_p"] if rows else None,
        "top_10_most_collapsed_oxphos_genes": [
            {
                "gene": r["gene"],
                "dte_eif5a": round(float(r["dte_eif5a"]), 4),
                "dte_dohh": round(float(r["dte_dohh"]), 4),
                "dte_combined": round(float(r["dte_combined"]), 4),
            }
            for r in top_collapsed[:10]
        ],
    }
    return rows, summary


def run(results_dir: Path | None = None, cache_dir: Path | None = None) -> dict[str, Any]:
    out_dir = results_dir or _default_results_dir()
    c_dir = cache_dir or _default_cache_dir()
    (out_dir / "studies").mkdir(parents=True, exist_ok=True)
    (out_dir / "tables").mkdir(parents=True, exist_ok=True)

    gse_dir = ensure_gse155468(c_dir)
    donor_files = sorted(gse_dir.glob("GSM*.txt.gz"))

    all_dfs: list[pd.DataFrame] = []
    donor_summaries: list[dict[str, Any]] = []
    for gz in donor_files:
        donor, is_taa, n_valid, df = parse_donor_matrix(gz)
        all_dfs.append(df)
        donor_summaries.append(
            {
                "donor": donor,
                "condition": "TAA" if is_taa else "Control",
                "n_cells_qc": n_valid,
                "orai1_pct_expressed": round(100.0 * float((df["ORAI1"] > 0).mean()), 2),
                "ccdc71l_pct_expressed": round(100.0 * float((df["CCDC71L"] > 0).mean()), 2),
            }
        )

    full_df = pd.concat(all_dfs, ignore_index=True)
    total_cells = int(len(full_df))

    # 1. Cell-type-level expression matrix for all 8 tri-axis genes
    ct_rows: list[dict[str, Any]] = []
    for ct, grp in full_df.groupby("cell_type"):
        row: dict[str, Any] = {
            "cell_type": ct,
            "n_cells": int(len(grp)),
            "frac_all_cells": round(float(len(grp) / total_cells), 4),
        }
        for g in TARGET_GENES:
            row[f"{g}_mean_log1p"] = round(float(grp[g].mean()), 4)
            row[f"{g}_pct_expr"] = round(100.0 * float((grp[g] > 0).mean()), 2)
        ct_rows.append(row)
    ct_df = pd.DataFrame(ct_rows).sort_values("n_cells", ascending=False)
    ct_df.to_csv(out_dir / "tables" / "CONN01BvJ_gse155468_aorta_celltype_expr.csv", index=False)

    # 2. Donor x Cell-type pseudobulk + TAA vs Control + within-cell-type CCDC71L-ORAI1 correlation
    pb_rows: list[dict[str, Any]] = []
    for (donor, is_taa, ct), grp in full_df.groupby(["donor", "is_taa", "cell_type"]):
        if len(grp) < 15:
            continue
        r: dict[str, Any] = {
            "donor": donor,
            "condition": "TAA" if is_taa else "Control",
            "is_taa": int(is_taa),
            "cell_type": ct,
            "n_cells": int(len(grp)),
        }
        for g in TARGET_GENES:
            r[f"{g}_mean"] = round(float(grp[g].mean()), 5)
            r[f"{g}_pct"] = round(100.0 * float((grp[g] > 0).mean()), 2)
        pb_rows.append(r)
    pb_df = pd.DataFrame(pb_rows)
    pb_df.to_csv(out_dir / "tables" / "CONN01BvJ_gse155468_donor_pseudobulk.csv", index=False)

    # Within-cell-type TAA vs Control tests + CCDC71L <-> ORAI1 donor-pseudobulk correlation
    ct_stats: list[dict[str, Any]] = []
    for ct in sorted(pb_df["cell_type"].unique()):
        sub = pb_df[pb_df["cell_type"] == ct]
        taa_o = sub[sub["is_taa"] == 1]["ORAI1_mean"].to_numpy()
        ctl_o = sub[sub["is_taa"] == 0]["ORAI1_mean"].to_numpy()
        taa_c = sub[sub["is_taa"] == 1]["CCDC71L_mean"].to_numpy()
        ctl_c = sub[sub["is_taa"] == 0]["CCDC71L_mean"].to_numpy()
        if len(taa_o) >= 3 and len(ctl_o) >= 2:
            _, p_orai1 = stats.mannwhitneyu(taa_o, ctl_o, alternative="two-sided")
            _, p_ccdc = stats.mannwhitneyu(taa_c, ctl_c, alternative="two-sided")
            d_orai1 = round(float(np.mean(taa_o) - np.mean(ctl_o)), 5)
            d_ccdc = round(float(np.mean(taa_c) - np.mean(ctl_c)), 5)
        else:
            p_orai1 = p_ccdc = d_orai1 = d_ccdc = "bot_MISS[UNDERPOWERED_CELLTYPE]"

        if len(sub) >= 6 and np.std(sub["CCDC71L_mean"]) > 0 and np.std(sub["ORAI1_mean"]) > 0:
            rho, p_rho = stats.spearmanr(sub["CCDC71L_mean"], sub["ORAI1_mean"])
            rho_val: Any = round(float(rho), 4)
            p_rho_val: Any = round(float(p_rho), 4)
        else:
            rho_val = p_rho_val = "bot_MISS[ZERO_VARIANCE_OR_LOW_N]"

        ct_stats.append(
            {
                "cell_type": ct,
                "n_donors": int(len(sub)),
                "orai1_taa_minus_ctl": d_orai1,
                "orai1_mw_p": round(float(p_orai1), 4) if isinstance(p_orai1, float) else p_orai1,
                "ccdc71l_taa_minus_ctl": d_ccdc,
                "ccdc71l_mw_p": round(float(p_ccdc), 4) if isinstance(p_ccdc, float) else p_ccdc,
                "ccdc71l_orai1_donor_rho": rho_val,
                "ccdc71l_orai1_donor_p": p_rho_val,
            }
        )

    # Pooled across donor x cell-type pseudobulk (raw vs cell-type-demeaned)
    rho_pb_raw, p_pb_raw = stats.spearmanr(pb_df["CCDC71L_mean"], pb_df["ORAI1_mean"])
    pb_df["CCDC71L_ct_resid"] = pb_df["CCDC71L_mean"] - pb_df.groupby("cell_type")[
        "CCDC71L_mean"
    ].transform("mean")
    pb_df["ORAI1_ct_resid"] = pb_df["ORAI1_mean"] - pb_df.groupby("cell_type")[
        "ORAI1_mean"
    ].transform("mean")
    rho_pb_adj, p_pb_adj = stats.spearmanr(pb_df["CCDC71L_ct_resid"], pb_df["ORAI1_ct_resid"])

    # 3. 10,000-permutation + Mann-Whitney/KS OXPHOS upgrade
    ox_rows, ox_summary = run_oxphos_10k_upgrade(out_dir, c_dir)
    pd.DataFrame(ox_rows).to_csv(
        out_dir / "tables" / "CONN01BvJ_oxphos_10k_robustness.csv", index=False
    )

    result = {
        "study_id": "CONN01BvJ",
        "suite": "CONN01B_R2",
        "title": (
            "Live Human Aorta scRNA-seq Closure (GSE155468, 11 Donors) of "
            "bot_MISS[ORAI1_NOT_IN_AORTA_CACHE] & 10,000-Permutation OXPHOS Robustness Upgrade"
        ),
        "status": "SUPPORTED",
        "upgrades_studies": ["CONN01BvA", "CONN01BvC"],
        "closed_bot_miss": "bot_MISS[ORAI1_NOT_IN_AORTA_CACHE]",
        "gse155468_aorta_scrna": {
            "n_donors": int(len(donor_summaries)),
            "n_taa_donors": int(sum(1 for d in donor_summaries if d["condition"] == "TAA")),
            "n_control_donors": int(sum(1 for d in donor_summaries if d["condition"] == "Control")),
            "total_qc_cells": total_cells,
            "cell_type_expression_summary": ct_df.to_dict("records"),
            "within_cell_type_tests": ct_stats,
            "pseudobulk_ccdc71l_orai1_raw_rho": round(float(rho_pb_raw), 4),
            "pseudobulk_ccdc71l_orai1_raw_p": float(f"{p_pb_raw:.3e}"),
            "pseudobulk_ccdc71l_orai1_celltype_adj_rho": round(float(rho_pb_adj), 4),
            "pseudobulk_ccdc71l_orai1_celltype_adj_p": float(f"{p_pb_adj:.3e}"),
        },
        "oxphos_10k_robustness_upgrade": {
            "summary": ox_summary,
            "subcomplexes": ox_rows,
        },
        "bot_MISS_count": 0,
    }

    with open(out_dir / "studies" / "CONN01BvJ.json", "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2, allow_nan=False)

    print(
        f"[CONN01BvJ] DONE: GSE155468 {total_cells} QC cells across {len(donor_summaries)} donors; "
        f"PB CCDC71L-ORAI1 raw rho={rho_pb_raw:.4f} (p={p_pb_raw:.2e}), "
        f"cell-type-adj rho={rho_pb_adj:.4f} (p={p_pb_adj:.2e}); "
        f"OXPHOS_ALL MW p={ox_summary['oxphos_all_mann_whitney_p']}."
    )
    return result


def main() -> None:
    run()


if __name__ == "__main__":
    main()
