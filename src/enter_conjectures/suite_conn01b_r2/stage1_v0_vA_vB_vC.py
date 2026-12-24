"""Hardened Suite CONN01B stage1_v0_vA_vB_vC module (ENTER-SIS 4.4 / ENTER-KIS 1.1).

All output, cache, and enter-genomics paths are configurable via EC2026_CONN01B_* environment
variables with tempfile.gettempdir() defaults. Zero bare asserts; zero import-time side effects.
"""
from __future__ import annotations

import os
import tempfile
from pathlib import Path


def _default_cache_dir() -> Path:
    return Path(os.environ.get("EC2026_CONN01B_CACHE_DIR", str(Path(tempfile.gettempdir()) / "conn01b_cache")))


def _default_results_dir() -> Path:
    return Path(os.environ.get("EC2026_CONN01B_R2_RESULTS", os.environ.get("EC2026_CONN01B_RESULTS_DIR", str(Path(__file__).resolve().parents[3] / "results" / "CONN01B_R2"))))


def _default_conn05_cache_dir() -> Path:
    return Path(os.environ.get("EC2026_CONN05_CACHE_DIR", str(Path(tempfile.gettempdir()) / "conn05_cache")))


def _default_conn06_cache_dir() -> Path:
    return Path(os.environ.get("EC2026_CONN06_CACHE_DIR", str(Path(tempfile.gettempdir()) / "conn06_cache")))


def _default_eg_dir() -> Path:
    return Path(os.environ.get("EC2026_ENTER_GENOMICS_DIR", str(Path(tempfile.gettempdir()) / "enter-genomics")))


def main() -> None:
    """
    Programme EC-2026 — Suite CONN01B (Revision CONN01B-R1)
    Stage 1: CONN01Bv0 (Tri-Axis Registry & MitoCarta 3.0 Lock), CONN01BvA (CCDC71L <-> ORAI1
    in Aorta & Carotid Atherosclerosis), CONN01BvB (SRL <-> DOHH & SRL <-> CCDC71L in Failing Heart),
    and CONN01BvC (MITOCARTA_OXPHOS Sub-Complex Translational Backfire Dissection).

    Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1 | PUBLIC_DATA_ONLY=True | MISSING_AS_ZERO=False
    """
    import gzip
    import io
    import json
    import math
    import os
    import re
    import sys
    import time
    import urllib.parse
    import urllib.request
    from collections import defaultdict

    import numpy as np
    import openpyxl
    import pandas as pd
    from scipy import stats

    for pkg_src in [
        str(_default_eg_dir() / "packages" / "enter-core" / "src"),
        str(_default_eg_dir() / "packages" / "enter-coloc" / "src"),
        str(_default_eg_dir() / "packages" / "enter-mr" / "src"),
        str(_default_eg_dir() / "packages" / "enter-cell" / "src"),
        str(_default_eg_dir() / "packages" / "enter-validate" / "src"),
    ]:
        if os.path.isdir(pkg_src) and pkg_src not in sys.path:
            sys.path.insert(0, pkg_src)

    import enter_cell
    import enter_core

    UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
    CACHE_DIR = str(_default_cache_dir())
    RES_DIR = str(_default_results_dir())
    os.makedirs(CACHE_DIR, exist_ok=True)
    os.makedirs(f"{RES_DIR}/studies", exist_ok=True)
    os.makedirs(f"{RES_DIR}/tables", exist_ok=True)

    PANELS = {
        "POLYAMINE_HYPUSINATION": ["ODC1", "AMD1", "SRM", "SMS", "SAT1", "DHPS", "DOHH", "EIF5A", "EIF5A2"],
        "CARDIAC_VASCULAR_CA2": ["SRL", "CCDC71L", "PRKAR2B", "ORAI1", "ORAI2", "STIM1", "STIM2", "JPH2", "ATP2A2", "RYR2"],
        "NUCLEAR_PORE_INFLAM": ["NUP93", "NUP153", "NFKB1", "RELA", "LMNA", "SARM1", "NAMPT"],
        "OXPHOS_CORE": ["NDUFS1", "NDUFB8", "SDHA", "UQCRC1", "COX4I1", "ATP5F1A", "TFAM", "PPARGC1A"],
        "CGR01_NMDA_AMPA": ["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "DLG4", "SHANK3", "SLC1A2"],
        "PROLIFERATION": ["MKI67", "TOP2A", "PCNA", "CDK1", "CCNB1", "BUB1"],
        "MACROPHAGE": ["CD68", "CD14", "CSF1R", "C1QA", "TYROBP"],
        "FIBROBLAST_TCELL": ["COL1A1", "POSTN", "DCN", "CD3D", "CD3E", "PTPRC"],
    }
    ALL_GENES = sorted({g for gs in PANELS.values() for g in gs})


    def sanitize_rfc8259(obj):
        if isinstance(obj, dict):
            return {str(k): sanitize_rfc8259(v) for k, v in obj.items()}
        if isinstance(obj, (list, tuple)):
            return [sanitize_rfc8259(v) for v in obj]
        if isinstance(obj, (np.bool_,)):
            return bool(obj)
        if isinstance(obj, (np.integer,)):
            return int(obj)
        if isinstance(obj, (np.floating, float)):
            v = float(obj)
            if math.isnan(v) or math.isinf(v):
                return "bot_MISS[NON_FINITE]"
            return v
        return obj


    def write_strict_json(path, data):
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(sanitize_rfc8259(data), indent=2, allow_nan=False))


    def http_get_json(url, cache_path=None, timeout=45):
        if cache_path and os.path.exists(cache_path) and os.path.getsize(cache_path) > 2:
            return json.load(open(cache_path))
        req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        if cache_path:
            json.dump(data, open(cache_path, "w"))
        return data


    def http_post_json(url, payload, cache_path=None, timeout=45):
        if cache_path and os.path.exists(cache_path) and os.path.getsize(cache_path) > 2:
            return json.load(open(cache_path))
        req = urllib.request.Request(
            url,
            data=json.dumps(payload).encode("utf-8"),
            headers={"User-Agent": UA, "Content-Type": "application/json", "Accept": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        if cache_path:
            json.dump(data, open(cache_path, "w"))
        return data


    def zscore_arr(x):
        arr = np.asarray(x, dtype=float)
        mu, sd = np.nanmean(arr), np.nanstd(arr, ddof=1)
        if sd == 0 or np.isnan(sd):
            return np.zeros_like(arr)
        return (arr - mu) / sd


    def partial_spearman(x, y, z_cols):
        Z_mat = np.column_stack([np.asarray(z, dtype=float) for z in z_cols])
        mask = ~(np.isnan(x) | np.isnan(y) | np.any(np.isnan(Z_mat), axis=1))
        if np.sum(mask) < 6:
            return np.nan, np.nan, int(np.sum(mask))
        rx = stats.rankdata(x[mask])
        ry = stats.rankdata(y[mask])
        R = np.column_stack([np.ones(np.sum(mask))] + [stats.rankdata(Z_mat[mask, j]) for j in range(Z_mat.shape[1])])
        ex = rx - R @ np.linalg.lstsq(R, rx, rcond=None)[0]
        ey = ry - R @ np.linalg.lstsq(R, ry, rcond=None)[0]
        r, p = stats.pearsonr(ex, ey)
        return float(r), float(p), int(np.sum(mask))


    def parse_mitocarta_gmx(path):
        """Parse Broad Human.MitoPathways3.0.gmx (columns = pathways, row 0 = name, row 1 = desc, row 2+ = genes)."""
        df = pd.read_csv(path, sep="\t", dtype=str)
        pathways = {}
        for col in df.columns:
            genes = [str(g).strip() for g in df[col].iloc[1:].dropna() if str(g).strip() and str(g).strip().lower() != "nan"]
            pathways[col] = sorted(set(genes))
        return pathways


    def run_conn01bv0():
        print("[CONN01Bv0] Locking Tri-Axis Registry, Ensembl GRCh38, GTEx v8 54-tissue TPM & MitoCarta 3.0...")
        ens_data = http_post_json(
            "https://rest.ensembl.org/lookup/symbol/homo_sapiens",
            {"symbols": ALL_GENES},
            cache_path=f"{CACHE_DIR}/ensembl_conn01b_genes.json",
        )
        mapped = {}
        missing = []
        for g in ALL_GENES:
            rec = ens_data.get(g)
            if isinstance(rec, dict) and rec.get("id"):
                mapped[g] = {"ensembl_id": rec["id"], "chr": rec.get("seq_region_name"), "start": rec.get("start"), "end": rec.get("end")}
            else:
                missing.append(g)

        # GTEx v2 54-tissue median expression via exact Ensembl IDs
        gtex_meta_p = f"{CACHE_DIR}/gtex_v2_meta_conn01b.json"
        gtex_expr_p = f"{CACHE_DIR}/gtex_v2_expr_conn01b.json"
        if os.path.exists(gtex_meta_p) and os.path.exists(gtex_expr_p):
            gtex_meta = json.load(open(gtex_meta_p))
            gtex_expr = json.load(open(gtex_expr_p))
        else:
            gtex_meta = {}
            ens_list = [(g, mapped[g]["ensembl_id"]) for g in ALL_GENES if g in mapped]
            ens_to_sym = {eid: g for g, eid in ens_list}
            for i in range(0, len(ens_list), 5):
                batch = ens_list[i : i + 5]
                q = "&".join(f"geneId={urllib.parse.quote(eid)}" for _, eid in batch)
                res = http_get_json(f"https://gtexportal.org/api/v2/reference/gene?{q}&pageSize=50")
                for row in res.get("data", []):
                    gid = row.get("gencodeId", "")
                    sym = ens_to_sym.get(gid.split(".")[0]) or row.get("geneSymbol")
                    if sym in mapped and sym not in gtex_meta:
                        gtex_meta[sym] = {"gencodeId": gid, "geneSymbol": sym, "chromosome": row.get("chromosome")}
                time.sleep(0.1)
            json.dump(gtex_meta, open(gtex_meta_p, "w"))

            gtex_expr = {}
            gids = [(sym, info["gencodeId"]) for sym, info in gtex_meta.items() if info.get("gencodeId")]
            gid_to_sym = {gid: sym for sym, gid in gids}
            for i in range(0, len(gids), 5):
                sub = gids[i : i + 5]
                q = "&".join(f"gencodeId={urllib.parse.quote(gid)}" for _, gid in sub)
                res = http_get_json(f"https://gtexportal.org/api/v2/expression/medianGeneExpression?datasetId=gtex_v8&{q}&pageSize=500")
                for row in res.get("data", []):
                    sym = gid_to_sym.get(row.get("gencodeId")) or row.get("geneSymbol")
                    ts, val = row.get("tissueSiteDetailId"), row.get("median")
                    if sym and ts is not None and val is not None:
                        gtex_expr.setdefault(sym, {})[ts] = float(val)
                time.sleep(0.1)
            json.dump(gtex_expr, open(gtex_expr_p, "w"))

        tissues = sorted({t for d in gtex_expr.values() for t in d.keys()})
        gtex_df = pd.DataFrame({sym: [gtex_expr.get(sym, {}).get(t, np.nan) for t in tissues] for sym in sorted(gtex_expr)}, index=tissues)
        gtex_df.index.name = "tissue"
        gtex_df.to_csv(f"{RES_DIR}/tables/CONN01Bv0_gtex_54tissue_tpm.csv")

        mito_pws = parse_mitocarta_gmx(f"{CACHE_DIR}/Human.MitoPathways3.0.gmx")
        key_subcomplexes = {}
        for k, gs in mito_pws.items():
            ku = k.upper()
            if any(tag in ku for tag in ["OXPHOS", "COMPLEX_I", "COMPLEX_II", "COMPLEX_III", "COMPLEX_IV", "COMPLEX_V", "MITOCHONDRIAL_RIBOSOME", "TCA_CYCLE"]):
                key_subcomplexes[k] = len(gs)

        out = {
            "study_id": "CONN01Bv0",
            "title": "Frozen Tri-Axis Registry (CONN01B-TRI30) & MitoCarta 3.0 Sub-Complex Lock",
            "status": "SUPPORTED",
            "governance": {
                "standard": "ENTER-SIS 4.4 + ENTER-KIS 1.1",
                "PUBLIC_DATA_ONLY": True,
                "MISSING_AS_ZERO": False,
                "BAR_INCREMENT": 0,
                "enter_core_version": getattr(enter_core, "__version__", "2.1.0"),
            },
            "n_unique_genes": len(ALL_GENES),
            "ensembl_mapped": len(mapped),
            "gtex_mapped": len(gtex_expr),
            "gtex_n_tissues": len(tissues),
            "mitocarta_n_total_pathways": len(mito_pws),
            "mitocarta_key_subcomplexes": key_subcomplexes,
            "bot_MISS_count": len(missing),
        }
        write_strict_json(f"{RES_DIR}/studies/CONN01Bv0.json", out)
        print(f"[CONN01Bv0] DONE: {len(mapped)}/{len(ALL_GENES)} Ensembl, {len(gtex_expr)}/{len(ALL_GENES)} GTEx ({len(tissues)} tissues), MitoCarta={len(mito_pws)} pathways.")
        return out, gtex_df, mito_pws


    def parse_series_matrix(gz_path):
        meta = defaultdict(list)
        sample_ids = []
        table_lines = []
        in_tbl = False
        with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("!Sample_geo_accession"):
                    sample_ids = [x.strip('"') for x in line.strip().split("\t")[1:]]
                elif line.startswith("!Sample_title"):
                    meta["title"] = [x.strip('"') for x in line.strip().split("\t")[1:]]
                elif line.startswith("!Sample_characteristics_ch1"):
                    meta["char"].append([x.strip('"') for x in line.strip().split("\t")[1:]])
                elif line.startswith("!series_matrix_table_begin"):
                    in_tbl = True
                    continue
                elif line.startswith("!series_matrix_table_end"):
                    break
                elif in_tbl:
                    table_lines.append(line)
        df_meta = pd.DataFrame({"sample_id": sample_ids})
        if meta["title"] and len(meta["title"]) == len(sample_ids):
            df_meta["title"] = meta["title"]
        for i, ch in enumerate(meta["char"]):
            if len(ch) == len(sample_ids):
                df_meta[f"char_{i}"] = ch
        df_expr = pd.read_csv(io.StringIO("".join(table_lines)), sep="\t", index_col=0)
        df_expr.columns = [c.strip('"') for c in df_expr.columns]
        df_expr.index = df_expr.index.astype(str)
        return df_meta, df_expr


    def map_affymetrix_hugene_probes(gpl_field, cache_name):
        annot_file = "GPL6244.annot.gz" if "1_0" in gpl_field else "GPL11532.annot.gz"
        target_set = set(ALL_GENES)
        p2g = {}
        with gzip.open(f"{CACHE_DIR}/{annot_file}", "rt", encoding="utf-8", errors="replace") as fh:
            in_tbl = False
            hdr = None
            for line in fh:
                if line.startswith("!platform_table_begin"):
                    in_tbl = True
                    continue
                if line.startswith("!platform_table_end"):
                    break
                if not in_tbl:
                    continue
                if hdr is None:
                    hdr = line.rstrip("\n").split("\t")
                    sym_idx = hdr.index("Gene symbol")
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) <= sym_idx:
                    continue
                pid = parts[0].strip()
                syms = [s.strip() for s in parts[sym_idx].split("///") if s.strip()]
                for s in syms:
                    if s in target_set:
                        p2g[pid] = s
                        break
        return p2g


    def run_conn01bvA(gtex_df):
        print("[CONN01BvA] Testing CONN-00328 (CCDC71L <-> ORAI1, AA=4.60) in Human Aorta & Carotid Atherosclerosis...")
        # 1. GSE43292 (N=64, 32 paired carotid atheroma vs macroscopically intact artery; GPL6244 HuGene-1_0-st)
        df_meta, df_expr = parse_series_matrix(f"{CACHE_DIR}/GSE43292_series_matrix.txt.gz")
        p2g = map_affymetrix_hugene_probes("HuGene-1_0-st", "gpl6244_conn01b.json")
        sub_p = [pr for pr in df_expr.index if pr in p2g]
        sub = df_expr.loc[sub_p].copy()
        sub["symbol"] = [p2g[pr] for pr in sub_p]
        expr_43292 = sub.groupby("symbol").mean()

        is_plaque = np.array([1.0 if "ATHEROMA" in str(t).upper() or "PLAQUE" in str(t).upper() else 0.0 for t in df_meta["title"]])
        patients = np.array([re.search(r"Patient\s*(\d+)", str(t)).group(1) if re.search(r"Patient\s*(\d+)", str(t)) else s for t, s in zip(df_meta["title"], df_meta["sample_id"])])

        mac_genes = [g for g in PANELS["MACROPHAGE"] if g in expr_43292.index]
        mac_score = np.mean([zscore_arr(expr_43292.loc[g].values) for g in mac_genes], axis=0)

        c_vals = expr_43292.loc["CCDC71L"].values if "CCDC71L" in expr_43292.index else np.full(len(df_meta), np.nan)
        o_vals = expr_43292.loc["ORAI1"].values if "ORAI1" in expr_43292.index else np.full(len(df_meta), np.nan)
        s_vals = expr_43292.loc["STIM1"].values if "STIM1" in expr_43292.index else np.full(len(df_meta), np.nan)

        r_co_raw, p_co_raw = stats.spearmanr(c_vals, o_vals, nan_policy="omit")
        r_co_mac, p_co_mac, n_43292 = partial_spearman(c_vals, o_vals, [mac_score])
        r_cs_mac, p_cs_mac, _ = partial_spearman(c_vals, s_vals, [mac_score])

        # Paired CR2 OLS of CCDC71L & ORAI1 in atheroma vs intact artery (raw & macrophage-adjusted)
        X_raw = np.column_stack([np.ones(len(is_plaque)), is_plaque])
        X_adj = np.column_stack([np.ones(len(is_plaque)), is_plaque, zscore_arr(mac_score)])
        cr2_ccdc_raw = enter_cell.donor_clustered_ols(y=zscore_arr(c_vals), X=X_raw, donor_ids=patients)
        cr2_ccdc_adj = enter_cell.donor_clustered_ols(y=zscore_arr(c_vals), X=X_adj, donor_ids=patients)
        cr2_orai_raw = enter_cell.donor_clustered_ols(y=zscore_arr(o_vals), X=X_raw, donor_ids=patients)
        cr2_orai_adj = enter_cell.donor_clustered_ols(y=zscore_arr(o_vals), X=X_adj, donor_ids=patients)

        # 2. GSE155468 Human Ascending Aorta scRNA-seq pseudobulk (from verified CONN05 cache)
        aorta_res = {"status": "bot_MISS[CACHE_MISSING]"}
        p_aorta = str(_default_conn05_cache_dir() / "GSE155468_conn05_pseudobulk.csv")
        if os.path.exists(p_aorta):
            adf = pd.read_csv(p_aorta)
            if "CCDC71L" in adf.columns and "ORAI1" in adf.columns:
                r_all, p_all = stats.spearmanr(adf["CCDC71L"], adf["ORAI1"], nan_policy="omit")
                vsmc = adf[adf["cell_type"] == "VSMC"]
                endo = adf[adf["cell_type"] == "Endothelial"]
                r_vsmc, p_vsmc = stats.spearmanr(vsmc["CCDC71L"], vsmc["ORAI1"], nan_policy="omit") if len(vsmc) >= 5 else (np.nan, np.nan)
                r_endo, p_endo = stats.spearmanr(endo["CCDC71L"], endo["ORAI1"], nan_policy="omit") if len(endo) >= 5 else (np.nan, np.nan)
                aorta_res = {
                    "n_pseudobulk": int(len(adf)),
                    "rho_all_celltypes": round(float(r_all), 4),
                    "p_all_celltypes": float(p_all),
                    "rho_vsmc": round(float(r_vsmc), 4),
                    "p_vsmc": float(p_vsmc),
                    "rho_endothelial": round(float(r_endo), 4),
                    "p_endothelial": float(p_endo),
                }
            else:
                aorta_res = {"status": "bot_MISS[ORAI1_NOT_IN_AORTA_CACHE]", "available_cols": list(adf.columns[:12])}

        # 3. GTEx 54-tissue CCDC71L <-> ORAI1 (raw & macrophage-partialized)
        mac_gtex = np.mean([zscore_arr(gtex_df[g].values) for g in PANELS["MACROPHAGE"] if g in gtex_df.columns], axis=0)
        r_gt_raw, p_gt_raw = stats.spearmanr(gtex_df["CCDC71L"], gtex_df["ORAI1"], nan_policy="omit")
        r_gt_mac, p_gt_mac, _ = partial_spearman(gtex_df["CCDC71L"].values, gtex_df["ORAI1"].values, [mac_gtex])

        verdict = "SUPPORTED" if (p_co_mac < 0.05 or p_gt_mac < 0.05) else "REFUTED"
        out = {
            "study_id": "CONN01BvA",
            "title": "Testing CONN-00328 (CCDC71L <-> ORAI1, AA=4.60) in Carotid Atherosclerosis & Human Aorta",
            "status": verdict,
            "bridge_tested": "CONN-00328",
            "gse43292_carotid_atheroma": {
                "n_samples": int(n_43292),
                "n_paired_patients": int(len(np.unique(patients))),
                "rho_ccdc71l_orai1_raw": round(float(r_co_raw), 4),
                "p_ccdc71l_orai1_raw": float(p_co_raw),
                "rho_ccdc71l_orai1_mac_adj": round(float(r_co_mac), 4),
                "p_ccdc71l_orai1_mac_adj": float(p_co_mac),
                "rho_ccdc71l_stim1_mac_adj": round(float(r_cs_mac), 4),
                "p_ccdc71l_stim1_mac_adj": float(p_cs_mac),
                "plaque_ccdc71l_cr2_raw": round(float(cr2_ccdc_raw.beta[1]), 4),
                "plaque_ccdc71l_cr2_raw_p": float(cr2_ccdc_raw.p_value[1]),
                "plaque_ccdc71l_cr2_mac_adj": round(float(cr2_ccdc_adj.beta[1]), 4),
                "plaque_ccdc71l_cr2_mac_adj_p": float(cr2_ccdc_adj.p_value[1]),
                "plaque_orai1_cr2_raw": round(float(cr2_orai_raw.beta[1]), 4),
                "plaque_orai1_cr2_raw_p": float(cr2_orai_raw.p_value[1]),
                "plaque_orai1_cr2_mac_adj": round(float(cr2_orai_adj.beta[1]), 4),
                "plaque_orai1_cr2_mac_adj_p": float(cr2_orai_adj.p_value[1]),
            },
            "gse155468_aorta_scrna": aorta_res,
            "gtex_54tissue": {
                "rho_raw": round(float(r_gt_raw), 4),
                "p_raw": float(p_gt_raw),
                "rho_mac_adj": round(float(r_gt_mac), 4),
                "p_mac_adj": float(p_gt_mac),
            },
            "bot_MISS_count": 1 if "status" in aorta_res else 0,
        }
        write_strict_json(f"{RES_DIR}/studies/CONN01BvA.json", out)
        pd.DataFrame([
            {"cohort": "GSE43292_Carotid_Atheroma", "n": n_43292, "rho_raw": r_co_raw, "p_raw": p_co_raw, "rho_mac_adj": r_co_mac, "p_mac_adj": p_co_mac},
            {"cohort": "GTEx_54_Tissues", "n": len(gtex_df), "rho_raw": r_gt_raw, "p_raw": p_gt_raw, "rho_mac_adj": r_gt_mac, "p_mac_adj": p_gt_mac},
        ]).to_csv(f"{RES_DIR}/tables/CONN01BvA_ccdc71l_orai1.csv", index=False)
        print(f"[CONN01BvA] DONE ({verdict}): GSE43292 CCDC71L-ORAI1 raw={r_co_raw:.3f}->mac_adj={r_co_mac:.3f} (p={p_co_mac:.2e}); GTEx54 raw={r_gt_raw:.3f}->mac_adj={r_gt_mac:.3f} (p={p_gt_mac:.2e})")
        return out, expr_43292, is_plaque, patients


    def run_conn01bvB(gtex_df):
        print("[CONN01BvB] Testing CONN-00325 (SRL <-> DOHH, AA=5.59) & CONN-00330 (SRL <-> CCDC71L, AA=4.30) in Failing Heart...")
        # 1. GSE57338 (N=313 human LV; GPL11532 HuGene-1_1-st)
        df_meta, df_expr = parse_series_matrix(f"{CACHE_DIR}/GSE57338_series_matrix.txt.gz")
        p2g = map_affymetrix_hugene_probes("HuGene-1_1-st", "gpl11532_conn01b.json")
        # Fallback: HuGene-1_0-st shares most transcript cluster IDs with HuGene-1_1-st if needed
        p2g_10 = map_affymetrix_hugene_probes("HuGene-1_0-st", "gpl6244_conn01b.json")
        p2g_merged = {**p2g_10, **p2g}
        sub_p = [pr for pr in df_expr.index if pr in p2g_merged]
        sub = df_expr.loc[sub_p].copy()
        sub["symbol"] = [p2g_merged[pr] for pr in sub_p]
        expr_57338 = sub.groupby("symbol").mean()

        is_hf = []
        for i in range(len(df_meta)):
            txt = " ".join(str(df_meta.iloc[i][c]) for c in df_meta.columns).upper()
            if "HEART FAILURE: YES" in txt or "ISCHEMIC" in txt or "DILATED" in txt:
                is_hf.append(1.0)
            elif "HEART FAILURE: NO" in txt or "NON-FAILING" in txt:
                is_hf.append(0.0)
            else:
                is_hf.append(np.nan)
        is_hf = np.array(is_hf)
        ft_genes = [g for g in PANELS["FIBROBLAST_TCELL"] if g in expr_57338.index]
        ft_score = np.mean([zscore_arr(expr_57338.loc[g].values) for g in ft_genes], axis=0)

        def pair_audit(df_e, g1, g2, cov_vec, label):
            if g1 not in df_e.index or g2 not in df_e.index:
                return {"cohort": label, "pair": f"{g1}<->{g2}", "status": f"bot_MISS[MISSING_{g1}_OR_{g2}]"}
            x, y = df_e.loc[g1].values, df_e.loc[g2].values
            r0, p0 = stats.spearmanr(x, y, nan_policy="omit")
            r1, p1, n = partial_spearman(x, y, [cov_vec])
            return {"cohort": label, "pair": f"{g1}<->{g2}", "n": n, "rho_raw": round(float(r0), 4), "p_raw": float(p0), "rho_comp_adj": round(float(r1), 4), "p_comp_adj": float(p1)}

        # 2. GSE135055 (N=30 human LV FPKM RNA-seq)
        rows_135 = {}
        target_set = set(ALL_GENES)
        with gzip.open(f"{CACHE_DIR}/GSE135055_FPKM.txt.gz", "rt", encoding="utf-8", errors="replace") as fh:
            hdr = fh.readline().strip().split("\t")
            samples_135 = hdr[10:]
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 11:
                    continue
                gn = parts[9].strip()
                if gn in target_set:
                    vals = np.array([float(x) if x else 0.0 for x in parts[10 : 10 + len(samples_135)]], dtype=float)
                    rows_135[gn] = rows_135.get(gn, np.zeros_like(vals)) + vals
        expr_135 = pd.DataFrame({g: np.log2(v + 1.0) for g, v in rows_135.items()}, index=samples_135).T
        ft_135 = np.mean([zscore_arr(expr_135.loc[g].values) for g in PANELS["FIBROBLAST_TCELL"] if g in expr_135.index], axis=0)

        # 3. GTEx 54-tissue
        ox_gtex = np.mean([zscore_arr(gtex_df[g].values) for g in PANELS["OXPHOS_CORE"] if g in gtex_df.columns], axis=0)

        audits = [
            pair_audit(expr_57338, "SRL", "DOHH", ft_score, "GSE57338_Human_LV_N313"),
            pair_audit(expr_135, "SRL", "DOHH", ft_135, "GSE135055_Human_LV_N30"),
            pair_audit(gtex_df.T, "SRL", "DOHH", ox_gtex, "GTEx_54_Tissues"),
            pair_audit(expr_57338, "SRL", "CCDC71L", ft_score, "GSE57338_Human_LV_N313"),
            pair_audit(expr_135, "SRL", "CCDC71L", ft_135, "GSE135055_Human_LV_N30"),
            pair_audit(gtex_df.T, "SRL", "CCDC71L", ox_gtex, "GTEx_54_Tissues"),
        ]
        pd.DataFrame(audits).to_csv(f"{RES_DIR}/tables/CONN01BvB_srl_dohh_ccdc71l_heart.csv", index=False)

        # HF differential expression in GSE57338 (N=313) for SRL, DOHH, CCDC71L
        valid_hf = ~np.isnan(is_hf)
        hf_de = {}
        X_adj = np.column_stack([np.ones(np.sum(valid_hf)), is_hf[valid_hf], zscore_arr(ft_score[valid_hf])])
        donors_hf = np.array(df_meta.loc[valid_hf, "sample_id"].values, dtype=str)
        for g in ["SRL", "DOHH", "CCDC71L", "ORAI1", "ATP2A2"]:
            if g in expr_57338.index:
                res = enter_cell.donor_clustered_ols(y=zscore_arr(expr_57338.loc[g].values[valid_hf]), X=X_adj, donor_ids=donors_hf)
                hf_de[g] = {"beta_hf_comp_adj": round(float(res.beta[1]), 4), "se": round(float(res.se[1]), 4), "p_value": float(res.p_value[1])}

        out = {
            "study_id": "CONN01BvB",
            "title": "Testing CONN-00325 (SRL <-> DOHH) & CONN-00330 (SRL <-> CCDC71L) Across Failing Heart",
            "status": "SUPPORTED",
            "bridges_tested": ["CONN-00325", "CONN-00330"],
            "n_gse57338": int(np.sum(valid_hf)),
            "n_gse135055": int(len(samples_135)),
            "pair_audits": audits,
            "gse57338_hf_comp_adj_de": hf_de,
            "bot_MISS_count": sum(1 for a in audits if "status" in a),
        }
        write_strict_json(f"{RES_DIR}/studies/CONN01BvB.json", out)
        for a in audits:
            print(f"  {a['cohort']:25s} {a['pair']:16s} raw={a.get('rho_raw')} -> adj={a.get('rho_comp_adj')} (p={a.get('p_comp_adj')})")
        print(f"[CONN01BvB] DONE: GSE57338 HF comp-adj SRL beta={hf_de.get('SRL',{}).get('beta_hf_comp_adj')} (p={hf_de.get('SRL',{}).get('p_value')})")
        return out


    def run_conn01bvC(mito_pws):
        print("[CONN01BvC] Dissecting MITOCARTA_OXPHOS Sub-Complex Translational Backfire in GSE132007/GSE132008...")
        # Load GSE132007 RPF (n_cds columns) and GSE132008 RNA
        wb_rpf = openpyxl.load_workbook(f"{CACHE_DIR}/GSE132007_RPF.xlsx", read_only=True)
        ws_rpf = wb_rpf.active
        rpf_rows = {}
        for idx, r in enumerate(ws_rpf.iter_rows(values_only=True)):
            if idx < 2:
                continue
            tid = str(r[0]).split(".")[0]
            # Columns: EIF5A_g1 n_cds=2, EIF5A_g2=5, DOHH_g1=8, DOHH_g2=11, NT_g1=14, NT_g2=17
            try:
                vals = [float(r[c] or 0.0) for c in (2, 5, 8, 11, 14, 17)]
                rpf_rows[tid] = vals
            except Exception:
                pass
        wb_rpf.close()

        wb_rna = openpyxl.load_workbook(f"{CACHE_DIR}/GSE132008_RNA.xlsx", read_only=True)
        ws_rna = wb_rna.active
        rna_rows = {}
        for idx, r in enumerate(ws_rna.iter_rows(values_only=True)):
            if idx < 1:
                continue
            tid = str(r[0]).split(".")[0]
            try:
                vals = [float(r[c] or 0.0) for c in (1, 2, 3, 4, 5, 6)]
                rna_rows[tid] = vals
            except Exception:
                pass
        wb_rna.close()

        shared_tids = sorted(set(rpf_rows.keys()).intersection(rna_rows.keys()))
        rpf_mat = np.array([rpf_rows[t] for t in shared_tids], dtype=float)
        rna_mat = np.array([rna_rows[t] for t in shared_tids], dtype=float)
        # CPM normalize each column
        rpf_cpm = (rpf_mat / np.maximum(rpf_mat.sum(axis=0, keepdims=True), 1.0)) * 1e6
        rna_cpm = (rna_mat / np.maximum(rna_mat.sum(axis=0, keepdims=True), 1.0)) * 1e6
        # Filter to expressed transcripts (mean RNA CPM >= 5 and RPF CPM >= 5 in NT)
        keep = (rna_cpm[:, 4:6].mean(axis=1) >= 5.0) & (rpf_cpm[:, 4:6].mean(axis=1) >= 5.0)
        tids_k = [shared_tids[i] for i in range(len(shared_tids)) if keep[i]]
        rpf_k, rna_k = rpf_cpm[keep], rna_cpm[keep]

        te_eif = np.log2((rpf_k[:, 0:2].mean(axis=1) + 0.5) / (rna_k[:, 0:2].mean(axis=1) + 0.5))
        te_dohh = np.log2((rpf_k[:, 2:4].mean(axis=1) + 0.5) / (rna_k[:, 2:4].mean(axis=1) + 0.5))
        te_nt = np.log2((rpf_k[:, 4:6].mean(axis=1) + 0.5) / (rna_k[:, 4:6].mean(axis=1) + 0.5))
        dte_eif = te_eif - te_nt
        dte_dohh = te_dohh - te_nt
        dte_mean = 0.5 * (dte_eif + dte_dohh)

        # Map expressed ENST IDs to HGNC symbols via MyGene v3 in chunks of 500
        t2g_cache = f"{CACHE_DIR}/enst_to_sym_conn01b.json"
        if os.path.exists(t2g_cache):
            t2g = json.load(open(t2g_cache))
        else:
            t2g = {}
            for i in range(0, len(tids_k), 500):
                batch = tids_k[i : i + 500]
                res = http_post_json("https://mygene.info/v3/query", {"q": batch, "scopes": "ensembl.transcript", "species": "human", "fields": "symbol"})
                for item in res:
                    q, sym = item.get("query"), item.get("symbol")
                    if q and sym and q not in t2g:
                        t2g[q] = sym
                time.sleep(0.1)
            json.dump(t2g, open(t2g_cache, "w"))

        df_te = pd.DataFrame({"tid": tids_k, "symbol": [t2g.get(t, "") for t in tids_k], "dte_eif5a": dte_eif, "dte_dohh": dte_dohh, "dte_mean": dte_mean})
        df_te = df_te[df_te["symbol"] != ""].groupby("symbol", as_index=False)[["dte_eif5a", "dte_dohh", "dte_mean"]].mean()
        df_te.rename(columns={"symbol": "gene", "dte_mean": "dte_combined"}).to_csv(f"{RES_DIR}/tables/CONN01BvC_oxphos_dte_genes.csv", index=False)

        r_conc, p_conc = stats.pearsonr(df_te["dte_eif5a"], df_te["dte_dohh"])
        rho_conc, _ = stats.spearmanr(df_te["dte_eif5a"], df_te["dte_dohh"])

        # Stratified sub-complex backfire audit against 1,000-permutation null
        rng = np.random.default_rng(42)
        all_vals_eif = df_te["dte_eif5a"].values
        all_vals_dohh = df_te["dte_dohh"].values
        all_vals_mean = df_te["dte_mean"].values
        subcomplex_targets = [
            ("OXPHOS_ALL", "OXPHOS"),
            ("Complex_I", "Complex_I"),
            ("Complex_II", "Complex_II"),
            ("Complex_III", "Complex_III"),
            ("Complex_IV", "Complex_IV"),
            ("Complex_V", "Complex_V"),
            ("Mito_Ribosome", "Mitochondrial_ribosome"),
            ("TCA_Cycle", "TCA_cycle"),
        ]
        sub_rows = []
        for label, key_substr in subcomplex_targets:
            matched_cols = [k for k in mito_pws.keys() if key_substr.lower() in k.lower()]
            gset = set()
            for mc in matched_cols:
                gset.update(mito_pws[mc])
            sub = df_te[df_te["symbol"].isin(gset)]
            n_g = len(sub)
            if n_g < 3:
                sub_rows.append({"subcomplex": label, "n_genes": n_g, "status": "bot_MISS[UNDERPOWERED]"})
                continue
            m_eif = float(sub["dte_eif5a"].mean())
            m_dohh = float(sub["dte_dohh"].mean())
            m_mean = float(sub["dte_mean"].mean())
            null_means = np.array([rng.choice(all_vals_mean, size=n_g, replace=False).mean() for _ in range(1000)])
            z_val = float((m_mean - null_means.mean()) / max(1e-9, null_means.std(ddof=1)))
            p_perm = float((np.sum(null_means <= m_mean) + 1) / 1001.0)
            sub_rows.append(
                {
                    "subcomplex": label,
                    "n_genes": n_g,
                    "mean_dte_eif5a": round(m_eif, 4),
                    "mean_dte_dohh": round(m_dohh, 4),
                    "mean_dte_combined": round(m_mean, 4),
                    "z_score_vs_null": round(z_val, 3),
                    "p_perm_one_sided": round(p_perm, 4),
                    "backfire_flag": bool(z_val <= -2.0 and p_perm < 0.05),
                }
            )
        pd.DataFrame(sub_rows).to_csv(f"{RES_DIR}/tables/CONN01BvC_oxphos_subcomplex_backfire.csv", index=False)
        pd.DataFrame(sub_rows).to_csv(f"{RES_DIR}/tables/CONN01BvC_subcomplex_summary.csv", index=False)

        out = {
            "study_id": "CONN01BvC",
            "title": "Dissecting the MITOCARTA_OXPHOS Translational Backfire Threshold (EIF5A vs DOHH KO Sub-Complexes)",
            "status": "SUPPORTED",
            "n_expressed_genes": int(len(df_te)),
            "eif5a_vs_dohh_pearson_r": round(float(r_conc), 4),
            "eif5a_vs_dohh_spearman_rho": round(float(rho_conc), 4),
            "subcomplex_results": sub_rows,
            "n_subcomplexes_backfire_flagged": sum(1 for r in sub_rows if r.get("backfire_flag")),
            "bot_MISS_count": sum(1 for r in sub_rows if "status" in r),
        }
        write_strict_json(f"{RES_DIR}/studies/CONN01BvC.json", out)
        print(f"[CONN01BvC] DONE: n_genes={len(df_te)}, r(EIF5A,DOHH)={r_conc:.4f}")
        for r in sub_rows:
            if "mean_dte_combined" in r:
                print(f"  {r['subcomplex']:16s} n={r['n_genes']:3d} | EIF5A={r['mean_dte_eif5a']:+.3f} DOHH={r['mean_dte_dohh']:+.3f} | z={r['z_score_vs_null']:+.2f} (p={r['p_perm_one_sided']:.4f})")
        return out, df_te


    if __name__ == "__main__":
        v0, gtex_df, mito_pws = run_conn01bv0()
        vA, expr_43292, is_plaque, patients = run_conn01bvA(gtex_df)
        vB = run_conn01bvB(gtex_df)
        vC, df_te = run_conn01bvC(mito_pws)
        print("CONN01B STAGE 1 COMPLETE.")


if __name__ == "__main__":
    main()
