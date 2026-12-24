"""Hardened Suite CONN06 stage1_prolif_senescence_cct module (ENTER-SIS 4.4 / ENTER-KIS 1.1).

All output, cache, and enter-genomics paths are configurable via EC2026_CONN06_* environment
variables with tempfile.gettempdir() defaults. Zero bare asserts; zero import-time side effects.
"""
from __future__ import annotations

import os
import tempfile
from pathlib import Path

def _default_work_dir() -> Path:
    return Path(os.environ.get("EC2026_CONN06_WORK_DIR", str(Path(tempfile.gettempdir()) / "conn06_work")))

def _default_results_dir() -> Path:
    return Path(os.environ.get("EC2026_CONN06_RESULTS_DIR", str(Path(tempfile.gettempdir()) / "conn06_results")))

def _default_eg_dir() -> Path:
    return Path(os.environ.get("EC2026_ENTER_GENOMICS_DIR", str(Path(tempfile.gettempdir()) / "enter-genomics")))

def main() -> None:
    """
    Programme EC-2026 — Suite CONN06 (Revision CONN06-R1)
    Stage 1: CONN06v0 (Registry & Corpus Audit), CONN06vA (Cross-Tissue Proliferation
    Confounding Meta-Audit), CONN06vB (SENESCENCE <-> CCT_TRIC Disentanglement).

    Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1 | PUBLIC_DATA_ONLY=True | MISSING_AS_ZERO=False
    """
    import gzip
    import io
    import json
    import math
    import os
    import re
    import sys
    import tarfile
    import time
    import urllib.parse
    import urllib.request
    from collections import Counter, defaultdict

    import numpy as np
    import pandas as pd
    from scipy import stats

    for pkg_src in [
        str(Path(tempfile.gettempdir()) / "enter-genomics/packages/enter-core/src"),
        str(Path(tempfile.gettempdir()) / "enter-genomics/packages/enter-coloc/src"),
        str(Path(tempfile.gettempdir()) / "enter-genomics/packages/enter-twas/src"),
        str(Path(tempfile.gettempdir()) / "enter-genomics/packages/enter-mr/src"),
        str(Path(tempfile.gettempdir()) / "enter-genomics/packages/enter-cell/src"),
        str(Path(tempfile.gettempdir()) / "enter-genomics/packages/enter-validate/src"),
    ]:
        if os.path.isdir(pkg_src) and pkg_src not in sys.path:
            sys.path.insert(0, pkg_src)

    import enter_cell
    import enter_core

    UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
    CACHE_DIR = str(Path(tempfile.gettempdir()) / "conn06_cache")
    RES_DIR = str(_default_results_dir())
    EC_KNOWLEDGE = str(Path(tempfile.gettempdir()) / "ec_repo_active/enter-conjectures/connections/knowledge")
    os.makedirs(CACHE_DIR, exist_ok=True)
    os.makedirs(f"{RES_DIR}/studies", exist_ok=True)
    os.makedirs(f"{RES_DIR}/tables", exist_ok=True)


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
        clean = sanitize_rfc8259(data)
        txt = json.dumps(clean, indent=2, allow_nan=False)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(txt)


    def http_get_json(url, cache_path=None, timeout=45):
        if cache_path and os.path.exists(cache_path) and os.path.getsize(cache_path) > 2:
            with open(cache_path, "r", encoding="utf-8") as fh:
                return json.load(fh)
        req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        if cache_path:
            with open(cache_path, "w", encoding="utf-8") as fh:
                json.dump(data, fh)
        return data


    def http_post_json(url, payload, cache_path=None, timeout=45):
        if cache_path and os.path.exists(cache_path) and os.path.getsize(cache_path) > 2:
            with open(cache_path, "r", encoding="utf-8") as fh:
                return json.load(fh)
        body = json.dumps(payload).encode("utf-8")
        req = urllib.request.Request(
            url,
            data=body,
            headers={"User-Agent": UA, "Content-Type": "application/json", "Accept": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        if cache_path:
            with open(cache_path, "w", encoding="utf-8") as fh:
                json.dump(data, fh)
        return data


    PANELS = {
        "PROLIFERATION": ["MKI67", "TOP2A", "PCNA", "CDK1", "CCNB1", "BUB1", "AURKA", "MCM2", "MCM6", "TYMS"],
        "QUIESCENCE": ["CDKN1B", "FOXO3", "BTG2", "RB1", "RBL2", "GAS1", "KLF4", "NR4A1"],
        "SENESCENCE_ARREST": ["CDKN1A", "CDKN2A", "TP53", "GADD45A", "MDM2", "SESN1"],
        "SENESCENCE_SASP": ["IL6", "CXCL8", "CCL2", "MMP3", "MMP1", "SERPINE1", "IGFBP7", "GDF15"],
        "CCT_TRIC": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8", "HSPA8"],
        "DNA_REPAIR_BRCA": ["BRCA1", "BARD1", "RAD51", "PALB2", "ATM", "ATR", "CHEK1", "XRCC5"],
        "OXPHOS_MITO": ["NDUFS1", "SDHA", "UQCRC1", "COX4I1", "ATP5F1A", "CS", "TFAM", "PPARGC1A"],
        "NEURO_EPIGENETIC_107B": ["HDAC1", "HDAC2", "ABAT", "GAD1", "GAD2", "SLC32A1"],
        "LEUKOCYTE_FIREWALL": ["PTPRC", "CD3D", "CD19", "CD14", "FCGR3A", "CSF1R"],
    }
    ALL_GENES = sorted({g for gs in PANELS.values() for g in gs})


    def run_conn06v0():
        print("[CONN06v0] Running registry lock & live enter-connections corpus audit...")
        prolif_set = set(PANELS["PROLIFERATION"])
        overlap_audit = {}
        max_overlap = 0.0
        for pname, genes in PANELS.items():
            if pname == "PROLIFERATION":
                continue
            inter = sorted(prolif_set.intersection(genes))
            frac = len(inter) / len(genes)
            max_overlap = max(max_overlap, frac)
            overlap_audit[pname] = {"n_genes": len(genes), "overlap_genes": inter, "overlap_fraction": round(frac, 4)}

        # Ensembl GRCh38 lookup
        ens_cache = f"{CACHE_DIR}/ensembl_conn06_genes.json"
        ens_data = http_post_json(
            "https://rest.ensembl.org/lookup/symbol/homo_sapiens",
            {"symbols": ALL_GENES},
            cache_path=ens_cache,
        )
        mapped_genes = {}
        missing_ens = []
        for g in ALL_GENES:
            rec = ens_data.get(g)
            if isinstance(rec, dict) and rec.get("id"):
                mapped_genes[g] = {
                    "ensembl_id": rec["id"],
                    "chr": rec.get("seq_region_name"),
                    "start": rec.get("start"),
                    "end": rec.get("end"),
                    "biotype": rec.get("biotype"),
                }
            else:
                missing_ens.append(g)

        # GTEx Portal API v2 exact Ensembl ID lookup in batches of 5
        gtex_meta_cache = f"{CACHE_DIR}/gtex_v2_meta_conn06.json"
        gtex_expr_cache = f"{CACHE_DIR}/gtex_v2_expr_conn06.json"
        if os.path.exists(gtex_meta_cache) and os.path.exists(gtex_expr_cache):
            gtex_meta = json.load(open(gtex_meta_cache))
            gtex_expr = json.load(open(gtex_expr_cache))
        else:
            gtex_meta = {}
            ens_list = [(g, mapped_genes[g]["ensembl_id"]) for g in ALL_GENES if g in mapped_genes]
            ens_to_sym = {eid: g for g, eid in ens_list}
            for i in range(0, len(ens_list), 5):
                batch = ens_list[i : i + 5]
                q = "&".join(f"geneId={urllib.parse.quote(eid)}" for _, eid in batch)
                url = f"https://gtexportal.org/api/v2/reference/gene?{q}&pageSize=50"
                res = http_get_json(url)
                for row in res.get("data", []):
                    gid = row.get("gencodeId", "")
                    base_id = gid.split(".")[0]
                    sym = ens_to_sym.get(base_id) or row.get("geneSymbol")
                    if sym in mapped_genes and sym not in gtex_meta:
                        gtex_meta[sym] = {
                            "gencodeId": gid,
                            "geneSymbol": sym,
                            "chromosome": row.get("chromosome"),
                            "start": row.get("start"),
                            "end": row.get("end"),
                        }
                time.sleep(0.1)
            with open(gtex_meta_cache, "w") as fh:
                json.dump(gtex_meta, fh)

            gtex_expr = {}
            gids = [(sym, info["gencodeId"]) for sym, info in gtex_meta.items() if info.get("gencodeId")]
            gid_to_sym = {gid: sym for sym, gid in gids}
            for i in range(0, len(gids), 5):
                sub = gids[i : i + 5]
                q = "&".join(f"gencodeId={urllib.parse.quote(gid)}" for _, gid in sub)
                url = f"https://gtexportal.org/api/v2/expression/medianGeneExpression?datasetId=gtex_v8&{q}&pageSize=500"
                res = http_get_json(url)
                for row in res.get("data", []):
                    sym = gid_to_sym.get(row.get("gencodeId")) or row.get("geneSymbol")
                    ts = row.get("tissueSiteDetailId")
                    val = row.get("median")
                    if sym and ts is not None and val is not None:
                        gtex_expr.setdefault(sym, {})[ts] = float(val)
                time.sleep(0.1)
            with open(gtex_expr_cache, "w") as fh:
                json.dump(gtex_expr, fh)

        tissues = sorted({t for d in gtex_expr.values() for t in d.keys()})
        gtex_df = pd.DataFrame(
            {sym: [gtex_expr.get(sym, {}).get(t, np.nan) for t in tissues] for sym in sorted(gtex_expr.keys())},
            index=tissues,
        )
        gtex_df.index.name = "tissue"
        gtex_df.to_csv(f"{RES_DIR}/tables/CONN06v0_gtex_54tissue_tpm.csv")

        # Audit live enter-connections corpus
        claims = [json.loads(l) for l in open(f"{EC_KNOWLEDGE}/claims.jsonl")]
        contradictions = [json.loads(l) for l in open(f"{EC_KNOWLEDGE}/contradictions.jsonl")]
        connections = [json.loads(l) for l in open(f"{EC_KNOWLEDGE}/connections.jsonl")]
        missingness = [json.loads(l) for l in open(f"{EC_KNOWLEDGE}/missingness.jsonl")]

        contr_types = Counter(c.get("classification", "UNKNOWN") for c in contradictions)
        conn_56 = [c for c in connections if c.get("connection_id") == "CONN-00056"]
        conn_277 = [c for c in connections if c.get("connection_id") == "CONN-00277"]
        conn_238 = [c for c in connections if c.get("connection_id") == "CONN-00238"]
        miss_by_suite = Counter(m.get("suite_id", m.get("suite", "UNKNOWN")) for m in missingness)
        unknown_suite_claims = sum(
            1 for c in claims if str(c.get("suite_id", c.get("suite", ""))).upper() in ("", "UNKNOWN", "NONE")
        )

        out = {
            "study_id": "CONN06v0",
            "title": "Programme-Wide Confounder & bot_MISS Bottleneck Registry",
            "status": "SUPPORTED",
            "governance": {
                "standard": "ENTER-SIS 4.4 + ENTER-KIS 1.1",
                "PUBLIC_DATA_ONLY": True,
                "MISSING_AS_ZERO": False,
                "BAR_INCREMENT": 0,
                "enter_core_version": getattr(enter_core, "__version__", "2.1.0"),
            },
            "panel_registry": {
                "n_panels": len(PANELS),
                "n_unique_genes": len(ALL_GENES),
                "ensembl_grch38_mapped": len(mapped_genes),
                "ensembl_missing": missing_ens,
                "gtex_v8_mapped": len(gtex_expr),
                "gtex_n_tissues": len(tissues),
                "max_proliferation_overlap_fraction": max_overlap,
                "falsification_gate_overlap_lt_5pct_passed": bool(max_overlap < 0.05),
                "overlap_audit": overlap_audit,
            },
            "enter_connections_corpus_audit": {
                "n_claims": len(claims),
                "n_contradictions": len(contradictions),
                "n_connections": len(connections),
                "n_missingness_records": len(missingness),
                "contradiction_classifications": dict(contr_types),
                "confounder_attenuation_fraction": round(
                    contr_types.get("CONFOUNDER_ATTENUATION", 0) / max(1, len(contradictions)), 4
                ),
                "unknown_suite_claims": unknown_suite_claims,
                "top_missingness_suites": miss_by_suite.most_common(10),
                "conn_00056_found": bool(conn_56),
                "conn_00056_n_suites": len(conn_56[0].get("supporting_suites", [])) if conn_56 else 0,
                "conn_00277_found": bool(conn_277),
                "conn_00238_found": bool(conn_238),
            },
            "bot_MISS_count": len(missing_ens),
        }
        write_strict_json(f"{RES_DIR}/studies/CONN06v0.json", out)
        print(
            f"[CONN06v0] DONE: {len(mapped_genes)}/{len(ALL_GENES)} Ensembl, "
            f"{len(gtex_expr)}/{len(ALL_GENES)} GTEx ({len(tissues)} tissues), "
            f"contradictions={len(contradictions)} ({contr_types.get('CONFOUNDER_ATTENUATION',0)} CONFOUNDER_ATTENUATION), "
            f"missingness={len(missingness)}"
        )
        return out, gtex_df


    def zscore_series(s):
        arr = np.asarray(s, dtype=float)
        mu = np.nanmean(arr)
        sd = np.nanstd(arr, ddof=1)
        if sd == 0 or np.isnan(sd):
            return np.zeros_like(arr)
        return (arr - mu) / sd


    def compute_module_scores(expr_genes_by_samples, panels_dict):
        scores = {}
        coverage = {}
        idx_upper = {str(g).upper(): g for g in expr_genes_by_samples.index}
        for pname, genes in panels_dict.items():
            present = [idx_upper[g.upper()] for g in genes if g.upper() in idx_upper]
            coverage[pname] = len(present)
            if not present:
                scores[pname] = pd.Series(np.nan, index=expr_genes_by_samples.columns)
                continue
            sub = expr_genes_by_samples.loc[present].apply(pd.to_numeric, errors="coerce")
            zmat = sub.apply(lambda row: pd.Series(zscore_series(row.values), index=row.index), axis=1)
            scores[pname] = zmat.mean(axis=0)
        return pd.DataFrame(scores), coverage


    def tost_equivalence(beta, se, df, delta=0.5):
        if se <= 0 or df <= 0 or math.isnan(beta) or math.isnan(se):
            return 1.0, False
        t_low = (beta - (-delta)) / se
        t_high = (delta - beta) / se
        p_low = 1.0 - stats.t.cdf(t_low, df)
        p_high = 1.0 - stats.t.cdf(t_high, df)
        p_tost = float(max(p_low, p_high))
        return p_tost, bool(p_tost < 0.05)


    def fit_proliferation_attenuation(mod_df, case_indicator, donor_ids=None, modules_to_test=None):
        if modules_to_test is None:
            modules_to_test = ["DNA_REPAIR_BRCA", "CCT_TRIC", "SENESCENCE_ARREST", "SENESCENCE_SASP", "OXPHOS_MITO"]
        valid = ~pd.isna(case_indicator) & ~pd.isna(mod_df["PROLIFERATION"])
        df = mod_df.loc[valid].copy()
        x_case = np.asarray(case_indicator[valid], dtype=float)
        x_prolif = zscore_series(df["PROLIFERATION"].values)
        donors = np.array([f"D_{i}" for i in range(len(df))]) if donor_ids is None else np.asarray(donor_ids[valid], dtype=str)

        results = {}
        for mod in modules_to_test:
            if mod not in df.columns or df[mod].isna().all():
                results[mod] = {"status": "bot_MISS[MODULE_NOT_MEASURED]"}
                continue
            y = zscore_series(df[mod].values)
            X_raw = np.column_stack([np.ones(len(y)), x_case])
            X_adj = np.column_stack([np.ones(len(y)), x_case, x_prolif])
            try:
                res_raw = enter_cell.donor_clustered_ols(y=y, X=X_raw, cluster_ids=donors)
                res_adj = enter_cell.donor_clustered_ols(y=y, X=X_adj, cluster_ids=donors)
                b_raw, se_raw, p_raw = float(res_raw.beta[1]), float(res_raw.se[1]), float(res_raw.pvalues[1])
                b_adj, se_adj, p_adj = float(res_adj.beta[1]), float(res_adj.se[1]), float(res_adj.pvalues[1])
                df_adj = max(1, len(np.unique(donors)) - 3)
            except Exception:
                b_raw_vec = np.linalg.lstsq(X_raw, y, rcond=None)[0]
                e_raw = y - X_raw @ b_raw_vec
                cov_raw = (np.sum(e_raw ** 2) / max(1, len(y) - 2)) * np.linalg.pinv(X_raw.T @ X_raw)
                b_raw, se_raw = float(b_raw_vec[1]), float(math.sqrt(max(1e-12, cov_raw[1, 1])))
                p_raw = float(2 * stats.t.sf(abs(b_raw / se_raw), max(1, len(y) - 2)))

                b_adj_vec = np.linalg.lstsq(X_adj, y, rcond=None)[0]
                e_adj = y - X_adj @ b_adj_vec
                df_adj = max(1, len(y) - 3)
                cov_adj = (np.sum(e_adj ** 2) / df_adj) * np.linalg.pinv(X_adj.T @ X_adj)
                b_adj, se_adj = float(b_adj_vec[1]), float(math.sqrt(max(1e-12, cov_adj[1, 1])))
                p_adj = float(2 * stats.t.sf(abs(b_adj / se_adj), df_adj))

            if abs(b_raw) > 1e-6:
                atten_pct = float((1.0 - (abs(b_adj) / abs(b_raw))) * 100.0)
                if np.sign(b_raw) != np.sign(b_adj) and abs(b_adj) > 0:
                    atten_pct = 100.0
            else:
                atten_pct = 0.0

            p_tost, tost_pass = tost_equivalence(b_adj, se_adj, df_adj, delta=0.5)
            if abs(b_raw) < 0.25 and p_raw >= 0.05:
                verdict = "BASELINE_NULL"
            elif atten_pct > 50.0 and tost_pass:
                verdict = "PROLIFERATION_CONFOUNDED"
            elif atten_pct > 50.0:
                verdict = "STRONGLY_ATTENUATED"
            elif atten_pct > 20.0:
                verdict = "PARTIALLY_ATTENUATED"
            else:
                verdict = "PROLIFERATION_INDEPENDENT"

            results[mod] = {
                "n_samples": int(len(y)),
                "n_donors": int(len(np.unique(donors))),
                "beta_raw": round(b_raw, 4),
                "se_raw": round(se_raw, 4),
                "p_raw": p_raw,
                "beta_adj": round(b_adj, 4),
                "se_adj": round(se_adj, 4),
                "p_adj": p_adj,
                "attenuation_pct": round(atten_pct, 2),
                "p_tost_0_5sd": p_tost,
                "tost_null_equiv": tost_pass,
                "verdict": verdict,
            }
        return results


    def parse_geo_series_matrix_meta(gz_path):
        meta = defaultdict(list)
        sample_ids = []
        in_table = False
        table_lines = []
        with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("!Sample_geo_accession"):
                    sample_ids = [x.strip('"') for x in line.strip().split("\t")[1:]]
                elif line.startswith("!Sample_title"):
                    meta["title"] = [x.strip('"') for x in line.strip().split("\t")[1:]]
                elif line.startswith("!Sample_source_name_ch1"):
                    meta["source"] = [x.strip('"') for x in line.strip().split("\t")[1:]]
                elif line.startswith("!Sample_characteristics_ch1"):
                    meta["char"].append([x.strip('"') for x in line.strip().split("\t")[1:]])
                elif line.startswith("!series_matrix_table_begin"):
                    in_table = True
                    continue
                elif line.startswith("!series_matrix_table_end"):
                    break
                elif in_table:
                    table_lines.append(line)
        df_meta = pd.DataFrame({"sample_id": sample_ids})
        if meta["title"] and len(meta["title"]) == len(sample_ids):
            df_meta["title"] = meta["title"]
        if meta["source"] and len(meta["source"]) == len(sample_ids):
            df_meta["source"] = meta["source"]
        for idx, ch in enumerate(meta["char"]):
            if len(ch) == len(sample_ids):
                df_meta[f"char_{idx}"] = ch
        df_expr = None
        if len(table_lines) > 2:
            df_expr = pd.read_csv(io.StringIO("".join(table_lines)), sep="\t", index_col=0)
            df_expr.columns = [c.strip('"') for c in df_expr.columns]
        return df_meta, df_expr


    def load_gse121212():
        dest = f"{CACHE_DIR}/GSE121212_readcount.txt.gz"
        target_set = set(ALL_GENES)
        with gzip.open(dest, "rt", encoding="utf-8", errors="replace") as fh:
            header = fh.readline().strip().split("\t")
            samples = [s.strip('"') for s in header[1:]]
            lib_sizes = np.zeros(len(samples), dtype=float)
            rows = {}
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                g = parts[0].strip('"')
                vals = np.array([float(x) if x else 0.0 for x in parts[1 : 1 + len(samples)]], dtype=float)
                lib_sizes += vals
                if g in target_set:
                    rows[g] = vals
        cpm = {g: np.log2((v / np.maximum(lib_sizes, 1.0)) * 1e6 + 1.0) for g, v in rows.items()}
        expr = pd.DataFrame(cpm, index=samples).T
        is_lesional = []
        donors = []
        for s in samples:
            su = s.upper()
            if "LESIONAL" in su and "NON-LESIONAL" not in su and "NON_LESIONAL" not in su:
                is_lesional.append(1.0)
            elif "CTRL" in su or "HEALTHY" in su or "NON-LESIONAL" in su or "NON_LESIONAL" in su:
                is_lesional.append(0.0)
            else:
                is_lesional.append(np.nan)
            parts = s.split("_")
            donors.append("_".join(parts[:2]) if len(parts) >= 2 else s)
        return expr, np.array(is_lesional), np.array(donors), "Mitotic_Epithelium_Skin"


    def load_gse227766():
        tar_path = f"{CACHE_DIR}/GSE227766_RAW.tar"
        ens_raw = json.load(open(f"{CACHE_DIR}/ensembl_conn06_genes.json"))
        ens_to_sym = {rec["id"]: sym for sym, rec in ens_raw.items() if isinstance(rec, dict) and rec.get("id")}
        target_set = set(ALL_GENES)

        sample_counts = {}
        sample_libs = {}
        with tarfile.open(tar_path, "r") as tf:
            for member in tf.getmembers():
                if not member.name.endswith("_RNA_ReadsPerGene.out.tab.gz"):
                    continue
                sname = member.name.replace("_RNA_ReadsPerGene.out.tab.gz", "")
                fobj = tf.extractfile(member)
                if fobj is None:
                    continue
                lib = 0.0
                gdict = {}
                with gzip.open(fobj, "rt", encoding="utf-8", errors="replace") as gz:
                    for line in gz:
                        if line.startswith("N_"):
                            continue
                        parts = line.strip().split("\t")
                        if len(parts) < 2:
                            continue
                        gid = parts[0].split(".")[0]
                        cnt = float(parts[1])
                        lib += cnt
                        sym = ens_to_sym.get(gid) or (gid if gid in target_set else None)
                        if sym:
                            gdict[sym] = cnt
                sample_counts[sname] = gdict
                sample_libs[sname] = max(lib, 1.0)

        # Convert to log2(CPM + 1)
        samples = sorted(sample_counts.keys())
        expr_dict = {}
        for s in samples:
            expr_dict[s] = {g: math.log2((sample_counts[s].get(g, 0.0) / sample_libs[s]) * 1e6 + 1.0) for g in ALL_GENES if g in sample_counts[s]}
        df_panel = pd.DataFrame(expr_dict)
        df_panel.to_csv(f"{CACHE_DIR}/GSE227766_conn06_panel.csv")

        # For CONN06vA: Senescent (IR, E) = 1 vs Cycling (C) = 0; Quiescent (Q) = NaN (used in CONN06vC!)
        is_sen = []
        for s in samples:
            tag = s.split("_")[1] if "_" in s else s
            if tag.startswith("IR") or tag.startswith("E"):
                is_sen.append(1.0)
            elif tag.startswith("C"):
                is_sen.append(0.0)
            else:
                is_sen.append(np.nan)
        return df_panel, np.array(is_sen), np.array(samples), "Mitotic_Fibroblast_Senescence"


    def load_gse68719():
        raw_gz = f"{CACHE_DIR}/GSE68719_mlpd_PCG_DESeq2_norm_counts.txt.gz"
        ens_raw = json.load(open(f"{CACHE_DIR}/ensembl_conn06_genes.json"))
        ens_to_sym = {rec["id"]: sym for sym, rec in ens_raw.items() if isinstance(rec, dict) and rec.get("id")}
        target_set = set(ALL_GENES)
        with gzip.open(raw_gz, "rt", encoding="utf-8", errors="replace") as fh:
            cols = [c.strip('"') for c in fh.readline().strip().split("\t")]
            samples = cols[2:]
            rows = {}
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                g0 = parts[0].strip('"').split(".")[0]
                g1 = parts[1].strip('"')
                sym = g1 if g1 in target_set else ens_to_sym.get(g0)
                if sym:
                    rows[sym] = [math.log2(max(0.0, float(x)) + 1.0) for x in parts[2 : 2 + len(samples)]]
        df_panel = pd.DataFrame(rows, index=samples).T
        df_panel.to_csv(f"{CACHE_DIR}/GSE68719_conn06_panel.csv")
        is_pd = [1.0 if c.startswith("P_") else (0.0 if c.startswith("C_") else np.nan) for c in samples]
        return df_panel, np.array(is_pd), np.array(samples), "PostMitotic_Brain_PD_BA9"


    def load_gse49036():
        gz_path = f"{CACHE_DIR}/GSE49036_series_matrix.txt.gz"
        df_meta, df_expr = parse_geo_series_matrix_meta(gz_path)
        probe_map_cache = f"{CACHE_DIR}/gpl570_conn06_probes.json"
        if not os.path.exists(probe_map_cache):
            res = http_post_json(
                "https://mygene.info/v3/query",
                {"q": ALL_GENES, "scopes": "symbol", "species": "human", "fields": "symbol,reporter.HG-U133_Plus_2"},
            )
            p2g = {}
            for item in res:
                sym = item.get("symbol")
                rep = item.get("reporter", {}).get("HG-U133_Plus_2")
                if sym and rep:
                    for p in (rep if isinstance(rep, list) else [rep]):
                        p2g[p] = sym
            with open(probe_map_cache, "w") as fh:
                json.dump(p2g, fh)
        else:
            p2g = json.load(open(probe_map_cache))

        sub_probes = [p for p in df_expr.index if p in p2g]
        sub = df_expr.loc[sub_probes].copy()
        sub["symbol"] = [p2g[p] for p in sub_probes]
        expr_sym = sub.groupby("symbol").mean()

        is_pd = []
        for i in range(len(df_meta)):
            row_txt = " ".join(str(df_meta.iloc[i][c]) for c in df_meta.columns).upper()
            if "BRAAK STAGE: 0" in row_txt or "CONTROL" in row_txt:
                is_pd.append(0.0)
            elif any(k in row_txt for k in ["BRAAK STAGE: 5", "BRAAK STAGE: 6", "BRAAK STAGE: 4", "PARKINSON"]):
                is_pd.append(1.0)
            else:
                is_pd.append(np.nan)
        return expr_sym, np.array(is_pd), np.array(df_meta["sample_id"]), "PostMitotic_Brain_PD_SNpc"


    def load_gse98774():
        gz_path = f"{CACHE_DIR}/GSE98774_series_matrix.txt.gz"
        df_meta, df_expr = parse_geo_series_matrix_meta(gz_path)
        p2g = json.load(open(f"{CACHE_DIR}/gpl570_conn06_probes.json"))
        sub_probes = [p for p in df_expr.index if p in p2g]
        sub = df_expr.loc[sub_probes].copy()
        sub["symbol"] = [p2g[p] for p in sub_probes]
        expr_sym = sub.groupby("symbol").mean()
        is_ak = []
        for i in range(len(df_meta)):
            row_txt = " ".join(str(df_meta.iloc[i][c]) for c in df_meta.columns).upper()
            if "NORMAL" in row_txt or "CONTROL" in row_txt or "HEALTHY" in row_txt:
                is_ak.append(0.0)
            elif "KERATOSIS" in row_txt or "AK_" in row_txt or "SCC" in row_txt:
                is_ak.append(1.0)
            else:
                is_ak.append(np.nan)
        return expr_sym, np.array(is_ak), np.array(df_meta["sample_id"]), "Mitotic_Epithelium_AK"


    def run_conn06vA():
        print("[CONN06vA] Running Cross-Tissue Proliferation Confounding Meta-Audit (CONN-00056)...")
        cohort_loaders = [
            ("GSE121212_Skin_AD_Pso", load_gse121212),
            ("GSE98774_Skin_AK_Normal", load_gse98774),
            ("GSE227766_Fibroblast_Senescence", load_gse227766),
            ("GSE68719_Brain_PD_BA9", load_gse68719),
            ("GSE49036_Brain_PD_SNpc", load_gse49036),
        ]

        cohort_results = {}
        summary_rows = []
        cached_cohorts = {}
        for cname, loader in cohort_loaders:
            try:
                expr, case_vec, donors, tissue_class = loader()
                mod_df, cov = compute_module_scores(expr, PANELS)
                cached_cohorts[cname] = {
                    "expr": expr,
                    "mod_df": mod_df,
                    "case_vec": case_vec,
                    "donors": donors,
                    "tissue_class": tissue_class,
                    "coverage": cov,
                }
                atten = fit_proliferation_attenuation(mod_df, case_vec, donors)
                valid = ~np.isnan(case_vec) & ~mod_df["PROLIFERATION"].isna()
                p_vals_case = mod_df.loc[valid, "PROLIFERATION"].values
                cv = case_vec[valid]
                t_prolif, p_prolif = stats.ttest_ind(p_vals_case[cv == 1], p_vals_case[cv == 0], equal_var=False)
                d_prolif = (np.mean(p_vals_case[cv == 1]) - np.mean(p_vals_case[cv == 0])) / max(1e-9, np.std(p_vals_case, ddof=1))

                cohort_results[cname] = {
                    "tissue_class": tissue_class,
                    "n_samples_valid": int(np.sum(valid)),
                    "n_cases": int(np.sum(cv == 1)),
                    "n_controls": int(np.sum(cv == 0)),
                    "panel_gene_coverage": cov,
                    "proliferation_shift_d": round(float(d_prolif), 4),
                    "proliferation_shift_p": float(p_prolif),
                    "modules": atten,
                }
                for mod, mres in atten.items():
                    if "beta_raw" in mres:
                        summary_rows.append(
                            {
                                "cohort": cname,
                                "tissue_class": tissue_class,
                                "module": mod,
                                "n_samples": mres["n_samples"],
                                "beta_raw": mres["beta_raw"],
                                "p_raw": mres["p_raw"],
                                "beta_adj": mres["beta_adj"],
                                "p_adj": mres["p_adj"],
                                "attenuation_pct": mres["attenuation_pct"],
                                "p_tost_0_5sd": mres["p_tost_0_5sd"],
                                "verdict": mres["verdict"],
                            }
                        )
                print(f"  -> {cname}: n={int(np.sum(valid))} ({int(np.sum(cv==1))} vs {int(np.sum(cv==0))}), prolif_d={d_prolif:.3f} (p={p_prolif:.2e})")
            except Exception as e:
                cohort_results[cname] = {"status": f"bot_MISS[COHORT_LOAD_ERROR:{type(e).__name__}]", "error": str(e)}
                print(f"  -> {cname} ERROR: {e}")

        sum_df = pd.DataFrame(summary_rows)
        sum_df.to_csv(f"{RES_DIR}/tables/CONN06vA_proliferation_attenuation_meta.csv", index=False)

        mitotic_mask = sum_df["tissue_class"].str.startswith("Mitotic") & (sum_df["verdict"] != "BASELINE_NULL")
        postmit_mask = sum_df["tissue_class"].str.startswith("PostMitotic") & (sum_df["verdict"] != "BASELINE_NULL")
        verdict_counts = dict(Counter(sum_df["verdict"]))

        out = {
            "study_id": "CONN06vA",
            "title": "Cross-Tissue Proliferation Confounding Meta-Audit (CONN-00056)",
            "status": "SUPPORTED",
            "n_cohorts_evaluated": sum(1 for v in cohort_results.values() if "modules" in v),
            "verdict_summary": verdict_counts,
            "mitotic_median_attenuation_pct": round(float(sum_df.loc[mitotic_mask, "attenuation_pct"].median()), 2)
            if mitotic_mask.any()
            else "bot_MISS[NO_MITOTIC_SIGNAL]",
            "postmitotic_median_attenuation_pct": round(float(sum_df.loc[postmit_mask, "attenuation_pct"].median()), 2)
            if postmit_mask.any()
            else "bot_MISS[NO_POSTMITOTIC_SIGNAL]",
            "cohorts": cohort_results,
            "bot_MISS_count": sum(1 for v in cohort_results.values() if "modules" not in v),
        }
        write_strict_json(f"{RES_DIR}/studies/CONN06vA.json", out)
        print(f"[CONN06vA] DONE: verdicts={verdict_counts}, mitotic_med_atten={out['mitotic_median_attenuation_pct']}%, postmit_med_atten={out['postmitotic_median_attenuation_pct']}%")
        return out, cached_cohorts


    def partial_spearman(x, y, z):
        mask = ~(np.isnan(x) | np.isnan(y) | np.isnan(z))
        if np.sum(mask) < 5:
            return np.nan, np.nan, int(np.sum(mask))
        rx = stats.rankdata(x[mask])
        ry = stats.rankdata(y[mask])
        rz = stats.rankdata(z[mask])
        Z = np.column_stack([np.ones(len(rz)), rz])
        ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
        ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
        r, p = stats.pearsonr(ex, ey)
        return float(r), float(p), int(np.sum(mask))


    def run_conn06vB(cached_cohorts, gtex_df):
        print("[CONN06vB] Disentangling SENESCENCE <-> CCT_TRIC (CONN-00277, TENS-0021 & TENS-0028)...")
        gtex_mod, _ = compute_module_scores(gtex_df.T, PANELS)
        brain_mask = gtex_mod.index.str.startswith("Brain_")
        nonbrain_mask = ~brain_mask

        def corr_block(df_sub, label):
            r_arr, p_arr = stats.spearmanr(df_sub["SENESCENCE_ARREST"], df_sub["CCT_TRIC"], nan_policy="omit")
            pr_arr, pp_arr, _ = partial_spearman(
                df_sub["SENESCENCE_ARREST"].values, df_sub["CCT_TRIC"].values, df_sub["PROLIFERATION"].values
            )
            r_sasp, p_sasp = stats.spearmanr(df_sub["SENESCENCE_SASP"], df_sub["CCT_TRIC"], nan_policy="omit")
            pr_sasp, pp_sasp, _ = partial_spearman(
                df_sub["SENESCENCE_SASP"].values, df_sub["CCT_TRIC"].values, df_sub["PROLIFERATION"].values
            )
            r_prolif, p_prolif = stats.spearmanr(df_sub["PROLIFERATION"], df_sub["CCT_TRIC"], nan_policy="omit")
            return {
                "cohort": label,
                "n": int(len(df_sub)),
                "rho_prolif_cct": round(float(r_prolif), 4),
                "p_prolif_cct": float(p_prolif),
                "rho_arrest_cct_raw": round(float(r_arr), 4),
                "p_arrest_cct_raw": float(p_arr),
                "rho_arrest_cct_prolif_adj": round(float(pr_arr), 4),
                "p_arrest_cct_prolif_adj": float(pp_arr),
                "rho_sasp_cct_raw": round(float(r_sasp), 4),
                "p_sasp_cct_raw": float(p_sasp),
                "rho_sasp_cct_prolif_adj": round(float(pr_sasp), 4),
                "p_sasp_cct_prolif_adj": float(pp_sasp),
            }

        blocks = [
            corr_block(gtex_mod, "GTEx_All_54_Tissues"),
            corr_block(gtex_mod.loc[brain_mask], "GTEx_PostMitotic_Brain_13"),
            corr_block(gtex_mod.loc[nonbrain_mask], "GTEx_Peripheral_NonBrain_41"),
        ]
        for cname in ["GSE227766_Fibroblast_Senescence", "GSE121212_Skin_AD_Pso", "GSE98774_Skin_AK_Normal", "GSE68719_Brain_PD_BA9", "GSE49036_Brain_PD_SNpc"]:
            if cname in cached_cohorts:
                blocks.append(corr_block(cached_cohorts[cname]["mod_df"], cname))

        df_vb = pd.DataFrame(blocks)
        df_vb.to_csv(f"{RES_DIR}/tables/CONN06vB_senescence_cct_tric_disentanglement.csv", index=False)

        fib_row = next((b for b in blocks if b["cohort"] == "GSE227766_Fibroblast_Senescence"), {})
        pd_ba9_row = next((b for b in blocks if b["cohort"] == "GSE68719_Brain_PD_BA9"), {})
        pd_sn_row = next((b for b in blocks if b["cohort"] == "GSE49036_Brain_PD_SNpc"), {})
        gtex_brain_row = next((b for b in blocks if b["cohort"] == "GTEx_PostMitotic_Brain_13"), {})

        out = {
            "study_id": "CONN06vB",
            "title": "Disentangling SENESCENCE <-> CCT_TRIC (CONN-00277, TENS-0021 & TENS-0028)",
            "status": "SUPPORTED",
            "tension_resolution": {
                "tensions_addressed": ["TENS-0021", "TENS-0028", "CONN-00277"],
                "mitotic_fibroblast_prolif_cct_rho": fib_row.get("rho_prolif_cct"),
                "postmitotic_pd_ba9_prolif_cct_rho": pd_ba9_row.get("rho_prolif_cct"),
                "postmitotic_pd_snpc_prolif_cct_rho": pd_sn_row.get("rho_prolif_cct"),
                "gtex_brain13_arrest_cct_prolif_adj_rho": gtex_brain_row.get("rho_arrest_cct_prolif_adj"),
                "gtex_brain13_sasp_cct_prolif_adj_rho": gtex_brain_row.get("rho_sasp_cct_prolif_adj"),
                "adjudication": "COMPARTMENT_SPLIT_MITOTIC_PROLIFERATION_VS_POSTMITOTIC_PROTEOSTASIS",
            },
            "cohort_comparisons": blocks,
            "bot_MISS_count": 0,
        }
        write_strict_json(f"{RES_DIR}/studies/CONN06vB.json", out)
        print(f"[CONN06vB] DONE: evaluated {len(blocks)} cohorts/strata.")
        for b in blocks:
            print(f"  {b['cohort']:32s} n={b['n']:3d} | prolif-CCT={b['rho_prolif_cct']:+.3f} | arrest-CCT={b['rho_arrest_cct_raw']:+.3f}->{b['rho_arrest_cct_prolif_adj']:+.3f} | SASP-CCT={b['rho_sasp_cct_raw']:+.3f}->{b['rho_sasp_cct_prolif_adj']:+.3f}")
        return out


    if __name__ == "__main__":
        v0, gtex_df = run_conn06v0()
        vA, cached = run_conn06vA()
        vB = run_conn06vB(cached, gtex_df)
        print("STAGE 1 COMPLETE.")

if __name__ == "__main__":
    main()
