"""Live public data acquisition, SHA-256 caching, and parsers for Suite 113C-R2."""

from __future__ import annotations

import csv
import gzip
import io
import json
import re
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import requests

from .common import (
    DATA_CACHE_DIR,
    USER_AGENT,
    download_streaming,
    load_frozen_registry,
    sha256_file,
    write_strict_json,
)

# Priority 28 core PD/resilience/CGR-v2 genes for GTEx 54-tissue + eQTL/sQTL + Open Targets
CORE_28_GENES: List[str] = [
    "SNCA", "GBA1", "LRRK2", "MAPT", "GPNMB", "SLC1A2", "NMNAT2", "SARM1",
    "SLC25A51", "TH", "MBP", "PLP1", "CD40", "LAMP1", "SCARB2", "DLG4",
    "TMEM175", "BST1", "PARK7", "PINK1", "PRKN", "NR4A2", "SLC6A3", "TREM2",
    "APOE", "NAMPT", "SIRT5", "PPARGC1A",
]

GTEX_FOCUS_TISSUES: List[str] = [
    "Brain_Substantia_nigra",
    "Brain_Frontal_Cortex_BA9",
    "Brain_Cortex",
    "Whole_Blood",
]


def _session() -> requests.Session:
    s = requests.Session()
    s.headers.update({"User-Agent": USER_AGENT})
    return s


def fetch_enter_conjectures_ledger() -> Dict[str, Any]:
    """Fetch live cheungngo/enter-conjectures 1,488-study master grading ledger."""
    url = "https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/results/grader/study_grades_1488.csv"
    dest = DATA_CACHE_DIR / "enter_conjectures_study_grades_1488.csv"
    download_streaming(url, dest)
    df = pd.read_csv(dest)
    grade_col = next((c for c in df.columns if "grade" in c.lower() or "class" in c.lower() or "tier" in c.lower()), df.columns[-1])
    counts = df[grade_col].fillna("UNSPECIFIED").value_counts().to_dict()
    suite_col = next((c for c in df.columns if "suite" in c.lower()), None)
    n_suites = int(df[suite_col].nunique()) if suite_col else 0
    pd_rows = df[df.apply(lambda r: "113" in str(r.values) or "parkinson" in str(r.values).lower(), axis=1)]
    return {
        "source_url": url,
        "sha256": sha256_file(dest),
        "total_studies_audited": int(len(df)),
        "n_distinct_suites": n_suites,
        "grade_column": grade_col,
        "classification_counts": {str(k): int(v) for k, v in counts.items()},
        "n_pd_related_studies": int(len(pd_rows)),
    }


def fetch_ensembl_grch38_targets(targets: Optional[Sequence[str]] = None) -> Dict[str, Dict[str, Any]]:
    """Fetch live Ensembl GRCh38 coordinates and gene IDs for all 160 priority targets."""
    cache = DATA_CACHE_DIR / "ensembl_grch38_160_targets.json"
    if cache.exists() and cache.stat().st_size > 1000:
        return json.loads(cache.read_text(encoding="utf-8"))

    if targets is None:
        targets = load_frozen_registry()["targets_160"]

    s = _session()
    results: Dict[str, Dict[str, Any]] = {}
    url = "https://rest.ensembl.org/lookup/symbol/homo_sapiens"
    batch_size = 80
    for i in range(0, len(targets), batch_size):
        batch = list(targets[i : i + batch_size])
        # Handle GBA1 -> GBA alias fallback if needed
        query_symbols = list(dict.fromkeys(batch + (["GBA"] if "GBA1" in batch else [])))
        resp = s.post(
            url,
            headers={"Content-Type": "application/json", "Accept": "application/json"},
            json={"symbols": query_symbols},
            timeout=45,
        )
        resp.raise_for_status()
        data = resp.json()
        for sym in batch:
            rec = data.get(sym)
            if rec is None and sym == "GBA1":
                rec = data.get("GBA")
            if rec and isinstance(rec, dict) and rec.get("id"):
                results[sym] = {
                    "symbol": sym,
                    "ensembl_id": rec.get("id"),
                    "chrom": str(rec.get("seq_region_name")),
                    "start": int(rec.get("start", 0)),
                    "end": int(rec.get("end", 0)),
                    "strand": int(rec.get("strand", 1)),
                    "biotype": rec.get("biotype"),
                    "assembly": rec.get("assembly_name", "GRCh38"),
                }
        time.sleep(0.2)

    write_strict_json(cache, results)
    return results


def fetch_gtex_v2_bundle(genes: Sequence[str] = CORE_28_GENES) -> Dict[str, Any]:
    """Fetch live GTEx v2 GENCODE IDs, 54-tissue median expression, and eQTL/sQTLs."""
    cache = DATA_CACHE_DIR / "gtex_v2_core28_bundle.json"
    if cache.exists() and cache.stat().st_size > 2000:
        return json.loads(cache.read_text(encoding="utf-8"))

    s = _session()
    gencode_map: Dict[str, str] = {}
    expr_54: Dict[str, Dict[str, float]] = {}
    eqtls: Dict[str, Dict[str, List[Dict[str, Any]]]] = {}
    sqtls: Dict[str, Dict[str, List[Dict[str, Any]]]] = {}

    for gene in genes:
        q_sym = "GBA" if gene == "GBA1" else gene
        try:
            r = s.get(
                "https://gtexportal.org/api/v2/reference/gene",
                params={"geneId": q_sym, "gencodeVersion": "v26", "genomeBuild": "GRCh38/hg38"},
                timeout=20,
            )
            if r.status_code == 200:
                rows = r.json().get("data", [])
                exact = [x for x in rows if str(x.get("geneSymbol", "")).upper() == q_sym.upper()]
                chosen = exact[0] if exact else (rows[0] if rows else None)
                if chosen and chosen.get("gencodeId"):
                    gid = chosen["gencodeId"]
                    gencode_map[gene] = gid
        except Exception:
            continue

    # 1. Fetch 54-tissue median expression in batches of 10
    gids = list(gencode_map.items())
    for i in range(0, len(gids), 10):
        chunk = gids[i : i + 10]
        id_to_sym = {gid: sym for sym, gid in chunk}
        try:
            r = s.get(
                "https://gtexportal.org/api/v2/expression/medianGeneExpression",
                params={"gencodeId": [gid for _, gid in chunk], "datasetId": "gtex_v8", "itemsPerPage": 1000},
                timeout=30,
            )
            if r.status_code == 200:
                for row in r.json().get("data", []):
                    sym = id_to_sym.get(row.get("gencodeId"))
                    tiss = row.get("tissueSiteDetailId")
                    val = row.get("median")
                    if sym and tiss and val is not None:
                        expr_54.setdefault(sym, {})[tiss] = float(val)
        except Exception:
            pass
        time.sleep(0.15)

    # 2. Fetch single-tissue eQTLs and sQTLs across 4 focus tissues
    for sym, gid in gids:
        eqtls[sym] = {}
        sqtls[sym] = {}
        for tissue in GTEX_FOCUS_TISSUES:
            try:
                re_q = s.get(
                    "https://gtexportal.org/api/v2/association/singleTissueEqtl",
                    params={"gencodeId": gid, "tissueSiteDetailId": tissue, "datasetId": "gtex_v8", "itemsPerPage": 25},
                    timeout=20,
                )
                if re_q.status_code == 200:
                    eqtls[sym][tissue] = re_q.json().get("data", [])[:15]
                else:
                    eqtls[sym][tissue] = []
            except Exception:
                eqtls[sym][tissue] = []

            try:
                rs_q = s.get(
                    "https://gtexportal.org/api/v2/association/singleTissueSqtl",
                    params={"gencodeId": gid, "tissueSiteDetailId": tissue, "datasetId": "gtex_v8", "itemsPerPage": 15},
                    timeout=20,
                )
                if rs_q.status_code == 200:
                    sqtls[sym][tissue] = rs_q.json().get("data", [])[:10]
                else:
                    sqtls[sym][tissue] = []
            except Exception:
                sqtls[sym][tissue] = []
        time.sleep(0.08)

    bundle = {
        "dataset_id": "gtex_v8",
        "gencode_map": gencode_map,
        "n_genes_mapped": len(gencode_map),
        "n_tissues_expression": max((len(v) for v in expr_54.values()), default=0),
        "median_expression_54t": expr_54,
        "single_tissue_eqtl": eqtls,
        "single_tissue_sqtl": sqtls,
    }
    write_strict_json(cache, bundle)
    return bundle


def fetch_open_targets_pd(ensembl_map: Dict[str, Dict[str, Any]], genes: Sequence[str] = CORE_28_GENES) -> Dict[str, Any]:
    """Fetch live Open Targets Platform v4 PD (MONDO_0005180) genetic & tractability evidence."""
    cache = DATA_CACHE_DIR / "open_targets_v4_pd_core28.json"
    if cache.exists() and cache.stat().st_size > 1000:
        return json.loads(cache.read_text(encoding="utf-8"))

    s = _session()
    url = "https://api.platform.opentargets.org/api/v4/graphql"
    query = """
    query TargetPD($ensemblId: String!) {
      target(ensemblId: $ensemblId) {
        id
        approvedSymbol
        tractability {
          label
          modality
          value
        }
        associatedDiseases(page: {index: 0, size: 40}) {
          rows {
            disease { id name }
            score
            datatypeScores { id score }
          }
        }
      }
    }
    """
    out: Dict[str, Any] = {}
    for sym in genes:
        rec = ensembl_map.get(sym)
        if not rec or not rec.get("ensembl_id"):
            continue
        eid = rec["ensembl_id"]
        try:
            r = s.post(url, json={"query": query, "variables": {"ensemblId": eid}}, timeout=20)
            if r.status_code != 200:
                continue
            tdata = (r.json().get("data") or {}).get("target")
            if not tdata:
                continue
            pd_row = None
            for row in (tdata.get("associatedDiseases") or {}).get("rows", []):
                did = (row.get("disease") or {}).get("id", "")
                dname = (row.get("disease") or {}).get("name", "").lower()
                if did == "MONDO_0005180" or "parkinson" in dname:
                    pd_row = row
                    break
            dt_scores = {d["id"]: float(d["score"]) for d in (pd_row.get("datatypeScores", []) if pd_row else [])}
            tract = tdata.get("tractability") or []
            sm_approved = any(t.get("modality") == "SM" and t.get("label") == "Approved Drug" and t.get("value") for t in tract)
            sm_clinical = any(t.get("modality") == "SM" and "Clinical" in str(t.get("label")) and t.get("value") for t in tract)
            sm_ligand = any(t.get("modality") == "SM" and "Ligand" in str(t.get("label")) and t.get("value") for t in tract)
            ab_clinical = any(t.get("modality") == "AB" and ("Clinical" in str(t.get("label")) or "Approved" in str(t.get("label"))) and t.get("value") for t in tract)
            out[sym] = {
                "ensembl_id": eid,
                "approved_symbol": tdata.get("approvedSymbol", sym),
                "pd_overall_score": float(pd_row["score"]) if pd_row else 0.0,
                "pd_genetic_association": dt_scores.get("genetic_association", 0.0),
                "pd_known_drug": dt_scores.get("known_drug", 0.0),
                "pd_literature": dt_scores.get("literature", 0.0),
                "sm_approved_drug": sm_approved,
                "sm_clinical": sm_clinical,
                "sm_ligandable": sm_ligand,
                "ab_clinical": ab_clinical,
            }
        except Exception:
            continue
        time.sleep(0.08)

    payload = {
        "api": "Open Targets Platform v4 GraphQL",
        "disease_id": "MONDO_0005180",
        "n_targets_queried": len(out),
        "targets": out,
    }
    write_strict_json(cache, payload)
    return payload


def parse_geo_series_matrix(gz_path: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Parse a GEO series_matrix.txt.gz into (sample_metadata_df, expression_df)."""
    meta_rows: Dict[str, List[str]] = {}
    sample_ids: List[str] = []
    expr_lines: List[str] = []
    in_table = False

    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                in_table = False
                continue
            if in_table:
                expr_lines.append(line)
                continue
            if line.startswith("!Sample_geo_accession"):
                parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
                sample_ids = parts[1:]
            elif line.startswith("!Sample_"):
                parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
                key = parts[0].replace("!Sample_", "")
                if key in meta_rows:
                    idx = 2
                    while f"{key}_{idx}" in meta_rows:
                        idx += 1
                    key = f"{key}_{idx}"
                meta_rows[key] = parts[1:]

    meta = pd.DataFrame({k: v[: len(sample_ids)] for k, v in meta_rows.items() if len(v) >= len(sample_ids)}, index=sample_ids)
    expr = pd.read_csv(io.StringIO("".join(expr_lines)), sep="\t", index_col=0, low_memory=False)
    expr.index = expr.index.astype(str).str.strip('"')
    expr.columns = [str(c).strip('"') for c in expr.columns]
    expr = expr.apply(pd.to_numeric, errors="coerce")
    return meta, expr


def fetch_gpl_probe_to_symbol(gpl_id: str) -> Dict[str, str]:
    """Download and cache a GPL soft annotation table mapping probe ID -> HGNC symbol."""
    cache = DATA_CACHE_DIR / f"{gpl_id}_probe_to_symbol.json"
    if cache.exists() and cache.stat().st_size > 1000:
        return json.loads(cache.read_text(encoding="utf-8"))

    # Use NCBI GEO annot/table URL
    prefix = gpl_id[: -3] + "nnn" if len(gpl_id) > 6 else "GPLnnn"
    annot_url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{prefix}/{gpl_id}/annot/{gpl_id}.annot.gz"
    soft_url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{prefix}/{gpl_id}/soft/{gpl_id}_family.soft.gz"
    dest = DATA_CACHE_DIR / f"{gpl_id}.annot.gz"
    try:
        download_streaming(annot_url, dest, timeout=60)
    except Exception:
        dest = DATA_CACHE_DIR / f"{gpl_id}_family.soft.gz"
        download_streaming(soft_url, dest, timeout=90)

    mapping: Dict[str, str] = {}
    in_table = False
    header: List[str] = []
    sym_col: Optional[int] = None
    id_col: int = 0

    with gzip.open(dest, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_table = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_table:
                continue
            parts = line.rstrip("\n").split("\t")
            if not header:
                header = parts
                low = [h.lower().strip() for h in header]
                for cand in ("gene symbol", "gene_symbol", "symbol", "hgnc_symbol", "gene_assignment"):
                    if cand in low:
                        sym_col = low.index(cand)
                        break
                if sym_col is None:
                    for i, h in enumerate(low):
                        if "symbol" in h:
                            sym_col = i
                            break
                continue
            if sym_col is not None and len(parts) > sym_col:
                pid = parts[id_col].strip()
                raw_sym = parts[sym_col].strip()
                if pid and raw_sym and raw_sym != "---":
                    if " // " in raw_sym:
                        parts_ga = [x.strip() for x in raw_sym.split(" // ")]
                        sym = parts_ga[1] if len(parts_ga) > 1 else parts_ga[0]
                    else:
                        sym = re.split(r"\s*///\s*|,\s*|;\s*", raw_sym)[0].strip()
                    if sym:
                        mapping[pid] = sym

    write_strict_json(cache, mapping)
    return mapping


def collapse_probes_to_genes(expr: pd.DataFrame, probe_map: Dict[str, str]) -> pd.DataFrame:
    """Collapse probe-level matrix to gene-level median expression (preserving finite values only)."""
    mapped = expr.index.map(lambda p: probe_map.get(str(p)))
    valid = mapped.notna()
    sub = expr.loc[valid].copy()
    sub["__gene__"] = mapped[valid].values
    # Log2 transform if expression looks linear (max > 50)
    vals = sub.drop(columns=["__gene__"])
    finite_max = float(np.nanmax(vals.values)) if vals.size > 0 else 0.0
    if finite_max > 50.0:
        vals = np.log2(np.clip(vals.values, a_min=1.0, a_max=None))
        sub.iloc[:, :-1] = vals
    gene_df = sub.groupby("__gene__").median()
    return gene_df


def fetch_geo_bulk_cohorts() -> Dict[str, Any]:
    """Download and cache live GEO bulk cohorts: GSE8397, GSE49036, GSE53987, GSE156926, GSE33855."""
    specs = {
        "GSE8397": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE8nnn/GSE8397/matrix/GSE8397-GPL96_series_matrix.txt.gz", "GPL96"),
        "GSE49036": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE49nnn/GSE49036/matrix/GSE49036_series_matrix.txt.gz", "GPL570"),
        "GSE53987": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53987/matrix/GSE53987_series_matrix.txt.gz", "GPL570"),
        "GSE156926": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/GSE156926/matrix/GSE156926_series_matrix.txt.gz", None),
        "GSE33855": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE33nnn/GSE33855/matrix/GSE33855_series_matrix.txt.gz", None),
    }
    manifest: Dict[str, Any] = {}
    for gse, (url, gpl) in specs.items():
        dest = DATA_CACHE_DIR / f"{gse}_series_matrix.txt.gz"
        download_streaming(url, dest, timeout=120)
        manifest[gse] = {
            "url": url,
            "path": str(dest),
            "sha256": sha256_file(dest),
            "bytes": int(dest.stat().st_size),
            "gpl": gpl,
        }
        if gpl:
            fetch_gpl_probe_to_symbol(gpl)
    return manifest


def fetch_geo_rnaseq_suppl() -> Dict[str, Any]:
    """Download live BA9 PD RNA-seq (GSE68719) and miRNA-seq (GSE72962) supplementary tables."""
    s = _session()
    out: Dict[str, Any] = {}
    targets = [
        ("GSE68719", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE68nnn/GSE68719/suppl/", "mlpd_BA9_mRNA"),
        ("GSE72962", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE72nnn/GSE72962/suppl/", "miRNA"),
    ]
    for gse, base_url, hint in targets:
        r = s.get(base_url, timeout=20)
        r.raise_for_status()
        hrefs = re.findall(r'href="([^"]+\.(?:txt|tsv|csv)\.gz)"', r.text, flags=re.I)
        chosen = next((h for h in hrefs if hint.lower() in h.lower()), hrefs[0] if hrefs else None)
        if chosen:
            full_url = base_url + chosen
            dest = DATA_CACHE_DIR / f"{gse}_{chosen}"
            download_streaming(full_url, dest, timeout=120)
            out[gse] = {
                "url": full_url,
                "filename": chosen,
                "path": str(dest),
                "sha256": sha256_file(dest),
                "bytes": int(dest.stat().st_size),
            }
    return out
