"""Content-addressed public data fetcher & API helpers for Suite 109D (ENTER-SIS 4.4)."""
from __future__ import annotations

import gzip
import json
import subprocess
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

import numpy as np
import pandas as pd
import requests

from .core_109d import USER_AGENT, sha256_file, write_strict_json

HEADERS = {"User-Agent": USER_AGENT, "Accept": "application/json"}
CBIOPORTAL_API = "https://www.cbioportal.org/api"


def download_file(url: str, dest: Path, timeout: int = 120, force: bool = False) -> Dict[str, Any]:
    """Download a public file using curl -4 with resume and required User-Agent."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0 and not force:
        return {
            "url": url,
            "path": str(dest),
            "bytes": int(dest.stat().st_size),
            "sha256": sha256_file(dest),
            "status": "CACHED",
        }
    tmp = dest.with_suffix(dest.suffix + ".part")
    cmd = [
        "curl", "-4", "-fSL", "--retry", "3", "--retry-delay", "2",
        "--max-time", str(timeout),
        "-A", USER_AGENT,
        "-o", str(tmp),
        url,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not tmp.exists() or tmp.stat().st_size == 0:
        if tmp.exists():
            tmp.unlink()
        return {
            "url": url,
            "path": str(dest),
            "bytes": 0,
            "status": "FAILED",
            "error": (res.stderr or f"curl rc={res.returncode}")[:300],
        }
    tmp.replace(dest)
    return {
        "url": url,
        "path": str(dest),
        "bytes": int(dest.stat().st_size),
        "sha256": sha256_file(dest),
        "status": "DOWNLOADED",
    }


def fetch_json(url: str, cache_path: Optional[Path] = None, params: Optional[Dict[str, Any]] = None, timeout: int = 45) -> Optional[Any]:
    """Fetch JSON via requests with required User-Agent and optional local cache."""
    if cache_path is not None and cache_path.exists() and cache_path.stat().st_size > 0:
        try:
            return json.loads(cache_path.read_text(encoding="utf-8"))
        except Exception:
            pass
    try:
        r = requests.get(url, params=params, headers=HEADERS, timeout=timeout)
        if r.status_code == 200:
            data = r.json()
            if cache_path is not None:
                write_strict_json(cache_path, data)
            return data
    except Exception:
        return None
    return None


def post_json(url: str, payload: Any, cache_path: Optional[Path] = None, timeout: int = 60) -> Optional[Any]:
    """POST JSON via requests with required User-Agent and optional local cache."""
    if cache_path is not None and cache_path.exists() and cache_path.stat().st_size > 0:
        try:
            return json.loads(cache_path.read_text(encoding="utf-8"))
        except Exception:
            pass
    try:
        r = requests.post(url, json=payload, headers={**HEADERS, "Content-Type": "application/json"}, timeout=timeout)
        if r.status_code == 200:
            data = r.json()
            if cache_path is not None:
                write_strict_json(cache_path, data)
            return data
    except Exception:
        return None
    return None


def parse_geo_series_matrix_meta(path: Path) -> pd.DataFrame:
    """Parse sample metadata from a GEO series_matrix.txt.gz file into a tidy DataFrame."""
    opener = gzip.open if str(path).endswith(".gz") else open
    records: Dict[str, List[str]] = {}
    char_idx = 0
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
            key = parts[0].replace("!Sample_", "")
            vals = parts[1:]
            if key == "characteristics_ch1":
                char_idx += 1
                key = f"char_{char_idx}"
            if key in records:
                key = f"{key}_{len(records)}"
            records[key] = vals
    if not records:
        return pd.DataFrame()
    max_len = max(len(v) for v in records.values())
    norm = {k: (v + [""] * (max_len - len(v))) for k, v in records.items()}
    return pd.DataFrame(norm)


def cbioportal_fetch_tcga_cohort(
    study_id: str,
    genes: Sequence[str],
    cache_dir: Path,
    mut_genes: Optional[Sequence[str]] = None,
    cna_genes: Optional[Sequence[str]] = None,
) -> Dict[str, Any]:
    """Fetch live TCGA PanCancer Atlas clinical, RNA, mutation, and CNA data via cBioPortal REST API."""
    cdir = cache_dir / "cbioportal" / study_id
    cdir.mkdir(parents=True, exist_ok=True)

    # 1. Resolve Entrez gene IDs for requested symbols
    all_syms = sorted(set(list(genes) + list(mut_genes or []) + list(cna_genes or [])))
    entrez_map_path = cache_dir / "cbioportal" / "entrez_map.json"
    entrez_map: Dict[str, int] = {}
    if entrez_map_path.exists():
        entrez_map = json.loads(entrez_map_path.read_text(encoding="utf-8"))
    missing_syms = [s for s in all_syms if s not in entrez_map]
    if missing_syms:
        resp = post_json(f"{CBIOPORTAL_API}/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", missing_syms, timeout=45)
        if isinstance(resp, list):
            for item in resp:
                sym = item.get("hugoGeneSymbol")
                eid = item.get("entrezGeneId")
                if sym and eid:
                    entrez_map[sym] = int(eid)
        write_strict_json(entrez_map_path, entrez_map)

    # 2. Sample list
    samples = fetch_json(f"{CBIOPORTAL_API}/studies/{study_id}/samples", cdir / "samples.json", params={"pageSize": 5000}) or []
    sample_ids = [s["sampleId"] for s in samples]
    patient_map = {s["sampleId"]: s.get("patientId", s["sampleId"]) for s in samples}

    # 3. Clinical data (sample + patient)
    clin_s = fetch_json(f"{CBIOPORTAL_API}/studies/{study_id}/clinical-data", cdir / "clinical_sample.json", params={"clinicalDataType": "SAMPLE", "pageSize": 50000}) or []
    clin_p = fetch_json(f"{CBIOPORTAL_API}/studies/{study_id}/clinical-data", cdir / "clinical_patient.json", params={"clinicalDataType": "PATIENT", "pageSize": 50000}) or []

    # 4. Molecular profiles
    profiles = fetch_json(f"{CBIOPORTAL_API}/studies/{study_id}/molecular-profiles", cdir / "profiles.json") or []
    mrna_pid = next((p["molecularProfileId"] for p in profiles if "rna_seq_v2_mrna" in p["molecularProfileId"] and "zscore" not in p["molecularProfileId"]), None)
    mut_pid = next((p["molecularProfileId"] for p in profiles if p.get("molecularAlterationType") == "MUTATION_EXTENDED"), None)
    cna_pid = next((p["molecularProfileId"] for p in profiles if "gistic" in p["molecularProfileId"]), None)

    # 5. Fetch RNA expression for requested genes
    expr_eids = [entrez_map[g] for g in genes if g in entrez_map]
    expr_data = []
    if mrna_pid and expr_eids and sample_ids:
        expr_hash = str(abs(hash(tuple(sorted(expr_eids)))))[:10]
        expr_data = post_json(
            f"{CBIOPORTAL_API}/molecular-profiles/{mrna_pid}/molecular-data/fetch",
            {"sampleIds": sample_ids, "entrezGeneIds": expr_eids},
            cdir / f"expr_{expr_hash}.json",
            timeout=90,
        ) or []

    # 6. Fetch mutations for mut_genes
    mut_data = []
    if mut_pid and mut_genes and sample_ids:
        m_eids = [entrez_map[g] for g in mut_genes if g in entrez_map]
        if m_eids:
            m_hash = str(abs(hash(tuple(sorted(m_eids)))))[:10]
            mut_data = post_json(
                f"{CBIOPORTAL_API}/molecular-profiles/{mut_pid}/mutations/fetch",
                {"sampleIds": sample_ids, "entrezGeneIds": m_eids},
                cdir / f"mut_{m_hash}.json",
                timeout=90,
            ) or []

    # 7. Fetch CNA for cna_genes
    cna_data = []
    if cna_pid and cna_genes and sample_ids:
        c_eids = [entrez_map[g] for g in cna_genes if g in entrez_map]
        if c_eids:
            c_hash = str(abs(hash(tuple(sorted(c_eids)))))[:10]
            cna_data = post_json(
                f"{CBIOPORTAL_API}/molecular-profiles/{cna_pid}/molecular-data/fetch",
                {"sampleIds": sample_ids, "entrezGeneIds": c_eids},
                cdir / f"cna_{c_hash}.json",
                timeout=90,
            ) or []

    # Convert to tidy DataFrames
    eid_to_sym = {v: k for k, v in entrez_map.items()}
    # Expression matrix: genes x samples (log2(RSEM + 1))
    if expr_data:
        edf = pd.DataFrame(expr_data)
        edf["symbol"] = edf["entrezGeneId"].map(eid_to_sym)
        edf["val"] = pd.to_numeric(edf["value"], errors="coerce")
        expr_mat = edf.pivot_table(index="symbol", columns="sampleId", values="val", aggfunc="mean")
        expr_mat = np.log2(expr_mat.clip(lower=0.0) + 1.0)
    else:
        expr_mat = pd.DataFrame()

    # Clinical DataFrame indexed by sampleId
    s_rows: Dict[str, Dict[str, Any]] = {sid: {"sampleId": sid, "patientId": patient_map[sid]} for sid in sample_ids}
    p_attrs: Dict[str, Dict[str, Any]] = {}
    for row in clin_p:
        pid = row.get("patientId")
        if pid:
            p_attrs.setdefault(pid, {})[row.get("clinicalAttributeId", "")] = row.get("value")
    for row in clin_s:
        sid = row.get("sampleId")
        if sid in s_rows:
            s_rows[sid][row.get("clinicalAttributeId", "")] = row.get("value")
    for sid, rec in s_rows.items():
        pid = rec["patientId"]
        for k, v in p_attrs.get(pid, {}).items():
            if k not in rec:
                rec[k] = v
    clin_df = pd.DataFrame(list(s_rows.values())).set_index("sampleId") if s_rows else pd.DataFrame()

    mut_df = pd.DataFrame(mut_data) if mut_data else pd.DataFrame()
    if not mut_df.empty and "entrezGeneId" in mut_df.columns:
        mut_df["symbol"] = mut_df["entrezGeneId"].map(eid_to_sym)

    cna_df = pd.DataFrame(cna_data) if cna_data else pd.DataFrame()
    if not cna_df.empty and "entrezGeneId" in cna_df.columns:
        cna_df["symbol"] = cna_df["entrezGeneId"].map(eid_to_sym)

    return {
        "study_id": study_id,
        "n_samples": len(sample_ids),
        "expr": expr_mat,
        "clinical": clin_df,
        "mutations": mut_df,
        "cna": cna_df,
        "mrna_profile": mrna_pid,
        "mut_profile": mut_pid,
        "cna_profile": cna_pid,
    }


def fetch_core_public_caches(cache_dir: Path) -> List[Dict[str, Any]]:
    """Download core lightweight/medium public datasets for Suite 109D."""
    files = [
        ("DS01_GSE164471_ENSG", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164471/suppl/GSE164471_GESTALT_Muscle_ENSG_counts_annotated.csv.gz", cache_dir / "geo/GSE164471_ENSG.csv.gz"),
        ("DS02_GSE164471_ENST", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164471/suppl/GSE164471_GESTALT_Muscle_ENST_TPM_annotated.csv.gz", cache_dir / "geo/GSE164471_ENST.csv.gz"),
        ("DS02b_GSE164471_META", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164471/matrix/GSE164471_series_matrix.txt.gz", cache_dir / "geo/GSE164471_series_matrix.txt.gz"),
        ("DS03_GSE112087_COUNTS", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE112nnn/GSE112087/suppl/GSE112087_counts-matrix-EnsembIDs-GRCh37.p10.txt.gz", cache_dir / "geo/GSE112087_counts.txt.gz"),
        ("DS03b_GSE112087_META", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE112nnn/GSE112087/matrix/GSE112087_series_matrix.txt.gz", cache_dir / "geo/GSE112087_series_matrix.txt.gz"),
        ("DS04_GSE268487_COUNTS", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268487/suppl/GSE268487_pro_qui_sen_ft_counts.txt.gz", cache_dir / "geo/GSE268487_counts.txt.gz"),
        ("DS04b_GSE268487_QUIPRO", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268487/suppl/GSE268487_qui_pro_out.txt.gz", cache_dir / "geo/GSE268487_qui_pro_out.txt.gz"),
        ("DS04c_GSE268487_SENPRO", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268487/suppl/GSE268487_sen_pro_out.txt.gz", cache_dir / "geo/GSE268487_sen_pro_out.txt.gz"),
        ("DS05_MITOCARTA_GMX", "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx", cache_dir / "mitocarta/Human.MitoPathways3.0.gmx"),
        ("DS06_GSE84264_YUMM", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE84nnn/GSE84264/suppl/GSE84264_YUMM_RNASeq_normalized_FPKM.xlsx.gz", cache_dir / "geo/GSE84264_YUMM_FPKM.xlsx.gz"),
        ("DS07_ANAGE_ZIP", "https://genomics.senescence.info/species/dataset.zip", cache_dir / "hagr/anage_dataset.zip"),
        ("DS08_GSE262856_MRC5", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262856/suppl/GSE262856_MRC5_Senescence_Transcriptomics.txt.gz", cache_dir / "geo/GSE262856_MRC5.txt.gz"),
        ("DS09_CCLE_META", "https://gygi.hms.harvard.edu/data/ccle/Table_S1_Sample_Information.xlsx", cache_dir / "ccle/Table_S1_Sample_Information.xlsx"),
        ("DS11_CCLE_PROT", "https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz", cache_dir / "ccle/protein_quant_current_normalized.csv.gz"),
        ("DS13_GSE217633_META", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE217nnn/GSE217633/matrix/GSE217633_series_matrix.txt.gz", cache_dir / "geo/GSE217633_series_matrix.txt.gz"),
        ("DS14_GSE53840_META", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53840/matrix/GSE53840_series_matrix.txt.gz", cache_dir / "geo/GSE53840_series_matrix.txt.gz"),
        ("DS15_GSE63577_SEN", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63577/suppl/GSE63577_counts_rpkm_exvivo_jenage_data.xls.gz", cache_dir / "geo/GSE63577_counts.xls.gz"),
        ("DS16_GSE125583_META", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125583/matrix/GSE125583_series_matrix.txt.gz", cache_dir / "geo/GSE125583_series_matrix.txt.gz"),
        ("DS17_GSE189469_META", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE189nnn/GSE189469/matrix/GSE189469_series_matrix.txt.gz", cache_dir / "geo/GSE189469_series_matrix.txt.gz"),
        ("DS18_GSE273488_META", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE273nnn/GSE273488/matrix/GSE273488_series_matrix.txt.gz", cache_dir / "geo/GSE273488_series_matrix.txt.gz"),
    ]
    manifest = []
    for ds_id, url, dest in files:
        t0 = time.time()
        info = download_file(url, dest, timeout=180)
        info["dataset_id"] = ds_id
        info["elapsed_s"] = round(time.time() - t0, 2)
        manifest.append(info)
    return manifest
