"""Profile-1 public cache hydration & Stage-2 heavy-archive re-analysis for Suite 109A (v15.1.0).

Upgrades A7 & A8 (ENTER-SIS 4.3):
- Extracted from the turnkey Programme 109A Colab notebook into a testable repo-native module.
- Atomic resumable `.part` downloads (`curl -C -`) so interrupted downloads are never misclassified as CACHED.
- Chunk-safe `LikelyLoF` boolean/string normalization for DepMap 24Q4 `OmicsSomaticMutations.csv`.
- Strict ENTER-SIS 4.3 BH-FDR computed exclusively over finite `p_welch` values (never `fillna(1.0)`).
"""

from __future__ import annotations

import concurrent.futures
import shutil
import subprocess
import tarfile
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd

from .core_109a import Paths109A, bh_fdr, hedges_g_ci, write_strict_json

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

TARGET_REPAIR_GENES: Tuple[str, ...] = (
    "POLQ", "PARP1", "PARP2", "RAD51", "BARD1",
    "CHEK1", "ATR", "TP53BP1", "LIG3", "WRN",
)

PROFILE1_DOWNLOADS: Dict[str, str] = {
    "PRJEB56522_ena.tsv": "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB56522&result=read_run&fields=run_accession,sample_accession,experiment_title,library_strategy,fastq_ftp,fastq_md5&format=tsv",
    "PRJNA698537_ena.tsv": "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA698537&result=read_run&fields=run_accession,sample_accession,experiment_title,library_strategy,fastq_ftp&format=tsv",
    "PRJNA1378553_ena.tsv": "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1378553&result=read_run&fields=run_accession,sample_accession,experiment_title,library_strategy,fastq_ftp&format=tsv",
    "GSE203597_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE203nnn/GSE203597/matrix/GSE203597_series_matrix.txt.gz",
    "GSE25192_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE25nnn/GSE25192/matrix/GSE25192_series_matrix.txt.gz",
    "GSE136121_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136121/matrix/GSE136121_series_matrix.txt.gz",
    "GSE136125_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136125/matrix/GSE136125_series_matrix.txt.gz",
    "GSE189469_gene_expression.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE189nnn/GSE189469/suppl/GSE189469_gene_expression.txt.gz",
    "GSE189469_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE189nnn/GSE189469/matrix/GSE189469_series_matrix.txt.gz",
    "GSE273488_processed_matrix.tsv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE273nnn/GSE273488/suppl/GSE273488_20240429_24-liu-003_processed_matrix.tsv.gz",
    "GSE273488_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE273nnn/GSE273488/matrix/GSE273488_series_matrix.txt.gz",
    "DepMap24Q4_Model.csv": "https://ndownloader.figshare.com/files/51065297",
    "DepMap24Q4_CRISPRInferredCommonEssentials.csv": "https://ndownloader.figshare.com/files/51064916",
    "GSE252610_Huang_processed_file.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE252nnn/GSE252610/suppl/GSE252610_Huang_processed_file.xlsx",
    "GSE252610_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE252nnn/GSE252610/matrix/GSE252610_series_matrix.txt.gz",
    "GSE78220_PatientFPKM.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE78nnn/GSE78220/suppl/GSE78220_PatientFPKM.xlsx",
    "GSE78220_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE78nnn/GSE78220/matrix/GSE78220_series_matrix.txt.gz",
    "GSE186143_bulk_TPM_samples.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE186nnn/GSE186143/suppl/GSE186143_bulk_TPM_samples.txt.gz",
    "GSE186143_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE186nnn/GSE186143/matrix/GSE186143_series_matrix.txt.gz",
    "GSE129872_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE129nnn/GSE129872/matrix/GSE129872_series_matrix.txt.gz",
    "GSE157198_readcount_GEO.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157198/suppl/GSE157198_readcount_GEO.xlsx",
    "GSE157198_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157198/matrix/GSE157198_series_matrix.txt.gz",
    "GSE128296_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE128nnn/GSE128296/matrix/GSE128296_series_matrix.txt.gz",
    "GSE87620_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE87nnn/GSE87620/matrix/GSE87620_series_matrix.txt.gz",
    "GSE65515_gene_expression.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65515/suppl/GSE65515_All_sample_gene_expression_information.txt.gz",
    "GSE244125_RNA_count_RNaseA.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE244nnn/GSE244125/suppl/GSE244125_RNA_count_RNaseA.csv.gz",
    "GSE244125_cdsrna_round_RNaseL.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE244nnn/GSE244125/suppl/GSE244125_cdsrna_round_RNaseL.csv.gz",
    "GSE244176_Ribo_count.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE244nnn/GSE244176/suppl/GSE244176_Ribo_count.csv.gz",
    "PRJEB59576_ena.tsv": "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB59576&result=read_run&fields=run_accession,sample_accession,scientific_name,library_strategy&format=tsv&limit=500",
    "PRJNA1142151_ena.tsv": "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1142151&result=read_run&fields=run_accession,sample_accession,experiment_title,library_strategy&format=tsv",
    "PRJNA293689_ena.tsv": "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA293689&result=read_run&fields=run_accession,sample_accession,experiment_title,library_strategy&format=tsv",
}

STAGE2_DIRECT_FILES: Dict[str, str] = {
    "DepMap24Q4_CRISPRGeneEffect.csv": "https://ndownloader.figshare.com/files/51064667",
    "DepMap24Q4_OmicsSomaticMutations.csv": "https://ndownloader.figshare.com/files/51065732",
    "GSE136125_RAW.tar": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136125/suppl/GSE136125_RAW.tar",
    "GSE244125_RAW.tar": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE244nnn/GSE244125/suppl/GSE244125_RAW.tar",
}


def _download_atomic_resumable(
    dst: Path,
    url: str,
    min_bytes: int = 100,
    resumable: bool = False,
) -> Dict[str, Any]:
    """Download URL to a `.part` staging file and atomically rename on full completion."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and dst.stat().st_size >= min_bytes:
        return {"status": "CACHED", "bytes": int(dst.stat().st_size)}

    part = dst.parent / f"{dst.name}.part"
    cmd = ["curl", "-fsSL", "--retry", "3", "--retry-delay", "2", "-A", USER_AGENT]
    if resumable:
        cmd.extend(["-C", "-"])
    cmd.extend(["-o", str(part), url])

    r = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if r.returncode == 0 and part.exists() and part.stat().st_size >= min_bytes:
        part.replace(dst)
        return {"status": "DOWNLOADED", "bytes": int(dst.stat().st_size)}
    if not resumable and part.exists():
        part.unlink(missing_ok=True)
    return {"status": "ERROR", "detail": (r.stderr or "").strip()[:160]}


def hydrate_profile1(
    cache_dir: Path,
    max_workers: int = 2,
    downloads: Optional[Dict[str, str]] = None,
) -> Dict[str, Dict[str, Any]]:
    """Idempotently hydrate Profile-1 GEO/ENA/DepMap caches with atomic `.part` staging."""
    reg = downloads if downloads is not None else PROFILE1_DOWNLOADS
    cache_dir.mkdir(parents=True, exist_ok=True)

    def _one(item: Tuple[str, str]) -> Tuple[str, Dict[str, Any]]:
        fname, url = item
        return fname, _download_atomic_resumable(cache_dir / fname, url, min_bytes=100, resumable=False)

    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
        return dict(ex.map(_one, reg.items()))


def _finite_bh_fdr(pvals: Iterable[Any]) -> List[Optional[float]]:
    """Compute BH-FDR strictly across finite p-values without imputing missing tests as 1.0."""
    arr = pd.to_numeric(pd.Series(list(pvals)), errors="coerce").to_numpy(dtype=float)
    finite_mask = np.isfinite(arr)
    out: List[Optional[float]] = [None] * len(arr)
    if int(finite_mask.sum()) == 0:
        return out
    q_finite = bh_fdr(arr[finite_mask])
    finite_indices = np.flatnonzero(finite_mask)
    for idx, qv in zip(finite_indices, q_finite):
        out[int(idx)] = float(qv)
    return out


def _is_true_lof(series: pd.Series) -> pd.Series:
    """Chunk-safe boolean/string parser for DepMap `LikelyLoF` flags."""
    return series.astype(str).str.strip().str.lower() == "true"


def run_stage2_depmap_crispr(
    eff_path: Path,
    mut_path: Path,
    mod_path: Path,
    out_csv: Optional[Path] = None,
    target_genes: Tuple[str, ...] = TARGET_REPAIR_GENES,
    chunksize: int = 100_000,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Run live Stage-2 109AvF DepMap 24Q4 Chronos CRISPR BRCA1 synthetic-lethality audit."""
    mod = pd.read_csv(mod_path, low_memory=False)
    lin_col = "OncotreeLineage" if "OncotreeLineage" in mod.columns else mod.columns[5]
    bo_models = mod[mod[lin_col].isin(["Breast", "Ovary/Fallopian Tube"])][["ModelID", lin_col]].copy()

    brca1_mut_ids: set[str] = set()
    brca2_mut_ids: set[str] = set()
    for chunk in pd.read_csv(
        mut_path,
        usecols=["ModelID", "HugoSymbol", "LikelyLoF"],
        chunksize=chunksize,
        low_memory=False,
    ):
        lof_mask = _is_true_lof(chunk["LikelyLoF"])
        sub_b1 = chunk[(chunk["HugoSymbol"] == "BRCA1") & lof_mask]
        sub_b2 = chunk[(chunk["HugoSymbol"] == "BRCA2") & lof_mask]
        brca1_mut_ids.update(sub_b1["ModelID"].dropna().astype(str))
        brca2_mut_ids.update(sub_b2["ModelID"].dropna().astype(str))

    target_set = {g.upper() for g in target_genes}
    hdr = pd.read_csv(eff_path, nrows=0).columns.tolist()
    id_col = hdr[0]
    keep_cols = [id_col] + [c for c in hdr[1:] if c.split(" ")[0].upper() in target_set]
    eff = pd.read_csv(eff_path, usecols=keep_cols, low_memory=False).rename(columns={id_col: "ModelID"})

    merged = bo_models.merge(eff, on="ModelID", how="inner")
    merged["BRCA1_LoF"] = merged["ModelID"].astype(str).isin(brca1_mut_ids)
    merged["BRCA_Prof"] = (~merged["ModelID"].astype(str).isin(brca1_mut_ids)) & (
        ~merged["ModelID"].astype(str).isin(brca2_mut_ids)
    )

    s2_rows: List[Dict[str, Any]] = []
    for lineage in ("Breast", "Ovary/Fallopian Tube"):
        sub = merged[merged[lin_col] == lineage]
        for col in keep_cols[1:]:
            gname = col.split(" ")[0].upper()
            ef = hedges_g_ci(
                sub.loc[sub["BRCA1_LoF"], col].to_numpy(),
                sub.loc[sub["BRCA_Prof"], col].to_numpy(),
            )
            s2_rows.append({
                "lineage": lineage,
                "gene": gname,
                "n_brca1_lof": ef["n1"],
                "n_proficient": ef["n0"],
                "chronos_hedges_g": ef["g"],
                "ci_lo": ef["ci_lo"],
                "ci_hi": ef["ci_hi"],
                "p_welch": ef["p_welch"],
            })

    s2_df = pd.DataFrame(s2_rows)
    if len(s2_df) > 0:
        s2_df["fdr"] = _finite_bh_fdr(s2_df["p_welch"].tolist())
        n_fdr05 = int(pd.to_numeric(s2_df["fdr"], errors="coerce").lt(0.05).sum())
        n_finite = int(pd.to_numeric(s2_df["p_welch"], errors="coerce").notna().sum())
    else:
        s2_df["fdr"] = pd.Series(dtype=float)
        n_fdr05 = 0
        n_finite = 0

    if out_csv is not None:
        out_csv.parent.mkdir(parents=True, exist_ok=True)
        s2_df.to_csv(out_csv, index=False)

    summary = {
        "n_breast_ovary_crispr_models": int(len(merged)),
        "n_brca1_lof_models": int(merged["BRCA1_LoF"].sum()),
        "n_finite_tests": n_finite,
        "n_fdr05_dependencies": n_fdr05,
        "fdr_missing_imputed_as_one": False,
        "table_csv": str(out_csv.name) if out_csv is not None else None,
    }
    return s2_df, summary


def inspect_gse136125_tar(tar_path: Path) -> List[str]:
    """Return archive member names from `GSE136125_RAW.tar` without extracting untrusted paths."""
    with tarfile.open(tar_path, "r") as tf:
        return tf.getnames()


def run_stage2_hydration(
    paths: Optional[Paths109A] = None,
    enable_downloads: bool = False,
    in_colab: bool = False,
) -> Dict[str, Any]:
    """Execute turnkey Stage-2 heavy archive hydration & live DepMap/GSE136125 re-analysis."""
    p = paths if paths is not None else Paths109A.discover(create_dirs=True)
    report: Dict[str, Any] = {
        "enabled": bool(enable_downloads),
        "in_colab": bool(in_colab),
        "downloads": {},
        "stage2_109AvF_depmap_crispr": None,
        "stage2_109AvC_gse136125_tar_members": None,
    }
    if not enable_downloads:
        return report

    stage2_dir = p.cache_dir / "stage2_heavy"
    stage2_dir.mkdir(parents=True, exist_ok=True)
    report["free_gb"] = round(shutil.disk_usage(stage2_dir).free / 1e9, 2)

    for fname, url in STAGE2_DIRECT_FILES.items():
        res = _download_atomic_resumable(stage2_dir / fname, url, min_bytes=1_000_000, resumable=True)
        if "bytes" in res:
            res["mb"] = round(res["bytes"] / 1e6, 2)
        report["downloads"][fname] = res

    eff_path = stage2_dir / "DepMap24Q4_CRISPRGeneEffect.csv"
    mut_path = stage2_dir / "DepMap24Q4_OmicsSomaticMutations.csv"
    mod_path = p.cache_dir / "DepMap24Q4_Model.csv"
    if eff_path.exists() and mut_path.exists() and mod_path.exists():
        _, s2_summary = run_stage2_depmap_crispr(
            eff_path=eff_path,
            mut_path=mut_path,
            mod_path=mod_path,
            out_csv=p.tables_dir / "109AvF_stage2_depmap_crispr.csv",
        )
        s2_summary["table_csv"] = "tables/109AvF_stage2_depmap_crispr.csv"
        report["stage2_109AvF_depmap_crispr"] = s2_summary

    tar136 = stage2_dir / "GSE136125_RAW.tar"
    if tar136.exists():
        report["stage2_109AvC_gse136125_tar_members"] = inspect_gse136125_tar(tar136)

    write_strict_json(p.out_dir / "109A_STAGE2_HYDRATION_REPORT.json", report)
    return report
