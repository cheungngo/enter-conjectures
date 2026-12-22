#!/usr/bin/env python3
"""
Download & extract compact module/anchor/clinical parquet caches for:
- TCGA-BRCA PanCancer 2018 (cBioPortal)
- METABRIC (cBioPortal)
- CPTAC-BRCA 2020 (cBioPortal)
- SCAN-B GSE96058 (3273 tumors + 136 technical replicates + series matrix clinical)
- GSE113957 (Human dermal fibroblast ageing FPKM + series matrix metadata)
- AnAge (HAGR species longevity database)
- MitoCarta 3.0
Deletes raw tarballs/large gzips after compact parquet extraction to stay within sandbox disk budget.
"""
from __future__ import annotations

import gzip
import io
import json
import re
import shutil
import tarfile
import zipfile
from pathlib import Path
from typing import Dict, List, Set

import numpy as np
import pandas as pd

from enter_conjectures.suite_084d.enter_084d_common import (
    CACHE_DIR,
    CONFOUNDER_MODULES,
    MODULES_24,
    PAM50_CORE_GENES,
    PHARMACOLOGICAL_ANCHORS,
    RESULTS_DIR,
    download_public_file,
    ensure_dirs,
    score_modules_z,
    sha256_file,
    write_json_strict,
)

ALL_TARGET_GENES: Set[str] = set(PAM50_CORE_GENES)
for _m in MODULES_24.values():
    ALL_TARGET_GENES.update(g.upper() for g in _m["genes"])
for _gs in PHARMACOLOGICAL_ANCHORS.values():
    ALL_TARGET_GENES.update(g.upper() for g in _gs)
for _gs in CONFOUNDER_MODULES.values():
    ALL_TARGET_GENES.update(g.upper() for g in _gs)
ALL_TARGET_GENES.update(["TP53", "PIK3CA", "MYC", "CDKN2A", "LMNA", "GATA3", "FOXA1", "KRT5", "ESR1", "ERBB2", "PGR", "MKI67"])


def _read_cbioportal_member(tar_path: Path, member_suffix: str) -> pd.DataFrame:
    with tarfile.open(tar_path, "r:gz") as tf:
        matches = [m for m in tf.getmembers() if m.name.endswith(member_suffix)]
        if not matches:
            return pd.DataFrame()
        f = tf.extractfile(matches[0])
        if f is None:
            return pd.DataFrame()
        return pd.read_csv(f, sep="\t", comment="#", low_memory=False)


def process_tcga() -> Dict:
    url = "https://datahub.assets.cbioportal.org/brca_tcga_pan_can_atlas_2018.tar.gz"
    tar_p = CACHE_DIR / "brca_tcga_pan_can_atlas_2018.tar.gz"
    info = download_public_file(url, tar_p, timeout=180)
    if not info["ok"]:
        return info
    sha = sha256_file(tar_p)
    expr = _read_cbioportal_member(tar_p, "data_mrna_seq_v2_rsem.txt")
    cna = _read_cbioportal_member(tar_p, "data_cna.txt")
    meth = _read_cbioportal_member(tar_p, "data_methylation_hm27_hm450_merged.txt")
    clin_p = _read_cbioportal_member(tar_p, "data_clinical_patient.txt")
    clin_s = _read_cbioportal_member(tar_p, "data_clinical_sample.txt")

    # Format expression (genes x samples)
    sym_col = "Hugo_Symbol"
    expr = expr.dropna(subset=[sym_col]).drop_duplicates(subset=[sym_col]).set_index(sym_col)
    samp_cols = [c for c in expr.columns if c.startswith("TCGA-")]
    expr_mat = np.log2(expr[samp_cols].apply(pd.to_numeric, errors="coerce").clip(lower=0) + 1.0)
    expr_mat.index = expr_mat.index.astype(str).str.upper()

    # Score modules + confounders
    mod_df = score_modules_z(expr_mat, MODULES_24)
    mod_nopam = score_modules_z(expr_mat, MODULES_24, exclude_genes=PAM50_CORE_GENES | set(CONFOUNDER_MODULES["Proliferation"]))
    conf_df = score_modules_z(expr_mat, CONFOUNDER_MODULES)
    anchor_expr = expr_mat.loc[expr_mat.index.intersection(ALL_TARGET_GENES)].T

    # Clinical merge
    clin_s["PATIENT_ID"] = clin_s["PATIENT_ID"].astype(str)
    clin_p["PATIENT_ID"] = clin_p["PATIENT_ID"].astype(str)
    clin = clin_s.merge(clin_p, on="PATIENT_ID", how="left", suffixes=("", "_pat")).set_index("SAMPLE_ID")
    comm = mod_df.index.intersection(clin.index)

    out_dir = CACHE_DIR / "tcga"
    out_dir.mkdir(parents=True, exist_ok=True)
    mod_df.loc[comm].to_parquet(out_dir / "modules.parquet")
    mod_nopam.loc[comm].to_parquet(out_dir / "modules_nopam50.parquet")
    conf_df.loc[comm].to_parquet(out_dir / "confounders.parquet")
    anchor_expr.loc[comm].to_parquet(out_dir / "anchors_expr.parquet")
    clin.loc[comm].to_parquet(out_dir / "clinical.parquet")

    # CNA for target genes
    if not cna.empty and "Hugo_Symbol" in cna.columns:
        cna = cna.dropna(subset=["Hugo_Symbol"]).drop_duplicates(subset=["Hugo_Symbol"]).set_index("Hugo_Symbol")
        cna.index = cna.index.astype(str).str.upper()
        cna_sub = cna.loc[cna.index.intersection(ALL_TARGET_GENES), [c for c in cna.columns if c.startswith("TCGA-")]].T
        cna_sub.to_parquet(out_dir / "anchors_cna.parquet")
    # Methylation for target genes
    if not meth.empty and "NAME" in meth.columns or "Hugo_Symbol" in meth.columns:
        gcol = "Hugo_Symbol" if "Hugo_Symbol" in meth.columns else "NAME"
        meth = meth.dropna(subset=[gcol]).drop_duplicates(subset=[gcol]).set_index(gcol)
        meth.index = meth.index.astype(str).str.upper()
        mcols = [c for c in meth.columns if c.startswith("TCGA-")]
        meth_sub = meth.loc[meth.index.intersection(ALL_TARGET_GENES), mcols].apply(pd.to_numeric, errors="coerce").T
        meth_sub.to_parquet(out_dir / "anchors_meth.parquet")

    tar_p.unlink(missing_ok=True)
    return {"id": "TCGA_BRCA_PanCan", "url": url, "sha256": sha, "n_samples": int(len(comm)), "ok": True}


def process_metabric() -> Dict:
    url = "https://datahub.assets.cbioportal.org/brca_metabric.tar.gz"
    tar_p = CACHE_DIR / "brca_metabric.tar.gz"
    info = download_public_file(url, tar_p, timeout=180)
    if not info["ok"]:
        return info
    sha = sha256_file(tar_p)
    expr = _read_cbioportal_member(tar_p, "data_mrna_illumina_microarray.txt")
    cna = _read_cbioportal_member(tar_p, "data_cna.txt")
    clin_p = _read_cbioportal_member(tar_p, "data_clinical_patient.txt")
    clin_s = _read_cbioportal_member(tar_p, "data_clinical_sample.txt")

    expr = expr.dropna(subset=["Hugo_Symbol"]).drop_duplicates(subset=["Hugo_Symbol"]).set_index("Hugo_Symbol")
    samp_cols = [c for c in expr.columns if c not in ("Entrez_Gene_Id",)]
    expr_mat = expr[samp_cols].apply(pd.to_numeric, errors="coerce")
    expr_mat.index = expr_mat.index.astype(str).str.upper()

    mod_df = score_modules_z(expr_mat, MODULES_24)
    mod_nopam = score_modules_z(expr_mat, MODULES_24, exclude_genes=PAM50_CORE_GENES | set(CONFOUNDER_MODULES["Proliferation"]))
    conf_df = score_modules_z(expr_mat, CONFOUNDER_MODULES)
    anchor_expr = expr_mat.loc[expr_mat.index.intersection(ALL_TARGET_GENES)].T

    clin = clin_s.merge(clin_p, on="PATIENT_ID", how="left", suffixes=("", "_pat")).set_index("SAMPLE_ID")
    comm = mod_df.index.intersection(clin.index)

    out_dir = CACHE_DIR / "metabric"
    out_dir.mkdir(parents=True, exist_ok=True)
    mod_df.loc[comm].to_parquet(out_dir / "modules.parquet")
    mod_nopam.loc[comm].to_parquet(out_dir / "modules_nopam50.parquet")
    conf_df.loc[comm].to_parquet(out_dir / "confounders.parquet")
    anchor_expr.loc[comm].to_parquet(out_dir / "anchors_expr.parquet")
    clin.loc[comm].to_parquet(out_dir / "clinical.parquet")

    if not cna.empty and "Hugo_Symbol" in cna.columns:
        cna = cna.dropna(subset=["Hugo_Symbol"]).drop_duplicates(subset=["Hugo_Symbol"]).set_index("Hugo_Symbol")
        cna.index = cna.index.astype(str).str.upper()
        cna_cols = [c for c in cna.columns if c in comm]
        cna.loc[cna.index.intersection(ALL_TARGET_GENES), cna_cols].T.to_parquet(out_dir / "anchors_cna.parquet")

    tar_p.unlink(missing_ok=True)
    return {"id": "METABRIC", "url": url, "sha256": sha, "n_samples": int(len(comm)), "ok": True}


def process_cptac() -> Dict:
    url = "https://datahub.assets.cbioportal.org/brca_cptac_2020.tar.gz"
    tar_p = CACHE_DIR / "brca_cptac_2020.tar.gz"
    info = download_public_file(url, tar_p, timeout=180)
    if not info["ok"]:
        return info
    sha = sha256_file(tar_p)
    mrna = _read_cbioportal_member(tar_p, "data_mrna_seq_fpkm.txt")
    prot = _read_cbioportal_member(tar_p, "data_protein_quantification.txt")
    phos = _read_cbioportal_member(tar_p, "data_phosphoprotein_quantification.txt")
    clin_s = _read_cbioportal_member(tar_p, "data_clinical_sample.txt")
    clin_p = _read_cbioportal_member(tar_p, "data_clinical_patient.txt")

    out_dir = CACHE_DIR / "cptac"
    out_dir.mkdir(parents=True, exist_ok=True)

    # mRNA
    gcol = "Hugo_Symbol" if "Hugo_Symbol" in mrna.columns else mrna.columns[0]
    mrna = mrna.dropna(subset=[gcol]).drop_duplicates(subset=[gcol]).set_index(gcol)
    mcols = [c for c in mrna.columns if c not in ("Entrez_Gene_Id",)]
    mrna_mat = np.log2(mrna[mcols].apply(pd.to_numeric, errors="coerce").clip(lower=0) + 1.0)
    mrna_mat.index = mrna_mat.index.astype(str).str.upper()

    # Protein
    pcol = "Composite.Element.REF" if "Composite.Element.REF" in prot.columns else prot.columns[0]
    prot["GENE"] = prot[pcol].astype(str).str.split("|").str[0].str.upper()
    pcols = [c for c in prot.columns if c not in (pcol, "GENE")]
    prot_mat = prot.groupby("GENE")[pcols].apply(lambda d: d.apply(pd.to_numeric, errors="coerce").mean())

    # Phospho (keep gene-level summary for target genes)
    if not phos.empty:
        phcol = phos.columns[0]
        phos["GENE"] = phos[phcol].astype(str).str.split("|").str[0].str.upper()
        phos_sub = phos[phos["GENE"].isin(ALL_TARGET_GENES)]
        ph_samps = [c for c in phos.columns if c not in (phcol, "GENE")]
        phos_gene = phos_sub.groupby("GENE")[ph_samps].apply(lambda d: d.apply(pd.to_numeric, errors="coerce").mean())
        phos_gene.T.to_parquet(out_dir / "anchors_phospho.parquet")

    score_modules_z(mrna_mat, MODULES_24).to_parquet(out_dir / "modules_mrna.parquet")
    score_modules_z(prot_mat, MODULES_24).to_parquet(out_dir / "modules_protein.parquet")
    score_modules_z(mrna_mat, CONFOUNDER_MODULES).to_parquet(out_dir / "confounders_mrna.parquet")
    mrna_mat.loc[mrna_mat.index.intersection(ALL_TARGET_GENES)].T.to_parquet(out_dir / "anchors_mrna.parquet")
    prot_mat.loc[prot_mat.index.intersection(ALL_TARGET_GENES)].T.to_parquet(out_dir / "anchors_protein.parquet")

    clin = clin_s.merge(clin_p, on="PATIENT_ID", how="left", suffixes=("", "_pat")).set_index("SAMPLE_ID")
    clin.to_parquet(out_dir / "clinical.parquet")

    tar_p.unlink(missing_ok=True)
    return {"id": "CPTAC_BRCA_2020", "url": url, "sha256": sha, "n_samples": int(len(clin)), "ok": True}


def process_scanb() -> Dict:
    expr_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96058/suppl/GSE96058_gene_expression_3273_samples_and_136_replicates_transformed.csv.gz"
    mat_urls = [
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96058/matrix/GSE96058-GPL11154_series_matrix.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96058/matrix/GSE96058-GPL18573_series_matrix.txt.gz",
    ]
    expr_p = CACHE_DIR / "GSE96058_expr.csv.gz"
    info = download_public_file(expr_url, expr_p, timeout=240)
    if not info["ok"]:
        return info
    sha = sha256_file(expr_p)

    # Parse clinical from both GPL series matrix files
    clin_rows = []
    for i, murl in enumerate(mat_urls):
        mp = CACHE_DIR / f"GSE96058_mat_{i}.txt.gz"
        minfo = download_public_file(murl, mp, timeout=120)
        if not minfo["ok"]:
            continue
        titles, gsms, chars = [], [], {}
        with gzip.open(mp, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("!Sample_title"):
                    titles = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                elif line.startswith("!Sample_geo_accession"):
                    gsms = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                elif line.startswith("!Sample_characteristics_ch1"):
                    vals = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                    key = vals[0].split(":")[0].strip().lower() if vals and ":" in vals[0] else f"char_{len(chars)}"
                    # Avoid overwriting duplicate key names
                    base_k = key
                    k_idx = 1
                    while key in chars:
                        key = f"{base_k}_{k_idx}"
                        k_idx += 1
                    chars[key] = [v.split(":", 1)[1].strip() if ":" in v else v for v in vals]
                elif line.startswith("!series_matrix_table_begin"):
                    break
        for j, t in enumerate(titles):
            row = {"SAMPLE_ID": t, "GSM": gsms[j] if j < len(gsms) else ""}
            for k, vlist in chars.items():
                if j < len(vlist):
                    row[k] = vlist[j]
            clin_rows.append(row)
        mp.unlink(missing_ok=True)
    clin_df = pd.DataFrame(clin_rows).drop_duplicates(subset=["SAMPLE_ID"]).set_index("SAMPLE_ID")

    # Stream expression file keeping only ALL_TARGET_GENES to keep memory tiny!
    kept_rows = {}
    with gzip.open(expr_p, "rt", encoding="utf-8", errors="replace") as fh:
        header = [x.strip('"') for x in fh.readline().rstrip("\n").split(",")]
        samp_ids = header[1:]
        for line in fh:
            first_comma = line.find(",")
            gene = line[:first_comma].strip('"').upper()
            if gene in ALL_TARGET_GENES:
                vals = np.fromstring(line[first_comma + 1 :], sep=",")
                if len(vals) == len(samp_ids):
                    kept_rows[gene] = vals
    expr_mat = pd.DataFrame(kept_rows, index=samp_ids).T

    # Separate primary tumors (F1..F3273) from technical replicates (F*repl)
    is_repl = expr_mat.columns.str.contains("repl", case=False)
    expr_primary = expr_mat.loc[:, ~is_repl]
    expr_repl = expr_mat.loc[:, is_repl]

    mod_prim = score_modules_z(expr_primary, MODULES_24)
    mod_nopam = score_modules_z(expr_primary, MODULES_24, exclude_genes=PAM50_CORE_GENES | set(CONFOUNDER_MODULES["Proliferation"]))
    conf_prim = score_modules_z(expr_primary, CONFOUNDER_MODULES)
    mod_all = score_modules_z(expr_mat, MODULES_24)

    out_dir = CACHE_DIR / "scanb"
    out_dir.mkdir(parents=True, exist_ok=True)
    mod_prim.to_parquet(out_dir / "modules.parquet")
    mod_nopam.to_parquet(out_dir / "modules_nopam50.parquet")
    conf_prim.to_parquet(out_dir / "confounders.parquet")
    expr_primary.T.to_parquet(out_dir / "anchors_expr.parquet")
    mod_all.loc[expr_repl.columns].to_parquet(out_dir / "modules_replicates.parquet")
    mod_all.to_parquet(out_dir / "modules_with_replicates.parquet")
    clin_df.to_parquet(out_dir / "clinical.parquet")

    expr_p.unlink(missing_ok=True)
    return {
        "id": "SCANB_GSE96058",
        "url": expr_url,
        "sha256": sha,
        "n_primary_tumors": int(expr_primary.shape[1]),
        "n_technical_replicates": int(expr_repl.shape[1]),
        "n_genes_matched": int(expr_mat.shape[0]),
        "ok": True,
    }


def process_gse113957_and_anage() -> Dict:
    # 1. GSE113957 FPKM + series matrix
    fpkm_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113957/suppl/GSE113957_fpkm.txt.gz"
    mat_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113957/matrix/GSE113957_series_matrix.txt.gz"
    fpkm_p = CACHE_DIR / "GSE113957_fpkm.txt.gz"
    mat_p = CACHE_DIR / "GSE113957_series_matrix.txt.gz"
    i1 = download_public_file(fpkm_url, fpkm_p, timeout=120)
    i2 = download_public_file(mat_url, mat_p, timeout=120)
    sha = sha256_file(fpkm_p) if i1["ok"] else None

    # 2. AnAge & MitoCarta
    anage_url = "https://genomics.senescence.info/species/dataset.zip"
    mito_url = "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx"
    anage_p = CACHE_DIR / "anage_dataset.zip"
    mito_p = CACHE_DIR / "Human.MitoPathways3.0.gmx"
    ia = download_public_file(anage_url, anage_p, timeout=60)
    im = download_public_file(mito_url, mito_p, timeout=60)

    return {
        "GSE113957_fpkm": {"url": fpkm_url, "sha256": sha, "ok": i1["ok"]},
        "GSE113957_matrix": {"url": mat_url, "ok": i2["ok"]},
        "AnAge": {"url": anage_url, "ok": ia["ok"]},
        "MitoCarta3": {"url": mito_url, "ok": im["ok"]},
    }


if __name__ == "__main__":
    ensure_dirs()
    manifest = {}
    for name, fn in [
        ("TCGA", process_tcga),
        ("METABRIC", process_metabric),
        ("CPTAC", process_cptac),
        ("SCANB", process_scanb),
        ("AGEING_REFS", process_gse113957_and_anage),
    ]:
        print(f"=== Staging {name} ===", flush=True)
        manifest[name] = fn()
        print("  Result:", manifest[name], flush=True)
    write_json_strict(RESULTS_DIR / "bulk_ageing_staging_manifest.json", manifest)
