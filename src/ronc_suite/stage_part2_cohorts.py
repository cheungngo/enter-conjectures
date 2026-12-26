#!/usr/bin/env python3
"""
Phase 2 Live Open-Access Cohort Staging for Suite rOnc_R1:
- NCBI Homo_sapiens.gene_info.gz (authoritative Entrez <-> Ensembl <-> HGNC Symbol crosswalk)
- UCSC Xena PanCanAtlas Survival (TCGA-CDR) + 9 TCGA HiSeqV2 RNA-seq cohorts + COADREAD clinical
- cBioPortal REST API (prad_su2c_2019 Metastatic CRPC / NEPC mRNA + RB1/TP53 CNA + NEPC scores)
- CPTAC Pan-Cancer Open Proteomics (Zenodo 8034305: ESTIMATE purity, clinical, 6 MS proteomics cohorts)
- 6 Open ICB Cohorts (IMvigor210, GSE78220, GSE91061, GSE135222, GSE176307, GSE165252) + GSE120575 scRNA
- Targeted Resistance, EOCRC, Liquid Biopsy cfDNA & Supportive/Toxicity GEO Cohorts
"""
from __future__ import annotations

import csv
import gzip
import io
import json
import math
import re
import subprocess
import tarfile
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd

from ronc_suite.core_io import (
    COMPLEX_V_LEGACY_MAP,
    ENTER_ONC_MODULES,
    USER_AGENT,
    all_core_symbols,
    compute_module_score,
    curl4_download,
    curl4_json,
    parse_geo_series_matrix_meta,
    resolve_paths,
    write_clean_csv,
    write_strict_json,
)


def load_universe_and_ncbi_map(api_dir: Path) -> Tuple[Set[str], Dict[str, str], Dict[str, str]]:
    gtex_t = pd.read_csv(api_dir / "gtex_v8_54tissue_targets.csv")
    gtex_c = pd.read_csv(api_dir / "gtex_v8_500_decile_controls.csv")
    ont = json.loads((api_dir / "ronc_ontology_ensembl.json").read_text())
    mito = json.loads((api_dir / "mitocarta3_pathways.json").read_text())

    universe = (
        all_core_symbols()
        | set(mito.get("OXPHOS", []))
        | set(gtex_t["gene_symbol"].astype(str).str.upper())
        | set(gtex_c["gene_symbol"].astype(str).str.upper())
    )

    map_cache = api_dir / "ncbi_gene_crosswalk.json"
    if map_cache.exists():
        cw = json.loads(map_cache.read_text())
        return universe, cw["entrez_to_sym"], cw["ensg_to_sym"]

    entrez_to_sym: Dict[str, str] = {}
    ensg_to_sym: Dict[str, str] = {}
    for _, r in pd.concat([gtex_t[["ensembl_id", "gene_symbol"]], gtex_c[["ensembl_id", "gene_symbol"]]]).iterrows():
        ensg_to_sym[str(r["ensembl_id"]).split(".")[0]] = str(r["gene_symbol"]).upper()
    for sym, info in ont.get("ensembl_grch38", {}).items():
        if info.get("ensembl_id"):
            ensg_to_sym[str(info["ensembl_id"]).split(".")[0]] = sym.upper()

    gi_gz = api_dir / "Homo_sapiens.gene_info.gz"
    if curl4_download("https://ftp.ncbi.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz", gi_gz, timeout=90):
        with gzip.open(gi_gz, "rt", errors="replace") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                toks = line.rstrip("\r\n").split("\t")
                if len(toks) < 6 or toks[0] != "9606":
                    continue
                gid = toks[1].strip()
                sym = toks[2].strip().upper()
                if sym in COMPLEX_V_LEGACY_MAP.values():
                    rev = {v: k for k, v in COMPLEX_V_LEGACY_MAP.items()}
                    sym = rev.get(sym, sym)
                if sym in universe:
                    entrez_to_sym[gid] = sym
                    dbx = toks[5]
                    m_ens = re.search(r"Ensembl:(ENSG[0-9]+)", dbx)
                    if m_ens:
                        ensg_to_sym[m_ens.group(1)] = sym
        gi_gz.unlink(missing_ok=True)
    write_strict_json(map_cache, {"entrez_to_sym": entrez_to_sym, "ensg_to_sym": ensg_to_sym})
    print(f"  [OK] NCBI crosswalk: {len(entrez_to_sym)} Entrez IDs, {len(ensg_to_sym)} Ensembl IDs for {len(universe)} universe genes")
    return universe, entrez_to_sym, ensg_to_sym


def normalize_sym(raw: str, universe: Set[str]) -> Optional[str]:
    s = raw.strip().strip('"').upper()
    if s in universe:
        return s
    rev = {v: k for k, v in COMPLEX_V_LEGACY_MAP.items()}
    if s in rev and rev[s] in universe:
        return rev[s]
    return None


def stage_tcga_xena_and_cptac(cache_dir: Path, universe: Set[str], ensg_to_sym: Dict[str, str]) -> None:
    tcga_dir = cache_dir / "tcga_xena"
    tcga_dir.mkdir(parents=True, exist_ok=True)

    # 1. TCGA-CDR PanCanAtlas Survival
    cdr_p = tcga_dir / "TCGA_CDR_survival.tsv"
    curl4_download(
        "https://pancanatlas.xenahubs.net/download/Survival_SupplementalTable_S1_20171025_xena_sp",
        cdr_p, timeout=90,
    )
    # COADREAD clinical phenotype (MSI, anatomic site)
    coad_clin = tcga_dir / "COADREAD_clinicalMatrix.tsv"
    curl4_download(
        "https://tcga.xenahubs.net/download/TCGA.COADREAD.sampleMap/COADREAD_clinicalMatrix",
        coad_clin, timeout=60,
    )

    # 9 TCGA HiSeqV2 expression cohorts -> subset immediately to universe genes
    cohorts = ["BRCA", "COADREAD", "LUAD", "PRAD", "GBMLGG", "OV", "PAAD", "LAML", "SKCM"]
    for coh in cohorts:
        out_csv = tcga_dir / f"TCGA_{coh}_universe_expr.csv.gz"
        if out_csv.exists():
            continue
        tmp_gz = tcga_dir / f"_tmp_{coh}.gz"
        ok = curl4_download(f"https://tcga.xenahubs.net/download/TCGA.{coh}.sampleMap/HiSeqV2.gz", tmp_gz, timeout=120)
        if not ok:
            continue
        rows = {}
        samples: List[str] = []
        with gzip.open(tmp_gz, "rt", errors="replace") as fh:
            samples = fh.readline().rstrip("\r\n").split("\t")[1:]
            for line in fh:
                toks = line.rstrip("\r\n").split("\t")
                sym = normalize_sym(toks[0], universe)
                if sym and len(toks) == len(samples) + 1:
                    rows[sym] = [float(x) if x not in {"", "NA", "NaN"} else np.nan for x in toks[1:]]
        tmp_gz.unlink(missing_ok=True)
        df_c = pd.DataFrame.from_dict(rows, orient="index", columns=samples)
        df_c.index.name = "gene_symbol"
        df_c.to_csv(out_csv, compression="gzip")
        print(f"  [OK] UCSC Xena TCGA-{coh}: {df_c.shape[0]} genes x {df_c.shape[1]} samples")

    # 2. CPTAC Pan-Cancer Open Proteomics (Zenodo 8034305)
    cptac_dir = cache_dir / "cptac"
    cptac_dir.mkdir(parents=True, exist_ok=True)
    curl4_download(
        "https://zenodo.org/records/8034305/files/washu-all_cancers-tumor_purity-CPTAC_pancan_RNA_tumor_purity_ESTIMATE_WashU.tsv.gz?download=1",
        cptac_dir / "cptac_purity_estimate.tsv.gz", timeout=60,
    )
    curl4_download(
        "https://zenodo.org/records/8034305/files/mssm-all_cancers-clinical-clinical_Pan-cancer.May2022.tsv.gz?download=1",
        cptac_dir / "cptac_clinical_pancan.tsv.gz", timeout=60,
    )
    for cancer in ["brca", "coad", "gbm", "luad", "ov", "pdac"]:
        out_p = cptac_dir / f"cptac_{cancer}_universe_prot.csv.gz"
        if out_p.exists():
            continue
        tmp_p = cptac_dir / f"_tmp_{cancer}_prot.tsv.gz"
        u_z = f"https://zenodo.org/records/8034305/files/umich-{cancer}-proteomics-Report_abundance_groupby=protein_protNorm=MD_gu=2.tsv.gz?download=1"
        if not curl4_download(u_z, tmp_p, timeout=120):
            continue
        prot_rows: Dict[str, np.ndarray] = {}
        samp_cols: List[str] = []
        with gzip.open(tmp_p, "rt", errors="replace") as fh:
            hdr = fh.readline().rstrip("\r\n").split("\t")
            samp_cols = hdr[5:]
            for line in fh:
                toks = line.rstrip("\r\n").split("\t")
                if len(toks) < 6:
                    continue
                idx_parts = toks[0].split("|")
                cand_sym = idx_parts[-2].upper() if len(idx_parts) >= 2 else ""
                ensg_key = toks[2].split(".")[0]
                sym = normalize_sym(cand_sym, universe) or ensg_to_sym.get(ensg_key)
                if not sym:
                    continue
                ref_int = float(toks[4]) if toks[4] not in {"", "NA", "NaN"} else 0.0
                vals = np.array([float(x) - ref_int if x not in {"", "NA", "NaN"} else np.nan for x in toks[5:len(samp_cols) + 5]], dtype=np.float64)
                if sym not in prot_rows or np.isfinite(vals).sum() > np.isfinite(prot_rows[sym]).sum():
                    prot_rows[sym] = vals
        tmp_p.unlink(missing_ok=True)
        df_pr = pd.DataFrame.from_dict(prot_rows, orient="index", columns=samp_cols)
        df_pr.index.name = "gene_symbol"
        df_pr.to_csv(out_p, compression="gzip")
        print(f"  [OK] CPTAC-{cancer.upper()} MS Proteomics: {df_pr.shape[0]} proteins x {df_pr.shape[1]} tumors")

    # 3. cBioPortal REST API: prad_su2c_2019 (Metastatic CRPC / NEPC)
    cbio_dir = cache_dir / "cbioportal"
    cbio_dir.mkdir(parents=True, exist_ok=True)
    if not (cbio_dir / "prad_su2c_2019_expr.csv").exists():
        clin_js = curl4_json("https://www.cbioportal.org/api/studies/prad_su2c_2019/clinical-data?clinicalDataType=SAMPLE&projection=SUMMARY", timeout=40)
        if isinstance(clin_js, list) and clin_js:
            clin_piv: Dict[str, Dict[str, Any]] = {}
            for item in clin_js:
                sid = str(item.get("sampleId", ""))
                clin_piv.setdefault(sid, {"sampleId": sid, "patientId": item.get("patientId", "")})[str(item.get("clinicalAttributeId"))] = item.get("value")
            write_clean_csv(cbio_dir / "prad_su2c_2019_clinical.csv", pd.DataFrame(list(clin_piv.values())))
        # Fetch Entrez IDs for key NEPC/Lamina/ERAD/Prolif genes from cBioPortal genes endpoint
        nepc_syms = sorted(
            set(ENTER_ONC_MODULES["ONC_M17_NEPC_LAMINA_ERAD"])
            | set(ENTER_ONC_MODULES["ONC_M15_SENESCENCE_SASP"])
            | set(ENTER_ONC_MODULES["ONC_M20_PROLIFERATION_CONF"])
            | {"AR", "KLK3", "NKX3-1", "FOXA1", "PTEN", "MYCN", "AURKA"}
        )
        genes_js = curl4_json("https://www.cbioportal.org/api/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", method="POST", payload=nepc_syms, timeout=30)
        e_ids = [int(g["entrezGeneId"]) for g in (genes_js or []) if g.get("entrezGeneId")]
        e_map = {int(g["entrezGeneId"]): str(g["hugoGeneSymbol"]).upper() for g in (genes_js or []) if g.get("entrezGeneId")}
        if e_ids:
            # Fetch mRNA FPKM PolyA
            mrna_js = curl4_json(
                "https://www.cbioportal.org/api/molecular-profiles/prad_su2c_2019_mrna_seq_fpkm_polya/molecular-data/fetch?projection=SUMMARY",
                method="POST",
                payload={"sampleListId": "prad_su2c_2019_rna_seq_mrna", "entrezGeneIds": e_ids},
                timeout=45,
            )
            if not isinstance(mrna_js, list) or not mrna_js:
                # Fallback fetch all samples in study
                samps_js = curl4_json("https://www.cbioportal.org/api/studies/prad_su2c_2019/samples?projection=ID", timeout=25)
                s_ids = [s["sampleId"] for s in (samps_js or [])]
                mrna_js = curl4_json(
                    "https://www.cbioportal.org/api/molecular-profiles/prad_su2c_2019_mrna_seq_fpkm_polya/molecular-data/fetch?projection=SUMMARY",
                    method="POST",
                    payload={"sampleIds": s_ids, "entrezGeneIds": e_ids},
                    timeout=45,
                )
            if isinstance(mrna_js, list) and mrna_js:
                recs_m = [{"gene_symbol": e_map.get(int(x["entrezGeneId"]), str(x["entrezGeneId"])), "sampleId": x["sampleId"], "val": math.log2(max(float(x["value"]), 0.0) + 1.0)} for x in mrna_js if x.get("value") is not None]
                piv_m = pd.DataFrame(recs_m).pivot_table(index="gene_symbol", columns="sampleId", values="val", aggfunc="mean")
                piv_m.to_csv(cbio_dir / "prad_su2c_2019_expr.csv")
            # Fetch GISTIC CNA for RB1 & TP53
            samps_js = curl4_json("https://www.cbioportal.org/api/studies/prad_su2c_2019/samples?projection=ID", timeout=25)
            s_ids = [s["sampleId"] for s in (samps_js or [])]
            rb_tp_ids = [eid for eid, sym in e_map.items() if sym in {"RB1", "TP53", "PTEN", "AR", "MYCN"}]
            if s_ids and rb_tp_ids:
                cna_js = curl4_json(
                    "https://www.cbioportal.org/api/molecular-profiles/prad_su2c_2019_gistic/molecular-data/fetch?projection=SUMMARY",
                    method="POST",
                    payload={"sampleIds": s_ids, "entrezGeneIds": rb_tp_ids},
                    timeout=35,
                )
                if isinstance(cna_js, list) and cna_js:
                    recs_c = [{"gene_symbol": e_map.get(int(x["entrezGeneId"])), "sampleId": x["sampleId"], "cna": int(x["value"])} for x in cna_js if x.get("value") is not None]
                    piv_c = pd.DataFrame(recs_c).pivot_table(index="sampleId", columns="gene_symbol", values="cna", aggfunc="first").reset_index()
                    write_clean_csv(cbio_dir / "prad_su2c_2019_cna.csv", piv_c)
            print(f"  [OK] cBioPortal prad_su2c_2019 NEPC cohort staged")


def download_geo_meta(gse: str, dest_dir: Path) -> pd.DataFrame:
    prefix = gse[:-3] + "nnn"
    sm_gz = dest_dir / f"{gse}_series_matrix.txt.gz"
    ok = curl4_download(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/matrix/{gse}_series_matrix.txt.gz", sm_gz, timeout=60)
    if not ok:
        return pd.DataFrame()
    meta = parse_geo_series_matrix_meta(sm_gz)
    write_clean_csv(dest_dir / f"{gse}_meta.csv", meta)
    sm_gz.unlink(missing_ok=True)
    return meta


def stage_icb_and_geo_cohorts(cache_dir: Path, universe: Set[str], entrez_to_sym: Dict[str, str], ensg_to_sym: Dict[str, str]) -> None:
    geo_dir = cache_dir / "geo_cohorts"
    geo_dir.mkdir(parents=True, exist_ok=True)

    # 1. IMvigor210 (SiYangming/IMvigor210CoreBiologies cds.RData via rdata)
    if not (geo_dir / "IMvigor210_expr.csv.gz").exists():
        rdata_p = geo_dir / "IMvigor210_cds.RData"
        if curl4_download("https://raw.githubusercontent.com/SiYangming/IMvigor210CoreBiologies/master/data/cds.RData", rdata_p, timeout=120):
            try:
                import rdata
                parsed = rdata.parser.parse_file(rdata_p)
                conv = rdata.conversion.convert(parsed)
                cds = conv.get("cds")
                # Extract assayData / counts, fData (entrez/Symbol), pData (clinical)
                ad = getattr(cds, "assayData", None) or (cds.get("assayData") if isinstance(cds, dict) else None)
                counts_obj = ad["counts"] if isinstance(ad, dict) and "counts" in ad else getattr(ad, "counts", None)
                pd_slot = getattr(cds, "phenoData", None)
                fd_slot = getattr(cds, "featureData", None)
                pdata = getattr(pd_slot, "data", None)
                fdata = getattr(fd_slot, "data", None)
                if counts_obj is not None and pdata is not None and fdata is not None:
                    counts_arr = np.asarray(counts_obj, dtype=np.float64)
                    lib_sz = np.maximum(counts_arr.sum(axis=0, keepdims=True), 1.0)
                    log_cpm = np.log2(counts_arr * 1e6 / lib_sz + 1.0)
                    sym_col = next((c for c in fdata.columns if "symbol" in str(c).lower()), fdata.columns[0])
                    syms_raw = fdata[sym_col].astype(str).str.upper().tolist()
                    samps = [str(x) for x in pdata.index]
                    keep_rows = {}
                    for idx_g, sr in enumerate(syms_raw):
                        ns = normalize_sym(sr, universe)
                        if ns:
                            keep_rows[ns] = log_cpm[idx_g]
                    df_imv = pd.DataFrame.from_dict(keep_rows, orient="index", columns=samps)
                    df_imv.index.name = "gene_symbol"
                    df_imv.to_csv(geo_dir / "IMvigor210_expr.csv.gz", compression="gzip")
                    pdata_out = pdata.copy()
                    pdata_out.insert(0, "sample_id", samps)
                    write_clean_csv(geo_dir / "IMvigor210_meta.csv", pdata_out.reset_index(drop=True))
                    print(f"  [OK] IMvigor210 urothelial anti-PD-L1: {df_imv.shape[0]} genes x {df_imv.shape[1]} patients")
            except Exception as exc:
                print(f"  [WARN] IMvigor210 rdata parse note: {exc}")
            finally:
                rdata_p.unlink(missing_ok=True)

    # 2. GSE78220 Melanoma anti-PD-1 (PatientFPKM.xlsx)
    if not (geo_dir / "GSE78220_expr.csv.gz").exists():
        download_geo_meta("GSE78220", geo_dir)
        xlsx_p = geo_dir / "GSE78220_PatientFPKM.xlsx"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE78nnn/GSE78220/suppl/GSE78220_PatientFPKM.xlsx", xlsx_p, timeout=60):
            df_x = pd.read_excel(xlsx_p)
            gcol = df_x.columns[0]
            df_x["gene_symbol"] = df_x[gcol].astype(str).map(lambda s: normalize_sym(s, universe))
            df_x = df_x[df_x["gene_symbol"].notna()].drop(columns=[gcol]).groupby("gene_symbol").mean(numeric_only=True)
            df_x = np.log2(np.maximum(df_x, 0.0) + 1.0)
            df_x.to_csv(geo_dir / "GSE78220_expr.csv.gz", compression="gzip")
            xlsx_p.unlink(missing_ok=True)
            print(f"  [OK] GSE78220 melanoma ICB: {df_x.shape}")

    # 3. GSE91061 Melanoma pre/on-nivolumab (Entrez ID CSV.gz)
    if not (geo_dir / "GSE91061_expr.csv.gz").exists():
        download_geo_meta("GSE91061", geo_dir)
        gz_p = geo_dir / "_gse91061.csv.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE91nnn/GSE91061/suppl/GSE91061_BMS038109Sample.hg19KnownGene.fpkm.csv.gz", gz_p, timeout=60):
            rows_91 = {}
            samps_91: List[str] = []
            with gzip.open(gz_p, "rt", errors="replace") as fh:
                rdr = csv.reader(fh)
                samps_91 = next(rdr)[1:]
                for toks in rdr:
                    if not toks:
                        continue
                    sym = entrez_to_sym.get(toks[0].strip())
                    if sym:
                        vals = np.log2(np.maximum(np.array([float(x) for x in toks[1:]], dtype=np.float64), 0.0) + 1.0)
                        rows_91[sym] = vals
            gz_p.unlink(missing_ok=True)
            df_91 = pd.DataFrame.from_dict(rows_91, orient="index", columns=samps_91)
            df_91.index.name = "gene_symbol"
            df_91.to_csv(geo_dir / "GSE91061_expr.csv.gz", compression="gzip")
            print(f"  [OK] GSE91061 melanoma pre/on-nivolumab: {df_91.shape}")

    # 4. GSE135222 NSCLC anti-PD-1/PD-L1 (ENSG TSV.gz)
    if not (geo_dir / "GSE135222_expr.csv.gz").exists():
        download_geo_meta("GSE135222", geo_dir)
        gz_p = geo_dir / "_gse135222.tsv.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE135nnn/GSE135222/suppl/GSE135222_GEO_RNA-seq_omicslab_exp.tsv.gz", gz_p, timeout=60):
            rows_135 = {}
            samps_135: List[str] = []
            with gzip.open(gz_p, "rt", errors="replace") as fh:
                samps_135 = fh.readline().rstrip("\r\n").split("\t")[1:]
                for line in fh:
                    toks = line.rstrip("\r\n").split("\t")
                    sym = ensg_to_sym.get(toks[0].split(".")[0])
                    if sym:
                        rows_135[sym] = np.log2(np.maximum(np.array([float(x) for x in toks[1:]], dtype=np.float64), 0.0) + 1.0)
            gz_p.unlink(missing_ok=True)
            df_135 = pd.DataFrame.from_dict(rows_135, orient="index", columns=samps_135)
            df_135.index.name = "gene_symbol"
            df_135.to_csv(geo_dir / "GSE135222_expr.csv.gz", compression="gzip")
            print(f"  [OK] GSE135222 NSCLC ICB: {df_135.shape}")

    # 5. GSE176307 Bladder/Urothelial ICB (transposed CSV: samples x genes + key)
    if not (geo_dir / "GSE176307_expr.csv.gz").exists():
        download_geo_meta("GSE176307", geo_dir)
        key_p = geo_dir / "GSE176307_key.csv.gz"
        curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176307/suppl/GSE176307_BACI_Omniseq_Sample_Name_Key_submitted_GEO_v2.csv.gz", key_p, timeout=45)
        gz_p = geo_dir / "_gse176307.csv.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176307/suppl/GSE176307_BACI_log_trans_normalized_RNAseq.csv.gz", gz_p, timeout=60):
            with gzip.open(gz_p, "rt", errors="replace") as fh:
                hdr = fh.readline().rstrip("\r\n").split(",")
            keep_cols = [0] + [idx for idx, col in enumerate(hdr[1:], 1) if normalize_sym(col, universe) is not None]
            df_176 = pd.read_csv(gz_p, usecols=keep_cols, low_memory=False)
            gz_p.unlink(missing_ok=True)
            df_176 = df_176.set_index(df_176.columns[0]).T
            df_176.index = [normalize_sym(c, universe) or c for c in df_176.index]
            df_176 = df_176.groupby(df_176.index).mean(numeric_only=True)
            df_176.index.name = "gene_symbol"
            df_176.to_csv(geo_dir / "GSE176307_expr.csv.gz", compression="gzip")
            print(f"  [OK] GSE176307 urothelial ICB: {df_176.shape}")

    # 6. GSE165252 PERFECT Esophageal Longitudinal Anti-PD-L1 (VST ENSG TSV.gz)
    if not (geo_dir / "GSE165252_expr.csv.gz").exists():
        download_geo_meta("GSE165252", geo_dir)
        gz_p = geo_dir / "_gse165252.txt.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165252/suppl/GSE165252_vst_PERFECT.txt.gz", gz_p, timeout=60):
            rows_165 = {}
            samps_165: List[str] = []
            with gzip.open(gz_p, "rt", errors="replace") as fh:
                samps_165 = [s.strip().strip('"') for s in fh.readline().rstrip("\r\n").split("\t")[1:]]
                for line in fh:
                    toks = line.rstrip("\r\n").split("\t")
                    sym = ensg_to_sym.get(toks[0].strip('"').split(".")[0])
                    if sym:
                        vals = np.array([float(x) for x in toks[1:len(samps_165) + 1]], dtype=np.float64)
                        # VST or counts: if 95th > 50, log2
                        rows_165[sym] = vals
            gz_p.unlink(missing_ok=True)
            df_165 = pd.DataFrame.from_dict(rows_165, orient="index", columns=samps_165)
            if np.nanpercentile(df_165.values, 95) > 50.0:
                df_165 = np.log2(np.maximum(df_165, 0.0) + 1.0)
            df_165.index.name = "gene_symbol"
            df_165.to_csv(geo_dir / "GSE165252_expr.csv.gz", compression="gzip")
            print(f"  [OK] GSE165252 PERFECT longitudinal ICB: {df_165.shape}")

    # 7. GSE120575 Sade-Feldman Melanoma ICB scRNA-seq (16,291 CD45+ cells, streamed via curl -4)
    if not (geo_dir / "GSE120575_sample_pseudobulk.csv.gz").exists():
        download_geo_meta("GSE120575", geo_dir)
        gz_p = geo_dir / "_gse120575_tpm.txt.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE120nnn/GSE120575/suppl/GSE120575_Sade_Feldman_melanoma_single_cells_TPM_GEO.txt.gz", gz_p, timeout=180):
            with gzip.open(gz_p, "rt", errors="replace") as fh:
                cell_ids = fh.readline().rstrip("\r\n").split("\t")[1:]
                sample_tags = fh.readline().rstrip("\r\n").split("\t")[1:]
                n_cells = len(cell_ids)
                # Map sample_tags -> unique groups
                uniq_samples = sorted(set(sample_tags))
                s_to_idx = {s: i for i, s in enumerate(uniq_samples)}
                col_grp = np.array([s_to_idx[s] for s in sample_tags], dtype=np.int32)
                grp_counts = np.bincount(col_grp, minlength=len(uniq_samples)).astype(np.float64)

                pb_rows: Dict[str, np.ndarray] = {}
                key_single_cell_genes = {"IL7R", "PDCD1", "TCF7", "HAVCR2", "TOX", "CD8A", "CD8B", "CD4", "CD38", "B2M", "MKI67", "ISG15", "OAS1", "RTCB", "CD40", "CCR5"}
                sc_subset: Dict[str, np.ndarray] = {}

                for line in fh:
                    nl = line.find("\t")
                    if nl <= 0:
                        continue
                    raw_sym = line[:nl]
                    sym = normalize_sym(raw_sym, universe)
                    if not sym:
                        continue
                    toks = line[nl + 1:].rstrip("\r\n").split("\t")
                    arr = np.array([float(x) if x else 0.0 for x in toks[:n_cells]], dtype=np.float64)
                    if len(arr) < n_cells:
                        arr = np.pad(arr, (0, n_cells - len(arr)))
                    pb_sums = np.bincount(col_grp, weights=arr, minlength=len(uniq_samples))
                    pb_rows[sym] = pb_sums / np.maximum(grp_counts, 1.0)
                    if sym in key_single_cell_genes:
                        sc_subset[sym] = arr
            gz_p.unlink(missing_ok=True)
            df_pb = pd.DataFrame.from_dict(pb_rows, orient="index", columns=uniq_samples)
            df_pb.index.name = "gene_symbol"
            df_pb.to_csv(geo_dir / "GSE120575_sample_pseudobulk.csv.gz", compression="gzip")

            df_sc = pd.DataFrame({"cell_id": cell_ids, "sample_tag": sample_tags})
            for g, arr in sc_subset.items():
                df_sc[g] = np.round(arr, 4)
            df_sc.to_csv(geo_dir / "GSE120575_16291cells_keygenes.csv.gz", index=False, compression="gzip")
            print(f"  [OK] GSE120575 melanoma scRNA-seq: {n_cells} cells -> {len(uniq_samples)} biopsies & cell-level table")

    # 8. Resistance, EOCRC, Liquid Biopsy & Toxicity Bulk GEO Cohorts
    # 8a. GSE235980 (BRCA1 isogenic Olaparib resistance), GSE295712 (KRAS G12C sotorasib), GSE229235 (Palbociclib PDX), GSE222367 (Palbociclib HR+ BC)
    for gse in ["GSE235980", "GSE314448", "GSE295712", "GSE229235", "GSE222367", "GSE312983", "GSE213092", "GSE251845", "GSE124600", "GSE81314", "GSE259312", "GSE186007", "GSE185307", "GSE315782", "GSE76314", "GSE264120", "GSE75473", "GSE246122", "GSE183833"]:
        if not (geo_dir / f"{gse}_meta.csv").exists():
            download_geo_meta(gse, geo_dir)

    # GSE235980 counts
    if not (geo_dir / "GSE235980_expr.csv.gz").exists():
        p = geo_dir / "_235980.txt.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235980/suppl/GSE235980_CountReads.txt.gz", p, timeout=60):
            df = pd.read_csv(p, sep="\t", low_memory=False)
            p.unlink(missing_ok=True)
            gcol = df.columns[0]
            num_df = df.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").fillna(0.0)
            cpm = np.log2(num_df.div(np.maximum(num_df.sum(axis=0), 1.0), axis=1) * 1e6 + 1.0)
            cpm["gene_symbol"] = df[gcol].astype(str).map(lambda s: normalize_sym(s, universe))
            cpm = cpm[cpm["gene_symbol"].notna()].groupby("gene_symbol").mean(numeric_only=True)
            cpm.to_csv(geo_dir / "GSE235980_expr.csv.gz", compression="gzip")
            print(f"  [OK] GSE235980 BRCA1 olaparib resistance: {cpm.shape}")

    # GSE295712 sotorasib FPKM
    if not (geo_dir / "GSE295712_expr.csv.gz").exists():
        p = geo_dir / "_295712.txt.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE295nnn/GSE295712/suppl/GSE295712_gene-FPKM_name.txt.gz", p, timeout=60):
            df = pd.read_csv(p, sep="\t", low_memory=False)
            p.unlink(missing_ok=True)
            df["gene_symbol"] = df["GeneName"].astype(str).map(lambda s: normalize_sym(s, universe))
            sub = df[df["gene_symbol"].notna()].copy()
            val_cols = [c for c in sub.columns if c not in {"GeneID", "TranscriptID", "GeneName", "Type", "Chr", "Start", "End", "Strand", "Length", "GO_info", "gene_symbol"}]
            mat = np.log2(np.maximum(sub[val_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0), 0.0) + 1.0)
            mat["gene_symbol"] = sub["gene_symbol"].values
            mat = mat.groupby("gene_symbol").mean(numeric_only=True)
            mat.to_csv(geo_dir / "GSE295712_expr.csv.gz", compression="gzip")
            print(f"  [OK] GSE295712 KRAS G12C sotorasib clinical resistance: {mat.shape}")

    # GSE229235 Palbociclib PDX counts
    if not (geo_dir / "GSE229235_expr.csv.gz").exists():
        p = geo_dir / "_229235.csv.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE229nnn/GSE229235/suppl/GSE229235_Raw_counts_PDXtumors_GEO.csv.gz", p, timeout=60):
            df = pd.read_csv(p, low_memory=False)
            p.unlink(missing_ok=True)
            num_df = df.iloc[:, 2:].apply(pd.to_numeric, errors="coerce").fillna(0.0)
            cpm = np.log2(num_df.div(np.maximum(num_df.sum(axis=0), 1.0), axis=1) * 1e6 + 1.0)
            cpm["gene_symbol"] = df.iloc[:, 1].astype(str).map(lambda s: normalize_sym(s, universe))
            cpm = cpm[cpm["gene_symbol"].notna()].groupby("gene_symbol").mean(numeric_only=True)
            cpm.to_csv(geo_dir / "GSE229235_expr.csv.gz", compression="gzip")
            print(f"  [OK] GSE229235 palbociclib resistance PDX: {cpm.shape}")

    # GSE222367 Palbociclib HR+ BC (7.8 MB RAW.tar of htseqcount.txt.gz)
    if not (geo_dir / "GSE222367_expr.csv.gz").exists():
        p = geo_dir / "_222367.tar"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE222nnn/GSE222367/suppl/GSE222367_RAW.tar", p, timeout=60):
            cols_222 = {}
            with tarfile.open(p, "r") as tf:
                for mem in tf.getmembers():
                    if mem.name.endswith(".gz"):
                        fobj = tf.extractfile(mem)
                        if fobj is None:
                            continue
                        sname = mem.name.split(".")[0]
                        raw_counts = {}
                        tot_c = 0.0
                        with gzip.open(fobj, "rt", errors="replace") as gzf:
                            for line in gzf:
                                if line.startswith("_"):
                                    continue
                                parts = line.rstrip("\r\n").split("\t")
                                if len(parts) < 2:
                                    continue
                                cval = float(parts[1])
                                tot_c += cval
                                k0 = parts[0].split(".")[0]
                                sym = normalize_sym(k0, universe) or ensg_to_sym.get(k0)
                                if sym:
                                    raw_counts[sym] = raw_counts.get(sym, 0.0) + cval
                        cols_222[sname] = {g: math.log2(v * 1e6 / max(tot_c, 1.0) + 1.0) for g, v in raw_counts.items()}
            p.unlink(missing_ok=True)
            if cols_222:
                df_222 = pd.DataFrame(cols_222).fillna(0.0)
                df_222.index.name = "gene_symbol"
                df_222.to_csv(geo_dir / "GSE222367_expr.csv.gz", compression="gzip")
                print(f"  [OK] GSE222367 palbociclib HR+ BC: {df_222.shape}")

    # GSE213092 (EOCRC vs LOCRC) & GSE251845 (22 paired EOCRC tumor/normal)
    if not (geo_dir / "GSE213092_expr.csv.gz").exists():
        p = geo_dir / "_213092.txt.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213092/suppl/GSE213092_HRCRC.txt.gz", p, timeout=60):
            df = pd.read_csv(p, sep="\t", low_memory=False)
            p.unlink(missing_ok=True)
            num_df = df.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").fillna(0.0)
            cpm = np.log2(num_df.div(np.maximum(num_df.sum(axis=0), 1.0), axis=1) * 1e6 + 1.0)
            cpm["gene_symbol"] = df.iloc[:, 0].astype(str).map(lambda s: normalize_sym(s, universe))
            cpm = cpm[cpm["gene_symbol"].notna()].groupby("gene_symbol").mean(numeric_only=True)
            cpm.to_csv(geo_dir / "GSE213092_expr.csv.gz", compression="gzip")
            print(f"  [OK] GSE213092 EOCRC vs LOCRC: {cpm.shape}")

    if not (geo_dir / "GSE251845_expr.csv.gz").exists():
        p = geo_dir / "_251845.csv.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE251nnn/GSE251845/suppl/GSE251845_htseq_raw_counts.csv.gz", p, timeout=60):
            df = pd.read_csv(p, low_memory=False)
            p.unlink(missing_ok=True)
            num_df = df.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").fillna(0.0)
            cpm = np.log2(num_df.div(np.maximum(num_df.sum(axis=0), 1.0), axis=1) * 1e6 + 1.0)
            cpm["gene_symbol"] = df.iloc[:, 0].astype(str).str.strip('"').map(lambda s: ensg_to_sym.get(s.split(".")[0]))
            cpm = cpm[cpm["gene_symbol"].notna()].groupby("gene_symbol").mean(numeric_only=True)
            cpm.to_csv(geo_dir / "GSE251845_expr.csv.gz", compression="gzip")
            print(f"  [OK] GSE251845 paired EOCRC: {cpm.shape}")

    # Liquid Biopsy cfDNA: GSE81314 (5hmC), GSE124600 (MCTA-seq CRC plasma + tissue), GSE259312 (EM-seq ageing)
    if not (geo_dir / "GSE81314_5hmc_expr.csv.gz").exists():
        p = geo_dir / "_81314.txt.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE81nnn/GSE81314/suppl/GSE81314_matrix.txt.gz", p, timeout=60):
            df = pd.read_csv(p, sep="\t", low_memory=False)
            p.unlink(missing_ok=True)
            df["gene_symbol"] = df.iloc[:, 0].astype(str).map(lambda s: normalize_sym(s, universe))
            sub = df[df["gene_symbol"].notna()].drop(columns=[df.columns[0]]).groupby("gene_symbol").mean(numeric_only=True)
            sub.to_csv(geo_dir / "GSE81314_5hmc_expr.csv.gz", compression="gzip")
            print(f"  [OK] GSE81314 plasma cfDNA 5hmC: {sub.shape}")

    if not (geo_dir / "GSE124600_cgi_summary.csv.gz").exists():
        p = geo_dir / "_124600.txt.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE124nnn/GSE124600/suppl/GSE124600_sumP_20181112CRC_uploadGEO_nodup1.5_6_12_C_umepm.txt.gz", p, timeout=90):
            # Aggregate CpGs by CGI_num across plasma samples (`Pcrc*` vs `Pn*`)
            cgi_sums: Dict[str, np.ndarray] = {}
            cgi_cnts: Dict[str, int] = {}
            samps_124: List[str] = []
            with gzip.open(p, "rt", errors="replace") as fh:
                hdr_toks = fh.readline().rstrip("\r\n").split()
                samps_124 = hdr_toks[7:]
                n_s = len(samps_124)
                for line in fh:
                    toks = line.rstrip("\r\n").split()
                    if len(toks) < 7 + n_s:
                        continue
                    cgi_id = f"{toks[0]}_CGI{toks[3]}"
                    vals = np.array([float(x) for x in toks[7:7 + n_s]], dtype=np.float64)
                    if cgi_id not in cgi_sums:
                        cgi_sums[cgi_id] = vals
                        cgi_cnts[cgi_id] = 1
                    else:
                        cgi_sums[cgi_id] += vals
                        cgi_cnts[cgi_id] += 1
            p.unlink(missing_ok=True)
            # Keep top 1,500 most variable CGIs for nested CV stage-stratified CRC vs Control benchmarking
            cgi_keys = list(cgi_sums.keys())
            mat_cgi = np.vstack([cgi_sums[k] / cgi_cnts[k] for k in cgi_keys])
            vars_cgi = np.nanvar(mat_cgi, axis=1)
            top_idx = np.argsort(vars_cgi)[::-1][:1500]
            df_124 = pd.DataFrame(mat_cgi[top_idx], index=[cgi_keys[i] for i in top_idx], columns=samps_124)
            df_124.index.name = "cgi_id"
            df_124.to_csv(geo_dir / "GSE124600_cgi_summary.csv.gz", compression="gzip")
            print(f"  [OK] GSE124600 MCTA-seq plasma cfDNA: {df_124.shape} (from {len(cgi_keys)} CGIs)")

    if not (geo_dir / "GSE259312_emseq_ageing.csv").exists():
        p = geo_dir / "_259312.tsv.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE259nnn/GSE259312/suppl/GSE259312_Bismark_Methylated_rate.tsv.gz", p, timeout=90):
            # Stream sample-level global mean methylation, variance (epigenetic entropy), and subtelomeric (<2 Mb from chr1p/subtelo) methylation across 35 healthy Young/Old plasma cfDNA samples
            with gzip.open(p, "rt", errors="replace") as fh:
                samps_259 = fh.readline().rstrip("\r\n").split("\t")[2:]
                n_s = len(samps_259)
                sum_all = np.zeros(n_s, dtype=np.float64)
                sum_sq = np.zeros(n_s, dtype=np.float64)
                cnt_all = np.zeros(n_s, dtype=np.float64)
                sum_subtelo = np.zeros(n_s, dtype=np.float64)
                cnt_subtelo = np.zeros(n_s, dtype=np.float64)
                for row_i, line in enumerate(fh):
                    if row_i >= 250000:
                        break
                    toks = line.rstrip("\r\n").split("\t")
                    if len(toks) < 2 + n_s:
                        continue
                    pos = int(toks[1]) if toks[1].isdigit() else 10000000
                    vals = np.array([float(x) if x not in {"", "NA", "NaN"} else np.nan for x in toks[2:2 + n_s]], dtype=np.float64)
                    fin = np.isfinite(vals)
                    v0 = np.where(fin, vals, 0.0)
                    sum_all += v0
                    sum_sq += v0 * v0
                    cnt_all += fin
                    if pos < 2500000:
                        sum_subtelo += v0
                        cnt_subtelo += fin
            p.unlink(missing_ok=True)
            mean_all = sum_all / np.maximum(cnt_all, 1.0)
            sd_all = np.sqrt(np.maximum(sum_sq / np.maximum(cnt_all, 1.0) - mean_all ** 2, 0.0))
            mean_sub = sum_subtelo / np.maximum(cnt_subtelo, 1.0)
            df_259 = pd.DataFrame({
                "sample_id": samps_259,
                "age_group": ["Old" if s.lower().startswith("old") else "Young" for s in samps_259],
                "mean_cpg_methylation": mean_all,
                "cpg_methylation_sd_entropy": sd_all,
                "subtelomeric_2_5mb_methylation": mean_sub,
                "n_cpgs_streamed": cnt_all.astype(int),
            })
            write_clean_csv(geo_dir / "GSE259312_emseq_ageing.csv", df_259)
            print(f"  [OK] GSE259312 plasma cfDNA EM-seq ageing: {len(df_259)} donors")

    # 9. Supportive Oncology & Organ Toxicities:
    # 9a. GSE315782 Paclitaxel CIPN SomaScan v4.1 Proteomics (.adat.gz)
    if not (geo_dir / "GSE315782_cipn_proteomics.csv.gz").exists():
        p = geo_dir / "_315782.adat.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE315nnn/GSE315782/suppl/GSE315782_CIPN_Proteomics_rawdata.adat.gz", p, timeout=90):
            with gzip.open(p, "rt", errors="replace") as fh:
                lines = fh.readlines()
            p.unlink(missing_ok=True)
            # Parse SomaLogic ADAT: find ^COL_DATA EntrezGeneSymbol row and ^TABLE_BEGIN
            entrez_syms: List[str] = []
            tbl_idx = -1
            for idx_l, ln in enumerate(lines):
                if "EntrezGeneSymbol" in ln and "\t" in ln:
                    toks = [t.strip().strip('"') for t in ln.rstrip("\r\n").split("\t")]
                    # Find first non-empty symbol index
                    entrez_syms = toks
                if ln.startswith("^TABLE_BEGIN"):
                    tbl_idx = idx_l + 1
                    break
            if tbl_idx > 0 and tbl_idx < len(lines):
                col_hdr = [t.strip().strip('"') for t in lines[tbl_idx].rstrip("\r\n").split("\t")]
                # Align EntrezGeneSymbol list from right end against SeqId columns
                seq_indices = [i for i, h in enumerate(col_hdr) if re.match(r"^(seq\.|[0-9]{4,5}-[0-9]{1,3})", h, re.I)]
                sym_tail = [s for s in entrez_syms if s and s != "EntrezGeneSymbol"]
                # Map seq col index -> gene symbol
                col_to_sym: Dict[int, str] = {}
                if seq_indices and len(sym_tail) >= len(seq_indices):
                    offset = len(sym_tail) - len(seq_indices)
                    for k_i, c_idx in enumerate(seq_indices):
                        raw_s = sym_tail[offset + k_i].split("|")[0].split(" ")[0].upper()
                        ns = normalize_sym(raw_s, universe)
                        if ns or raw_s in {"NEFL", "NEFM", "NEFH", "GFAP", "UCHL1", "SARM1", "NAMPT", "IL6", "CRP", "GDF15"}:
                            col_to_sym[c_idx] = ns or raw_s
                meta_cols_idx = [i for i in range(len(col_hdr)) if i not in set(seq_indices) and col_hdr[i]]
                recs_adat = []
                for d_ln in lines[tbl_idx + 1:]:
                    if not d_ln.strip():
                        continue
                    dtoks = [t.strip().strip('"') for t in d_ln.rstrip("\r\n").split("\t")]
                    if len(dtoks) < max(meta_cols_idx or [0]) + 1:
                        continue
                    row_d: Dict[str, Any] = {col_hdr[i]: dtoks[i] for i in meta_cols_idx if i < len(dtoks)}
                    for c_idx, gsym in col_to_sym.items():
                        if c_idx < len(dtoks):
                            try:
                                v = math.log2(max(float(dtoks[c_idx]), 1e-3))
                                if gsym not in row_d or v > row_d[gsym]:
                                    row_d[gsym] = round(v, 5)
                            except Exception:
                                pass
                    recs_adat.append(row_d)
                df_adat = pd.DataFrame(recs_adat)
                df_adat.to_csv(geo_dir / "GSE315782_cipn_proteomics.csv.gz", index=False, compression="gzip")
                print(f"  [OK] GSE315782 CIPN SomaScan proteomics: {df_adat.shape}")

    # 9b. GSE76314 (Doxorubicin DOX vs DOXTOX patient hiPSC-CMs) & GSE264120 (Trastuzumab patient hiPSC-CMs)
    if not (geo_dir / "GSE76314_expr.csv.gz").exists():
        p = geo_dir / "_76314.csv.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE76nnn/GSE76314/suppl/GSE76314_Burridge_NM_Processed_Data_File_log_fpkm_plus_1_.csv.gz", p, timeout=60):
            df = pd.read_csv(p, low_memory=False)
            p.unlink(missing_ok=True)
            df["gene_symbol"] = df.iloc[:, 0].astype(str).map(lambda s: normalize_sym(s, universe))
            sub = df[df["gene_symbol"].notna()].drop(columns=[df.columns[0]]).groupby("gene_symbol").mean(numeric_only=True)
            sub.to_csv(geo_dir / "GSE76314_expr.csv.gz", compression="gzip")
            print(f"  [OK] GSE76314 DOX vs DOXTOX hiPSC-CMs: {sub.shape}")

    if not (geo_dir / "GSE264120_expr.csv.gz").exists():
        p = geo_dir / "_264120.txt.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE264nnn/GSE264120/suppl/GSE264120_Bulk-RNAseq-Read-Counts.Unique.hg38.20200206.txt.gz", p, timeout=60):
            df = pd.read_csv(p, sep="\t", low_memory=False)
            p.unlink(missing_ok=True)
            num_df = df.iloc[:, 6:].apply(pd.to_numeric, errors="coerce").fillna(0.0)
            cpm = np.log2(num_df.div(np.maximum(num_df.sum(axis=0), 1.0), axis=1) * 1e6 + 1.0)
            cpm["gene_symbol"] = df.iloc[:, 0].astype(str).map(lambda s: normalize_sym(s, universe))
            cpm = cpm[cpm["gene_symbol"].notna()].groupby("gene_symbol").mean(numeric_only=True)
            cpm.to_csv(geo_dir / "GSE264120_expr.csv.gz", compression="gzip")
            print(f"  [OK] GSE264120 trastuzumab hiPSC-CMs: {cpm.shape}")

    # 9c. Cancer Cachexia Skeletal Muscle: GSE246122 (C26 muscle), GSE183833 (Diaphragm time-course), GSE75473 (Human muscle miRNA/counts)
    if not (geo_dir / "GSE246122_expr.csv.gz").exists():
        p = geo_dir / "_246122.txt.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246122/suppl/GSE246122_diff_mice_Control_C26_Muscle_RNA_seq_new_raw_tags.output.txt.gz", p, timeout=60):
            df = pd.read_csv(p, sep="\t", low_memory=False)
            p.unlink(missing_ok=True)
            num_df = df.iloc[:, 8:].apply(pd.to_numeric, errors="coerce").fillna(0.0)
            cpm = np.log2(num_df.div(np.maximum(num_df.sum(axis=0), 1.0), axis=1) * 1e6 + 1.0)
            cpm["gene_symbol"] = df.iloc[:, 7].astype(str).map(lambda s: normalize_sym(s.split("|")[0], universe))
            cpm = cpm[cpm["gene_symbol"].notna()].groupby("gene_symbol").mean(numeric_only=True)
            cpm.to_csv(geo_dir / "GSE246122_expr.csv.gz", compression="gzip")
            print(f"  [OK] GSE246122 C26 cachexia muscle: {cpm.shape}")

    if not (geo_dir / "GSE183833_expr.csv.gz").exists():
        p = geo_dir / "_183833.txt.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183833/suppl/GSE183833_all.tpm.txt.gz", p, timeout=60):
            df = pd.read_csv(p, sep="\t", low_memory=False)
            p.unlink(missing_ok=True)
            num_df = np.log2(np.maximum(df.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").fillna(0.0), 0.0) + 1.0)
            num_df["gene_symbol"] = df.iloc[:, 0].astype(str).map(lambda s: normalize_sym(s, universe))
            num_df = num_df[num_df["gene_symbol"].notna()].groupby("gene_symbol").mean(numeric_only=True)
            num_df.to_csv(geo_dir / "GSE183833_expr.csv.gz", compression="gzip")
            print(f"  [OK] GSE183833 diaphragm cachexia time-course: {num_df.shape}")

    if not (geo_dir / "GSE75473_mir_expr.csv.gz").exists():
        p = geo_dir / "_75473.txt.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE75nnn/GSE75473/suppl/GSE75473_miR_RPKM_normalised_counts_CC.txt.gz", p, timeout=60):
            df = pd.read_csv(p, sep="\t", low_memory=False)
            p.unlink(missing_ok=True)
            df.to_csv(geo_dir / "GSE75473_mir_expr.csv.gz", index=False, compression="gzip")
            print(f"  [OK] GSE75473 human cachexia rectus abdominis small-RNA: {df.shape}")


def main() -> int:
    paths = resolve_paths()
    cache_dir = paths["cache_dir"]
    t0 = time.time()
    universe, entrez_to_sym, ensg_to_sym = load_universe_and_ncbi_map(cache_dir / "apis")
    stage_tcga_xena_and_cptac(cache_dir, universe, ensg_to_sym)
    stage_icb_and_geo_cohorts(cache_dir, universe, entrez_to_sym, ensg_to_sym)
    print(f"[PHASE 2 COHORT STAGING COMPLETE in {time.time() - t0:.1f}s]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
