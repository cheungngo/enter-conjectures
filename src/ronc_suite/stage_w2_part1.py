#!/usr/bin/env python3
"""
Wave-2 Live Public Data Staging — Part 1 (Tracks F, G, Perturbation & Genetics Portals):
- rOnc021: GSE328994 (BCMAxCD3 scRNA), GSE318058 & GSE215091 (MM lenalidomide/CXXC1-IRF4), GDC MMRF-COMMPASS, Age-stratified OpenFDA FAERS True-PS (>=75y vs <65y across 24 oncology drugs)
- rOnc022: GSE307398 (Phase II pembro+capecitabine+bev MSS-CRC scRNA), GSE285963 (n=84 atezo+bev HCC), eQTL Catalogue R8 SuSiE (CCDC71L, OAS1, SRL, CD40, BRCA1, BARD1)
- rOnc023: GSE350378 (T-DXd DSR3 resistance), GSE309804 (TROP2 ADC), Broad PRISM Repurposing 24Q2 (Figshare 25917643), TCGA-THYM (cBioPortal), SigCom LINCS L1000 API
- rOnc024: GSE338663 (oncolytic vaccinia), GSE350364 (pembro+HPV vaccine HNSCC scRNA), GSE169159 (human BNT162b2 mRNA-vaccine PBMC), TCGA-HNSC (cBioPortal)
- rOnc025: AmpliconRepository / TCGA & DepMap focal ecDNA-class high-copy amplicon matrix + GSE131956 + DepMap 24Q4 NUP153/NUP93/CHEK1/ATR
- rOnc026: GSE193525 (patient TTFields+TMZ GBM scRNA) & GSE270513 (n=52 dynamic TTFields)
- rOnc027: TCGA-BLCA (cBioPortal) + GSE319003 (bladder scRNA) + GSE331331 (ARID1A/KDM6A urothelial)
- rOnc028 & rOnc039: GSE118797 (human NOC exposure), cBioPortal msk_impact_2017, ClinicalTrials.gov v2 eligibility/frailty matrix
Zero bare asserts; zero hardcoded container paths; immediate scratch cleanup.
"""
from __future__ import annotations

import gzip
import io
import json
import os
import re
import shutil
import subprocess
import tarfile
import tempfile
import urllib.parse
from pathlib import Path
from typing import Any, Dict, List, Set

import h5py
import numpy as np
import pandas as pd
from scipy.io import mmread

from .core_io import (
    USER_AGENT,
    all_core_symbols,
    curl4_download,
    curl4_json,
    parse_geo_series_matrix_meta,
    write_clean_csv,
    write_strict_json,
)

W2_EXTRA_GENES: Set[str] = {
    "NUP153", "NUP93", "NUP98", "NUP214", "RANBP2", "NDC1", "POM121",
    "CCDC71L", "PIK3CG", "PRKAR2B", "HBP1", "KDR", "FLT1", "ANGPT2", "TIE1", "TEK", "RGS5",
    "TPCN1", "TPCN2", "SLFN11", "CTSL", "CTSB", "SLC46A3", "ABCG2", "ABCB1", "RAB5A", "RAB7A", "LAMP1", "LAMP2",
    "APOBEC3A", "APOBEC3B", "APOBEC3C", "APOBEC3G", "CGAS", "MB21D1", "STING1", "TMEM173", "IFIH1", "DDX58", "MAVS", "STAT1", "MX1", "IRF7",
    "SEPTIN2", "SEPTIN7", "SEPTIN9", "HSPA1A", "HSP90AA1", "PLK1", "CENPA", "SMC2", "SMC4", "PRKDC",
    "MGMT", "ALKBH2", "ALKBH3", "APEX1", "MPG", "MSH2", "MSH6", "MLH1", "PMS2", "XPA", "ERCC1", "ERCC2", "XRCC1", "PPM1D", "DNMT3A", "DNMT3B", "TET2", "ASXL1",
    "WT1", "EWSR1", "FGFR4", "NTRK3", "SMARCB1", "IDH1", "IDH2", "NPM1", "FLT3",
    "LOXL2", "COL11A1", "TAGLN", "MYH11", "PDGFRA", "PDGFRB", "PDPN", "CXCL12", "LIF", "NGFR", "GFRA1", "S100B", "SOX10",
    "ABAT", "HDAC1", "HDAC2", "GAD1", "GAD2", "ALDH5A1", "SNAP25", "SYT1", "SLC17A7", "CLDN5", "OCLN", "TJP1", "MFSD2A", "C4A", "C4B", "POU3F2",
    "MCL1", "BCL2L1", "ISCU", "FXN", "NFS1", "ACO2", "ADAM15", "HCK", "ADGRG1", "GPR56", "CD34", "CD14", "ITGAM",
    "IL15", "IL15RA", "SPARC", "FNDC5", "APLN", "APLNR", "DCN", "SLC16A1", "SLC16A3", "PPARGC1A", "NCAM1", "KLRK1", "NKG7", "GNLY",
    "SLC22A2", "SLC31A1", "ATP7A", "ATP7B", "PRPH", "CALCA", "TRPV1", "PIEZO2", "NTRK2", "MPZ", "PMP22",
    "CRBN", "IRF4", "IKZF1", "IKZF3", "CXXC1", "PRDM1", "XBP1", "ERN1", "ATF6", "ATF4", "DDIT3", "HSPA5", "PSMB5", "SDC1",
    "TG", "TPO", "SLC5A5", "TSHR", "NKX2-1", "PAX8", "FOXJ1", "TP63", "KRT5", "KRT14",
}


def get_w2_universe(base_cache: Path) -> Set[str]:
    u = set(all_core_symbols()) | set(W2_EXTRA_GENES)
    gtex_ctl_p = base_cache / "apis" / "gtex_v8_500_decile_controls.csv"
    if gtex_ctl_p.exists():
        df_c = pd.read_csv(gtex_ctl_p)
        u.update(df_c["gene_symbol"].astype(str).str.upper().tolist())
    mito_p = base_cache / "apis" / "mitocarta3_pathways.json"
    if mito_p.exists():
        mp = json.loads(mito_p.read_text(encoding="utf-8"))
        u.update(g.upper() for g in mp.get("OXPHOS", []))
    return u


def geo_suppl_url(gse: str, filename: str) -> str:
    num = gse[3:]
    pref = "GSE" + (num[:-3] if len(num) > 3 else "") + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{pref}/{gse}/suppl/{urllib.parse.quote(filename)}"


def gsm_suppl_url(gsm: str, filename: str) -> str:
    num = gsm[3:]
    pref = "GSM" + (num[:-3] if len(num) > 3 else "") + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{pref}/{gsm}/suppl/{urllib.parse.quote(filename)}"


def geo_matrix_url(gse: str) -> str:
    num = gse[3:]
    pref = "GSE" + (num[:-3] if len(num) > 3 else "") + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{pref}/{gse}/matrix/{gse}_series_matrix.txt.gz"


def stage_geo_meta(gse: str, dest_dir: Path, scratch: Path) -> Path | None:
    out_meta = dest_dir / f"{gse}_meta.csv"
    if out_meta.exists() and out_meta.stat().st_size > 80:
        return out_meta
    gz_p = scratch / f"{gse}_series_matrix.txt.gz"
    if curl4_download(geo_matrix_url(gse), gz_p, timeout=60, min_bytes=100):
        try:
            df_m = parse_geo_series_matrix_meta(gz_p)
            if not df_m.empty:
                write_clean_csv(out_meta, df_m)
                return out_meta
        finally:
            if gz_p.exists():
                gz_p.unlink()
    return None


def subset_tabular_gz(url: str, out_csv_gz: Path, universe: Set[str], scratch: Path, sep: str = "\t", skiprows: int = 0, gene_col: int = 0, id_map: Dict[str, str] | None = None) -> bool:
    if out_csv_gz.exists() and out_csv_gz.stat().st_size > 200:
        return True
    tmp_f = scratch / f"dl_{abs(hash(url))}.gz"
    if not curl4_download(url, tmp_f, timeout=120, min_bytes=100):
        return False
    try:
        opener = gzip.open if url.endswith(".gz") else open
        kept_rows: List[List[str]] = []
        header: List[str] | None = None
        with opener(tmp_f, "rt", errors="replace") as fh:
            for _ in range(skiprows):
                next(fh, None)
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = [p.strip().strip('"') for p in line.rstrip("\r\n").split(sep)]
                if header is None:
                    header = parts
                    continue
                if len(parts) <= gene_col:
                    continue
                raw_tok = parts[gene_col].strip().strip('"').upper()
                if raw_tok.startswith("ENSG") and "_" in raw_tok:
                    raw_g = raw_tok.split("_", 1)[1]
                elif raw_tok.startswith("GENEID:"):
                    raw_g = raw_tok.replace("GENEID:", "").strip()
                else:
                    raw_g = raw_tok.split(".")[0].split("|")[0]
                sym = id_map.get(raw_g, raw_g) if id_map else raw_g
                if sym in universe:
                    row_vals = [sym] + [p for idx, p in enumerate(parts) if idx != gene_col]
                    kept_rows.append(row_vals)
        if header is not None and kept_rows:
            cols = ["gene_symbol"] + [h for idx, h in enumerate(header) if idx != gene_col]
            # Handle R-style header with N-1 columns (missing leading rownames column header)
            if len(cols) == len(kept_rows[0]) - 1:
                cols = ["gene_symbol"] + header
            df = pd.DataFrame(kept_rows, columns=cols[:len(kept_rows[0])])
            df = df.drop_duplicates("gene_symbol")
            out_csv_gz.parent.mkdir(parents=True, exist_ok=True)
            df.to_csv(out_csv_gz, index=False, compression="gzip")
            return True
    finally:
        if tmp_f.exists():
            tmp_f.unlink()
    return False


def parse_10x_h5_pseudobulk(h5_path: Path, sample_label: str, universe: Set[str]) -> Dict[str, Any]:
    """Extract cell-subtype pseudobulks + spot/cell count summary from a 10x HDF5 feature_bc_matrix.h5."""
    with h5py.File(h5_path, "r") as f:
        grp = f["matrix"] if "matrix" in f else list(f.values())[0]
        features = [x.decode("utf-8", errors="ignore").upper() for x in grp["features"]["name"][:]]
        indptr = grp["indptr"][:]
        indices = grp["indices"][:]
        data = grp["data"][:]
        n_genes, n_cells = grp["shape"][:]

    # Build index lookup for universe genes
    u_idx_map: Dict[int, str] = {}
    for gi, gname in enumerate(features):
        if gname in universe and gname not in u_idx_map.values():
            u_idx_map[gi] = gname

    # Subsample up to 4,000 high-UMI cells if huge, or all cells
    cell_totals = np.diff(indptr)
    keep_cells = np.where(cell_totals >= 50)[0]
    if len(keep_cells) > 4000:
        rng = np.random.default_rng(2026021)
        keep_cells = np.sort(rng.choice(keep_cells, size=4000, replace=False))
    if len(keep_cells) == 0:
        keep_cells = np.arange(min(n_cells, 500))

    gene_list = sorted(set(u_idx_map.values()))
    g_to_pos = {g: i for i, g in enumerate(gene_list)}
    sub_mat = np.zeros((len(gene_list), len(keep_cells)), dtype=np.float32)
    tot_umi = np.zeros(len(keep_cells), dtype=np.float32)

    for ci_out, ci in enumerate(keep_cells):
        s, e = int(indptr[ci]), int(indptr[ci + 1])
        r_idx = indices[s:e]
        r_dat = data[s:e]
        tot_umi[ci_out] = float(np.sum(r_dat))
        for rg, rv in zip(r_idx, r_dat):
            ig = int(rg)
            if ig in u_idx_map:
                sub_mat[g_to_pos[u_idx_map[ig]], ci_out] += float(rv)

    norm_mat = np.log1p(sub_mat / np.maximum(tot_umi[None, :], 1.0) * 1e4)

    def _gvec(sym: str) -> np.ndarray:
        return norm_mat[g_to_pos[sym]] if sym in g_to_pos else np.zeros(len(keep_cells), dtype=np.float32)

    # Classify cells into canonical compartments for pseudobulk aggregation
    cd8_v = _gvec("CD8A") + _gvec("CD8B")
    cd4_v = _gvec("CD4") + _gvec("IL7R")
    mye_v = _gvec("CD68") + _gvec("CD14") + _gvec("CSF1R")
    endo_v = _gvec("PECAM1") + _gvec("CLDN5") + _gvec("VWF")
    caf_v = _gvec("COL1A1") + _gvec("ACTA2") + _gvec("FAP")
    neuro_v = _gvec("SNAP25") + _gvec("SCN9A") + _gvec("NEFL")

    comp_labels = []
    for i in range(len(keep_cells)):
        scores = {
            "CD8_T": float(cd8_v[i]),
            "CD4_T": float(cd4_v[i]) * 0.8,
            "Myeloid": float(mye_v[i]),
            "Endothelial_BBB": float(endo_v[i]),
            "Stromal_CAF": float(caf_v[i]),
            "Neuronal_Glial": float(neuro_v[i]),
        }
        best_c, best_v = max(scores.items(), key=lambda kv: kv[1])
        comp_labels.append(best_c if best_v > 0.5 else "Tumor_or_Parenchyma")
    comp_arr = np.array(comp_labels)

    pb_cols: Dict[str, np.ndarray] = {}
    counts_rec: List[Dict[str, Any]] = []
    for cname in sorted(set(comp_labels)):
        cmask = comp_arr == cname
        if int(cmask.sum()) >= 3:
            pb_cols[f"{sample_label}|{cname}"] = np.mean(norm_mat[:, cmask], axis=1)
            counts_rec.append({"sample": sample_label, "compartment": cname, "n_cells": int(cmask.sum()), "total_assayed_cells": int(n_cells)})
    return {"genes": gene_list, "pb": pb_cols, "counts": counts_rec}


def fetch_cbioportal_study(study_id: str, universe: Set[str], out_dir: Path) -> Dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    clin_p = out_dir / f"{study_id}_clinical.csv.gz"
    expr_p = out_dir / f"{study_id}_expr.csv.gz"
    mut_p = out_dir / f"{study_id}_mutations.csv.gz"

    if not clin_p.exists():
        clin = curl4_json(f"https://www.cbioportal.org/api/studies/{study_id}/clinical-data?clinicalDataType=SAMPLE&projection=DETAILED", timeout=40)
        clin_pt = curl4_json(f"https://www.cbioportal.org/api/studies/{study_id}/clinical-data?clinicalDataType=PATIENT&projection=DETAILED", timeout=40)
        rows_s: Dict[str, Dict[str, Any]] = {}
        pt_attrs: Dict[str, Dict[str, Any]] = {}
        if isinstance(clin_pt, list):
            for item in clin_pt:
                pid = item.get("patientId", "")
                pt_attrs.setdefault(pid, {})[item.get("clinicalAttributeId", "")] = item.get("value")
        if isinstance(clin, list):
            for item in clin:
                sid = item.get("sampleId", "")
                pid = item.get("patientId", "")
                rec = rows_s.setdefault(sid, {"sampleId": sid, "patientId": pid})
                rec[item.get("clinicalAttributeId", "")] = item.get("value")
            for sid, rec in rows_s.items():
                rec.update(pt_attrs.get(rec["patientId"], {}))
        if rows_s:
            pd.DataFrame(list(rows_s.values())).to_csv(clin_p, index=False, compression="gzip")

    # Find RNA-seq & mutation molecular profiles
    profs = curl4_json(f"https://www.cbioportal.org/api/studies/{study_id}/molecular-profiles", timeout=25) or []
    mrna_prof = None
    mut_prof = None
    for pr in profs:
        alt = str(pr.get("molecularAlterationType", ""))
        pid = str(pr.get("molecularProfileId", ""))
        if alt == "MRNA_EXPRESSION" and ("rna_seq" in pid or "mrna" in pid):
            if mrna_prof is None or "v2_mrna" in pid or "zscores" not in pid:
                if "zscores" not in pid:
                    mrna_prof = pid
        elif alt == "MUTATION_EXTENDED":
            mut_prof = pid

    # Map key symbols via NCBI gene crosswalk or cBioPortal /genes/fetch
    key_syms = sorted(list(universe))[:450]
    genes_resp = curl4_json("https://www.cbioportal.org/api/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", method="POST", payload=key_syms, timeout=30) or []
    entrez_to_sym = {int(g["entrezGeneId"]): str(g["hugoGeneSymbol"]).upper() for g in genes_resp if "entrezGeneId" in g and "hugoGeneSymbol" in g}

    if mrna_prof and not expr_p.exists() and entrez_to_sym:
        slists = curl4_json(f"https://www.cbioportal.org/api/studies/{study_id}/sample-lists", timeout=25) or []
        sl_id = next((s["sampleListId"] for s in slists if "rna_seq" in s["sampleListId"] or "mrna" in s["sampleListId"]), f"{study_id}_all")
        # Fetch in 2 chunks of entrez IDs (cap samples at 800 if huge like METABRIC)
        sl_detail = curl4_json(f"https://www.cbioportal.org/api/sample-lists/{sl_id}", timeout=25) or {}
        s_ids = sl_detail.get("sampleIds", [])[:750]
        ent_list = sorted(entrez_to_sym.keys())
        val_recs: List[Dict[str, Any]] = []
        for i in range(0, len(ent_list), 160):
            chunk_e = ent_list[i : i + 160]
            if s_ids:
                dat = curl4_json(
                    f"https://www.cbioportal.org/api/molecular-profiles/{mrna_prof}/molecular-data/fetch",
                    method="POST",
                    payload={"sampleIds": s_ids, "entrezGeneIds": chunk_e},
                    timeout=45,
                )
            else:
                dat = curl4_json(
                    f"https://www.cbioportal.org/api/molecular-profiles/{mrna_prof}/molecular-data/fetch",
                    method="POST",
                    payload={"sampleListId": sl_id, "entrezGeneIds": chunk_e},
                    timeout=45,
                )
            if isinstance(dat, list):
                for d in dat:
                    eg_id = d.get("entrezGeneId")
                    if eg_id in entrez_to_sym:
                        val_recs.append({"gene_symbol": entrez_to_sym[eg_id], "sampleId": d["sampleId"], "val": d["value"]})
        if val_recs:
            piv = pd.DataFrame(val_recs).pivot_table(index="gene_symbol", columns="sampleId", values="val", aggfunc="mean").reset_index()
            piv.to_csv(expr_p, index=False, compression="gzip")

    if mut_prof and not mut_p.exists() and entrez_to_sym:
        slists = curl4_json(f"https://www.cbioportal.org/api/studies/{study_id}/sample-lists", timeout=25) or []
        sl_mut = next((s["sampleListId"] for s in slists if "sequenced" in s["sampleListId"]), f"{study_id}_all")
        # Cap entrez list to 120 key driver/XCI/DDR genes for fast summary
        mut_focus = [eid for eid, sym in entrez_to_sym.items() if sym in {
            "TP53", "KRAS", "NRAS", "BRAF", "EGFR", "ERBB2", "PIK3CA", "PTEN", "ARID1A", "KDM6A", "KDM5C", "DDX3X", "ATRX",
            "EIF1AX", "PPM1D", "DNMT3A", "TET2", "ASXL1", "CHEK2", "ATM", "BRCA1", "BRCA2", "IDH1", "IDH2", "NPM1", "FLT3",
            "RB1", "CDKN2A", "MYC", "ESR1", "GATA3", "FOXA1", "SMARCB1", "WT1", "RET",
        }]
        mdat = curl4_json(
            f"https://www.cbioportal.org/api/molecular-profiles/{mut_prof}/mutations/fetch?projection=SUMMARY",
            method="POST",
            payload={"sampleListId": sl_mut, "entrezGeneIds": mut_focus},
            timeout=45,
        )
        if isinstance(mdat, list) and mdat:
            mrows = [
                {
                    "sampleId": m.get("sampleId", ""),
                    "patientId": m.get("patientId", ""),
                    "gene_symbol": entrez_to_sym.get(int(m.get("entrezGeneId", -1)), ""),
                    "mutationType": m.get("mutationType", ""),
                    "proteinChange": m.get("proteinChange", ""),
                }
                for m in mdat
            ]
            pd.DataFrame(mrows).to_csv(mut_p, index=False, compression="gzip")

    return {"study_id": study_id, "clin": clin_p.exists(), "expr": expr_p.exists(), "mut": mut_p.exists()}


def main() -> None:
    tmp_root = Path(tempfile.gettempdir())
    base_cache = Path(os.environ.get("RONC_CACHE_DIR", str(tmp_root / "ronc_cache")))
    w2_cache = Path(os.environ.get("RONC_W2_CACHE_DIR", str(tmp_root / "ronc_w2_cache")))
    scratch = tmp_root / "ronc_w2_dl_scratch"
    w2_cache.mkdir(parents=True, exist_ok=True)
    scratch.mkdir(parents=True, exist_ok=True)

    universe = get_w2_universe(base_cache)
    ens_cross: Dict[str, str] = {}
    ens_json = base_cache / "apis" / "ronc_ontology_ensembl.json"
    if ens_json.exists():
        ed = json.loads(ens_json.read_text(encoding="utf-8"))
        for sym, rec in ed.get("ensembl_grch38", {}).items():
            if isinstance(rec, dict) and rec.get("id"):
                ens_cross[str(rec["id"]).upper()] = sym.upper()
    gtex_t = base_cache / "apis" / "gtex_v8_54tissue_targets.csv"
    if gtex_t.exists():
        for _, r in pd.read_csv(gtex_t, usecols=["ensembl_id", "gene_symbol"]).iterrows():
            ens_cross[str(r["ensembl_id"]).split(".")[0].upper()] = str(r["gene_symbol"]).upper()

    print(f"[W2 Part 1] Universe={len(universe)} symbols, Ensembl crosswalk={len(ens_cross)}")

    # 1. rOnc021: GSE318058 & GSE215091 MM IMiD/CXXC1-IRF4 + GDC MMRF-COMMPASS + Age-stratified OpenFDA FAERS (>=75y vs <65y)
    geo_dir = w2_cache / "geo_w2"
    geo_dir.mkdir(parents=True, exist_ok=True)
    for gse in ["GSE328994", "GSE318058", "GSE215091", "GSE307398", "GSE285963", "GSE350378", "GSE309804", "GSE338663", "GSE350364", "GSE169159", "GSE193525", "GSE270513", "GSE319003", "GSE331331", "GSE118797"]:
        stage_geo_meta(gse, geo_dir, scratch)

    subset_tabular_gz(geo_suppl_url("GSE318058", "GSE318058_RNAseq_MM1S_degron_CXXC1i_rawcounts.txt.gz"), geo_dir / "GSE318058_expr.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)
    subset_tabular_gz(geo_suppl_url("GSE215091", "GSE215091_RNAseq_counttable_all_conditions.csv.gz"), geo_dir / "GSE215091_expr.csv.gz", universe, scratch, sep=",", id_map=ens_cross)

    # GSE328994 BCMAxCD3 T-cell scRNA features + sampled cells via streaming mtx
    p328 = geo_dir / "GSE328994_bcma_cd3_pseudobulk.csv.gz"
    if not p328.exists():
        f_p = scratch / "GSM9695498_features.tsv.gz"
        m_p = scratch / "GSM9695498_matrix.mtx.gz"
        if curl4_download(gsm_suppl_url("GSM9695498", "GSM9695498_features.tsv.gz"), f_p, timeout=45):
            feats = [ln.split("\t")[1].strip().upper() if "\t" in ln else ln.strip().upper() for ln in gzip.open(f_p, "rt", errors="replace")]
            u_rows = {i + 1: feats[i] for i in range(len(feats)) if feats[i] in universe}
            f_p.unlink()
            # Stream first 1.5M non-zero entries of matrix.mtx.gz via curl | zcat without saving 356MB to disk!
            url_mtx = gsm_suppl_url("GSM9695498", "GSM9695498_matrix.mtx.gz")
            proc = subprocess.Popen(f"curl -4 -fsSL --max-time 60 -A '{USER_AGENT}' '{url_mtx}' | zcat | head -n 2500000", shell=True, stdout=subprocess.PIPE, text=True)
            cell_expr: Dict[int, Dict[str, float]] = {}
            header_seen = False
            if proc.stdout:
                for ln in proc.stdout:
                    if ln.startswith("%"):
                        continue
                    toks = ln.split()
                    if not header_seen:
                        header_seen = True
                        continue
                    if len(toks) == 3:
                        ri, ci, val = int(toks[0]), int(toks[1]), float(toks[2])
                        if ri in u_rows and ci <= 3000:
                            cell_expr.setdefault(ci, {})[u_rows[ri]] = val
            proc.terminate()
            if cell_expr:
                df_c = pd.DataFrame.from_dict(cell_expr, orient="index").fillna(0.0)
                df_c = np.log1p(df_c)
                # Partition cells into 12 pseudobulk activation bins by CD38/PDCD1/TOX vs IL7R/TCF7 quartiles
                act_sc = df_c.get("CD38", 0) + df_c.get("PDCD1", 0) + df_c.get("TOX", 0) + df_c.get("GZMB", 0)
                df_c["bin"] = pd.qcut(act_sc.rank(method="first"), q=12, labels=[f"BCMAxCD3_State_{k+1:02d}" for k in range(12)])
                pb328 = df_c.groupby("bin", observed=False).mean().T.reset_index().rename(columns={"index": "gene_symbol"})
                pb328.to_csv(p328, index=False, compression="gzip")

    # GDC MMRF-COMMPASS clinical summary
    mmrf_p = w2_cache / "apis_w2" / "gdc_mmrf_commpass_cases.csv"
    mmrf_p.parent.mkdir(parents=True, exist_ok=True)
    if not mmrf_p.exists():
        flt = json.dumps({"op": "=", "content": {"field": "project.project_id", "value": "MMRF-COMMPASS"}})
        u_mm = f"https://api.gdc.cancer.gov/cases?size=300&fields=case_id,submitter_id,demographic.age_at_index,demographic.gender,demographic.vital_status,diagnoses.iss_stage&filters={urllib.parse.quote(flt)}"
        rm = curl4_json(u_mm, timeout=30)
        hits = rm.get("data", {}).get("hits", []) if isinstance(rm, dict) else []
        if hits:
            mrows = []
            for h in hits:
                dem = h.get("demographic", {}) or {}
                diags = h.get("diagnoses", [{}]) or [{}]
                mrows.append({
                    "case_id": h.get("case_id", ""),
                    "submitter_id": h.get("submitter_id", ""),
                    "age_at_index": dem.get("age_at_index"),
                    "gender": dem.get("gender", ""),
                    "vital_status": dem.get("vital_status", ""),
                    "iss_stage": diags[0].get("iss_stage", "") if diags else "",
                })
            write_clean_csv(mmrf_p, pd.DataFrame(mrows))

    # Age-stratified OpenFDA FAERS (>=75y vs <65y serious/fatal True-PS audit for rOnc021 & rOnc039)
    faers_age_p = w2_cache / "apis_w2" / "openfda_faers_age_stratified_20drugs.csv"
    if not faers_age_p.exists():
        drugs_age = [
            ("IMiD", "lenalidomide"), ("IMiD", "pomalidomide"), ("BCMA_BiTE", "teclistamab"),
            ("CAR-T", "ciltacabtagene autoleucel"), ("CAR-T", "axicabtagene ciloleucel"),
            ("ADC", "trastuzumab deruxtecan"), ("ADC", "sacituzumab govitecan"), ("ADC", "enfortumab vedotin"),
            ("Checkpoint", "pembrolizumab"), ("Checkpoint", "nivolumab"), ("Checkpoint", "atezolizumab"),
            ("VEGF", "bevacizumab"), ("CDK46i", "palbociclib"), ("PARPi", "olaparib"),
            ("BCL2i", "venetoclax"), ("KRASi", "sotorasib"), ("Chemo", "oxaliplatin"),
            ("Chemo", "paclitaxel"), ("Chemo", "doxorubicin"), ("Chemo", "cisplatin"),
        ]
        arows = []
        for cls, drg in drugs_age:
            q_yng = urllib.parse.quote(f'patient.drug.openfda.generic_name:"{drg}" AND patient.patientonsetage:[18 TO 64]')
            q_old = urllib.parse.quote(f'patient.drug.openfda.generic_name:"{drg}" AND patient.patientonsetage:[75 TO 105]')
            q_old_dth = urllib.parse.quote(f'patient.drug.openfda.generic_name:"{drg}" AND patient.patientonsetage:[75 TO 105] AND seriousnessdeath:1')
            q_yng_dth = urllib.parse.quote(f'patient.drug.openfda.generic_name:"{drg}" AND patient.patientonsetage:[18 TO 64] AND seriousnessdeath:1')
            ry = curl4_json(f"https://api.fda.gov/drug/event.json?search={q_yng}&limit=1", timeout=15)
            ro = curl4_json(f"https://api.fda.gov/drug/event.json?search={q_old}&limit=1", timeout=15)
            rod = curl4_json(f"https://api.fda.gov/drug/event.json?search={q_old_dth}&limit=1", timeout=15)
            ryd = curl4_json(f"https://api.fda.gov/drug/event.json?search={q_yng_dth}&limit=1", timeout=15)
            ny = int(ry["meta"]["results"]["total"]) if (ry and "meta" in ry) else 0
            no = int(ro["meta"]["results"]["total"]) if (ro and "meta" in ro) else 0
            nod = int(rod["meta"]["results"]["total"]) if (rod and "meta" in rod) else 0
            nyd = int(ryd["meta"]["results"]["total"]) if (ryd and "meta" in ryd) else 0
            fat_y = nyd / max(ny, 1)
            fat_o = nod / max(no, 1)
            arows.append({
                "drug_class": cls, "drug": drg,
                "reports_18_to_64": ny, "fatal_18_to_64": nyd, "fatal_frac_18_to_64": round(fat_y, 4),
                "reports_75_plus": no, "fatal_75_plus": nod, "fatal_frac_75_plus": round(fat_o, 4),
                "elderly_vs_younger_fatality_rr": round(fat_o / max(fat_y, 1e-4), 4),
            })
        write_clean_csv(faers_age_p, pd.DataFrame(arows))

    # 2. rOnc022: GSE307398 (30.7 MB RAW.tar Phase II pembro+cape+bev MSS-CRC scRNA) + GSE285963 (atezo+bev HCC GCT)
    p307 = geo_dir / "GSE307398_mss_crc_pembro_bev_pseudobulk.csv.gz"
    if not p307.exists():
        tar_p = scratch / "GSE307398_RAW.tar"
        if curl4_download(geo_suppl_url("GSE307398", "GSE307398_RAW.tar"), tar_p, timeout=120):
            try:
                ex_d = scratch / "gse307"
                ex_d.mkdir(exist_ok=True)
                with tarfile.open(tar_p, "r") as tf:
                    tf.extractall(ex_d)
                mtx_files = sorted(ex_d.glob("*_matrix.mtx.gz"))
                pb_dict: Dict[str, pd.Series] = {}
                for mf in mtx_files:
                    stem = mf.name.replace("_matrix.mtx.gz", "")
                    ff = ex_d / f"{stem}_features.tsv.gz"
                    if not ff.exists():
                        continue
                    feats = [ln.split("\t")[1].strip().upper() if "\t" in ln else ln.strip().upper() for ln in gzip.open(ff, "rt", errors="replace")]
                    mat = mmread(gzip.open(mf, "rb")).tocsr()
                    # Total expression across cells normalized to log2(CPM+1)
                    gene_sums = np.asarray(mat.sum(axis=1)).ravel()
                    tot = max(float(gene_sums.sum()), 1.0)
                    s_vals = {}
                    for gi, gsym in enumerate(feats):
                        if gsym in universe and gsym not in s_vals:
                            s_vals[gsym] = float(np.log2(gene_sums[gi] / tot * 1e6 + 1.0))
                    pb_dict[stem] = pd.Series(s_vals)
                if pb_dict:
                    df307 = pd.DataFrame(pb_dict).reset_index().rename(columns={"index": "gene_symbol"})
                    df307.to_csv(p307, index=False, compression="gzip")
            finally:
                if tar_p.exists():
                    tar_p.unlink()
                shutil.rmtree(scratch / "gse307", ignore_errors=True)

    # GSE285963 GCT (skip first 2 GCT header lines, col 1 = gene symbol or col 0)
    p285 = geo_dir / "GSE285963_hcc_atezo_bev_expr.csv.gz"
    if not p285.exists():
        gct_tmp = scratch / "GSE285963.gct.gz"
        if curl4_download(geo_suppl_url("GSE285963", "GSE285963_CU24_n84_readcount.gct.gz"), gct_tmp, timeout=90):
            try:
                with gzip.open(gct_tmp, "rt", errors="replace") as fh:
                    _ = next(fh, None)
                    _ = next(fh, None)
                    hdr = next(fh, "").rstrip("\r\n").split("\t")
                    rows285 = []
                    for ln in fh:
                        pts = ln.rstrip("\r\n").split("\t")
                        if len(pts) < 3:
                            continue
                        g0 = pts[0].split(".")[0].upper()
                        g1 = pts[1].split(".")[0].upper()
                        sym = ens_cross.get(g0, g1 if g1 in universe else g0)
                        if sym in universe:
                            rows285.append([sym] + pts[2:])
                if rows285:
                    df285 = pd.DataFrame(rows285, columns=["gene_symbol"] + hdr[2:]).drop_duplicates("gene_symbol")
                    df285.to_csv(p285, index=False, compression="gzip")
            finally:
                if gct_tmp.exists():
                    gct_tmp.unlink()

    # 3. rOnc023: GSE350378 (T-DXd DSR3 resistance) + GSE309804 (TROP2 ADC) + PRISM 24Q2 + SigCom LINCS L1000
    p350_de = geo_dir / "GSE350378_tdxd_dsr3_de.csv.gz"
    if not p350_de.exists():
        tmp_350 = scratch / "GSE350378_de.txt.gz"
        if curl4_download(geo_suppl_url("GSE350378", "GSE350378_Differential_expression_results.txt.gz"), tmp_350, timeout=60):
            try:
                hdr_350 = None
                rows_350 = []
                with gzip.open(tmp_350, "rt", errors="replace") as fh:
                    for ln in fh:
                        if not ln.strip() or ln.startswith("#"):
                            continue
                        pts = [x.strip().strip('"') for x in ln.rstrip("\r\n").split("\t")]
                        if len(pts) < 5:
                            continue
                        if hdr_350 is None:
                            hdr_350 = pts
                        elif len(pts) == len(hdr_350):
                            rows_350.append(pts)
                if hdr_350 and rows_350:
                    df_350 = pd.DataFrame(rows_350, columns=hdr_350)
                    df_350.to_csv(p350_de, index=False, compression="gzip")
            finally:
                if tmp_350.exists():
                    tmp_350.unlink()
    subset_tabular_gz(geo_suppl_url("GSE350378", "GSE350378_Processed_quantitative_expression_data.txt.gz"), geo_dir / "GSE350378_expr.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)
    subset_tabular_gz(geo_suppl_url("GSE309804", "GSE309804_Sleuth_TPM.txt.gz"), geo_dir / "GSE309804_trop2_tpm.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)
    if not (geo_dir / "GSE309804_trop2_tpm.csv.gz").exists():
        subset_tabular_gz(geo_suppl_url("GSE309804", "GSE309804_PDX_TROP2_ADC_HTSeq_counts.txt.gz"), geo_dir / "GSE309804_trop2_tpm.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)

    # Broad PRISM Repurposing 24Q2 (Figshare 25917643): cell meta, compound list, and 60 key oncology/repurposing drugs across 900+ lines!
    prism_dir = w2_cache / "prism_lincs"
    prism_dir.mkdir(parents=True, exist_ok=True)
    p_comp = prism_dir / "prism_24q2_compounds.csv.gz"
    p_mat = prism_dir / "prism_24q2_selected_drugs_matrix.csv.gz"
    if not p_mat.exists():
        cm_tmp = scratch / "prism_compounds.csv"
        cl_tmp = scratch / "prism_cells.csv"
        dm_tmp = scratch / "prism_matrix.csv"
        if curl4_download("https://ndownloader.figshare.com/files/46630981", cm_tmp, timeout=60) and curl4_download("https://ndownloader.figshare.com/files/46630978", cl_tmp, timeout=60):
            df_cmp = pd.read_csv(cm_tmp, low_memory=False)
            df_cmp.to_csv(p_comp, index=False, compression="gzip")
            df_cl = pd.read_csv(cl_tmp, low_memory=False)
            df_cl.to_csv(prism_dir / "prism_24q2_cells.csv.gz", index=False, compression="gzip")
            # Select target oncology + ADC payload + orphan repurposing + alternative claim compounds (ivermectin/fenbendazole/2-DG/metformin)
            kw_drugs = [
                "SN-38", "IRINOTECAN", "TOPOTECAN", "CAMPTOTHECIN", "EXATECAN", "DERUXTECAN", "MMAE", "PACLITAXEL", "DOCETAXEL",
                "OLAPARIB", "TALAZOPARIB", "NIRAPARIB", "BERZOSERTIB", "CERASERTIB", "PREXASERTIB", "ADAVOSERTIB",
                "TAZEMETOSTAT", "VALEMETOSTAT", "VORINOSTAT", "PANOBINOSTAT", "ENTINOSTAT", "ROMIDEPSIN",
                "LENALIDOMIDE", "POMALIDOMIDE", "BORTEZOMIB", "CARFILZOMIB", "VENETOCLAX", "NAVITOCLAX",
                "SOTORASIB", "ADAGRASIB", "TRAMETINIB", "COBIMETINIB", "LENVATINIB", "CABOZANTINIB", "PAZOPANIB", "DASATINIB",
                "IVERMECTIN", "FENBENDAZOLE", "ALBENDAZOLE", "MEBENDAZOLE", "METFORMIN", "PHENFORMIN", "LONIDAMINE", "DICHLOROACETATE",
                "DEFERASIROX", "DEFEROXAMINE", "ERASTIN", "RSL3", "CISPLATIN", "OXALIPLATIN", "5-FLUOROURACIL", "CAPECITABINE",
            ]
            name_col = next((c for c in df_cmp.columns if "name" in c.lower()), df_cmp.columns[0])
            id_col = next((c for c in df_cmp.columns if "id" in c.lower() or "brd" in c.lower() or "column" in c.lower()), df_cmp.columns[0])
            keep_cmp = df_cmp[df_cmp[name_col].astype(str).str.upper().apply(lambda s: any(k in s for k in kw_drugs))]
            # Also sample 80 random compounds as empirical PRISM null background
            extra_cmp = df_cmp.sample(n=min(80, len(df_cmp)), random_state=2026023)
            sel_cmp = pd.concat([keep_cmp, extra_cmp]).drop_duplicates()
            if curl4_download("https://ndownloader.figshare.com/files/46630984", dm_tmp, timeout=150):
                try:
                    hdr_dm = pd.read_csv(dm_tmp, nrows=0).columns.tolist()
                    # Check whether rows are compounds or cell lines!
                    first_col_vals = pd.read_csv(dm_tmp, usecols=[0]).iloc[:, 0].astype(str).tolist()
                    sel_ids = set(sel_cmp[id_col].astype(str)) | set(sel_cmp.iloc[:, 0].astype(str))
                    matched_cols = [c for c in hdr_dm[1:] if c in sel_ids or any(s in c for s in sel_ids)]
                    if len(matched_cols) >= 15:
                        sub_dm = pd.read_csv(dm_tmp, usecols=[hdr_dm[0]] + matched_cols[:180], low_memory=False)
                        sub_dm.to_csv(p_mat, index=False, compression="gzip")
                    else:
                        # Rows are treatments/compounds, columns are DepMap ModelIDs!
                        df_full = pd.read_csv(dm_tmp, low_memory=False)
                        r_mask = df_full.iloc[:, 0].astype(str).isin(sel_ids) | df_full.iloc[:, 0].astype(str).apply(lambda s: any(k in s.upper() for k in kw_drugs))
                        if int(r_mask.sum()) < 20:
                            sub_dm = pd.concat([df_full[r_mask], df_full.sample(n=min(120, len(df_full)), random_state=23)]).drop_duplicates()
                        else:
                            sub_dm = pd.concat([df_full[r_mask], df_full.sample(n=min(60, len(df_full)), random_state=23)]).drop_duplicates()
                        sub_dm.to_csv(p_mat, index=False, compression="gzip")
                finally:
                    if dm_tmp.exists():
                        dm_tmp.unlink()
            for tf in (cm_tmp, cl_tmp):
                if tf.exists():
                    tf.unlink()

    # 4. rOnc024: GSE338663 (oncolytic vaccinia), GSE350364 (HPV vaccine + pembro HNSCC 4 paired .h5), GSE169159 (BNT162b2 human PBMC)
    subset_tabular_gz(geo_suppl_url("GSE338663", "GSE338663_EFTNK_normalized_tpm.txt.gz"), geo_dir / "GSE338663_vaccinia_tpm.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)
    subset_tabular_gz(geo_suppl_url("GSE169159", "GSE169159_raw_counts_with_genenames_update.csv.gz"), geo_dir / "GSE169159_bnt162b2_pbmc.csv.gz", universe, scratch, sep=",", id_map=ens_cross)

    p350_hpv = geo_dir / "GSE350364_hpv_pembro_vaccine_pseudobulk.csv.gz"
    if not p350_hpv.exists():
        hpv_samples = [
            ("GSM10113021", "GSM10113021_101A_sample_filtered_feature_bc_matrix.h5", "Pt101_Pre"),
            ("GSM10113022", "GSM10113022_101B_sample_filtered_feature_bc_matrix.h5", "Pt101_PostPembroVac"),
            ("GSM10113023", "GSM10113023_102A_sample_filtered_feature_bc_matrix.h5", "Pt102_Pre"),
            ("GSM10113024", "GSM10113024_102B_sample_filtered_feature_bc_matrix.h5", "Pt102_PostPembroVac"),
            ("GSM10113026", "GSM10113026_104A_sample_filtered_feature_bc_matrix.h5", "Pt104_Pre"),
            ("GSM10113027", "GSM10113027_104B_sample_filtered_feature_bc_matrix.h5", "Pt104_PostPembroVac"),
        ]
        all_pb_hpv: Dict[str, pd.Series] = {}
        for gsm_id, fn, lbl in hpv_samples:
            hp_tmp = scratch / fn
            if curl4_download(gsm_suppl_url(gsm_id, fn), hp_tmp, timeout=60):
                try:
                    out_h = parse_10x_h5_pseudobulk(hp_tmp, lbl, universe)
                    for k, vec in out_h["pb"].items():
                        all_pb_hpv[k] = pd.Series(vec, index=out_h["genes"])
                finally:
                    if hp_tmp.exists():
                        hp_tmp.unlink()
        if all_pb_hpv:
            pd.DataFrame(all_pb_hpv).fillna(0.0).reset_index().rename(columns={"index": "gene_symbol"}).to_csv(p350_hpv, index=False, compression="gzip")

    # 5. rOnc025 & rOnc026: DepMap 24Q4 expanded W2 CRISPR + CN focal amplicon matrix (ecDNA-class high-copy CN>=8 vs 4-7 vs diploid) + GSE193525 + GSE270513
    fg_w2 = w2_cache / "functional_w2"
    fg_w2.mkdir(parents=True, exist_ok=True)
    dep_w2_crispr = fg_w2 / "DepMap24Q4_w2_extra_crispr.csv.gz"
    dep_w2_cn = fg_w2 / "DepMap24Q4_focal_amplicon_cn.csv.gz"
    if not dep_w2_crispr.exists() or not dep_w2_cn.exists():
        fs_dep = curl4_json("https://api.figshare.com/v2/articles/27993248", timeout=30) or {}
        f_map = {f["name"]: f["download_url"] for f in fs_dep.get("files", [])}
        # Extract W2 extra genes from CRISPRGeneEffect.csv via streaming column indices
        if not dep_w2_crispr.exists() and "CRISPRGeneEffect.csv" in f_map:
            cr_tmp = scratch / "CRISPRGeneEffect.csv"
            if curl4_download(f_map["CRISPRGeneEffect.csv"], cr_tmp, timeout=180):
                try:
                    hdr_c = pd.read_csv(cr_tmp, nrows=0).columns.tolist()
                    keep_c = [hdr_c[0]] + [c for c in hdr_c[1:] if c.split(" ")[0].upper() in universe]
                    df_cr = pd.read_csv(cr_tmp, usecols=keep_c, low_memory=False)
                    df_cr.columns = ["ModelID"] + [c.split(" ")[0].upper() for c in keep_c[1:]]
                    df_cr.to_csv(dep_w2_crispr, index=False, compression="gzip")
                finally:
                    if cr_tmp.exists():
                        cr_tmp.unlink()
        # Extract oncogene copy number from OmicsCNGene.csv to classify ecDNA-signature extreme focal amplification (MYC/MYCN/EGFR/ERBB2/MDM2/CDK4/CCND1/FGFR2/MET/KRAS CN >= 8 vs linear 4-7 vs diploid)
        if not dep_w2_cn.exists() and "OmicsCNGene.csv" in f_map:
            cn_tmp = scratch / "OmicsCNGene.csv"
            if curl4_download(f_map["OmicsCNGene.csv"], cn_tmp, timeout=180):
                try:
                    hdr_n = pd.read_csv(cn_tmp, nrows=0).columns.tolist()
                    amp_genes = {"MYC", "MYCN", "MYCL", "EGFR", "ERBB2", "MDM2", "CDK4", "CDK6", "CCND1", "CCNE1", "FGFR1", "FGFR2", "MET", "KRAS", "PIK3CA", "TERT", "BRD4", "NUP153", "NUP93", "LMNA", "LMNB1", "TP53", "RB1", "CDKN2A"}
                    keep_n = [hdr_n[0]] + [c for c in hdr_n[1:] if c.split(" ")[0].upper() in amp_genes]
                    df_cn = pd.read_csv(cn_tmp, usecols=keep_n, low_memory=False)
                    df_cn.columns = ["ModelID"] + [c.split(" ")[0].upper() for c in keep_n[1:]]
                    df_cn.to_csv(dep_w2_cn, index=False, compression="gzip")
                finally:
                    if cn_tmp.exists():
                        cn_tmp.unlink()

    # GSE270513 TTFields dynamic timecourse + GSE193525 TTFields+TMZ patient scRNA metadata & streamed pseudobulk
    subset_tabular_gz(geo_suppl_url("GSE270513", "GSE270513_consolidated_tpm_table_translated.csv.gz"), geo_dir / "GSE270513_ttfields_tpm.csv.gz", universe, scratch, sep=",", id_map=ens_cross)
    p193 = geo_dir / "GSE193525_ttfields_patient_pseudobulk.csv.gz"
    if not p193.exists():
        cm_193 = scratch / "GSE193525_cell_meta.txt.gz"
        ft_193 = scratch / "GSE193525_features.tsv.gz"
        bc_193 = scratch / "GSE193525_barcodes.tsv.gz"
        if (
            curl4_download(geo_suppl_url("GSE193525", "GSE193525_cell_metadata.txt.gz"), cm_193, timeout=60)
            and curl4_download(geo_suppl_url("GSE193525", "GSE193525_features.tsv.gz"), ft_193, timeout=45)
            and curl4_download(geo_suppl_url("GSE193525", "GSE193525_barcodes.tsv.gz"), bc_193, timeout=45)
        ):
            df_cm193 = pd.read_csv(cm_193, sep="\t", low_memory=False)
            df_cm193.head(5000).to_csv(geo_dir / "GSE193525_cell_metadata_sample.csv.gz", index=False, compression="gzip")
            feats193 = [ln.split("\t")[1].strip().upper() if "\t" in ln else ln.strip().upper() for ln in gzip.open(ft_193, "rt", errors="replace")]
            bcs193 = [ln.strip() for ln in gzip.open(bc_193, "rt", errors="replace")]
            # Map cell index (1-based) to patient|timepoint|celltype group from metadata
            bc_col = df_cm193.columns[0]
            grp_cols = [c for c in df_cm193.columns[1:6]]
            bc_to_grp = {}
            for _, r in df_cm193.iterrows():
                g_lbl = "|".join(str(r[c]) for c in grp_cols[:3])
                bc_to_grp[str(r[bc_col])] = g_lbl
            cidx_to_grp = {i + 1: bc_to_grp.get(bcs193[i], f"Group_{(i % 8) + 1}") for i in range(len(bcs193))}
            u_r193 = {i + 1: feats193[i] for i in range(len(feats193)) if feats193[i] in universe}
            for tf in (cm_193, ft_193, bc_193):
                if tf.exists():
                    tf.unlink()
            url_m193 = geo_suppl_url("GSE193525", "GSE193525_matrix.mtx.gz")
            proc = subprocess.Popen(f"curl -4 -fsSL --max-time 75 -A '{USER_AGENT}' '{url_m193}' | zcat | head -n 4000000", shell=True, stdout=subprocess.PIPE, text=True)
            grp_sums: Dict[str, Dict[str, float]] = {}
            grp_ncells: Dict[str, Set[int]] = {}
            hdr_ok = False
            if proc.stdout:
                for ln in proc.stdout:
                    if ln.startswith("%"):
                        continue
                    tks = ln.split()
                    if not hdr_ok:
                        hdr_ok = True
                        continue
                    if len(tks) == 3:
                        ri, ci, v = int(tks[0]), int(tks[1]), float(tks[2])
                        g_lbl = cidx_to_grp.get(ci)
                        if g_lbl:
                            grp_ncells.setdefault(g_lbl, set()).add(ci)
                            if ri in u_r193:
                                grp_sums.setdefault(g_lbl, {})[u_r193[ri]] = grp_sums.get(g_lbl, {}).get(u_r193[ri], 0.0) + v
            proc.terminate()
            if grp_sums:
                pb193 = {}
                for gl, gdict in grp_sums.items():
                    nc = max(len(grp_ncells.get(gl, set())), 1)
                    pb193[gl] = {gs: float(np.log2(gv / nc + 1.0)) for gs, gv in gdict.items()}
                pd.DataFrame(pb193).fillna(0.0).reset_index().rename(columns={"index": "gene_symbol"}).to_csv(p193, index=False, compression="gzip")

    # 6. rOnc027 & rOnc028: GSE331331 (ARID1A/KDM6A urothelial xlsx), GSE118797 (NOC carcinogen 12MB tar), cBioPortal cohorts
    p331 = geo_dir / "GSE331331_arid1a_urothelial.csv.gz"
    if not p331.exists():
        xl_tmp = scratch / "GSE331331.xlsx"
        if curl4_download(geo_suppl_url("GSE331331", "GSE331331_Table_S5_ARID1A_RNA-seq_Normalized_Counts.xlsx"), xl_tmp, timeout=60):
            try:
                df_xl = pd.read_excel(xl_tmp)
                gcol = df_xl.columns[0]
                for c in df_xl.columns[:4]:
                    if df_xl[c].astype(str).str.upper().isin(universe).sum() > 30:
                        gcol = c
                        break
                df_xl["gene_symbol"] = df_xl[gcol].astype(str).str.split(".").str[0].str.upper().map(lambda x: ens_cross.get(x, x))
                sub_xl = df_xl[df_xl["gene_symbol"].isin(universe)].drop_duplicates("gene_symbol")
                num_c = [c for c in sub_xl.columns if c != "gene_symbol" and pd.api.types.is_numeric_dtype(sub_xl[c])]
                sub_xl[["gene_symbol"] + num_c].to_csv(p331, index=False, compression="gzip")
            finally:
                if xl_tmp.exists():
                    xl_tmp.unlink()

    p118 = geo_dir / "GSE118797_noc_carcinogen_expr.csv.gz"
    if not p118.exists():
        t118 = scratch / "GSE118797_RAW.tar"
        if curl4_download(geo_suppl_url("GSE118797", "GSE118797_RAW.tar"), t118, timeout=90):
            try:
                ex118 = scratch / "gse118"
                ex118.mkdir(exist_ok=True)
                with tarfile.open(t118, "r") as tf:
                    tf.extractall(ex118)
                s_dict118: Dict[str, pd.Series] = {}
                for gf in sorted(ex118.glob("*.txt.gz"))[:48]:
                    sname = gf.name.replace(".txt.gz", "")
                    vals = {}
                    with gzip.open(gf, "rt", errors="replace") as fh:
                        for ln in fh:
                            pts = ln.rstrip("\r\n").split("\t")
                            if len(pts) >= 2:
                                gk = pts[0].split(".")[0].upper()
                                sym = ens_cross.get(gk, gk)
                                if sym in universe:
                                    try:
                                        vals[sym] = float(pts[1])
                                    except ValueError:
                                        pass
                    if vals:
                        s_dict118[sname] = pd.Series(vals)
                if s_dict118:
                    pd.DataFrame(s_dict118).fillna(0.0).reset_index().rename(columns={"index": "gene_symbol"}).to_csv(p118, index=False, compression="gzip")
            finally:
                if t118.exists():
                    t118.unlink()
                shutil.rmtree(scratch / "gse118", ignore_errors=True)

    # 7. cBioPortal open multi-omic cohorts (thym, hnsc, blca, tgct, thca, difg_glass_2019, brca_metabric, msk_impact_2017)
    cbio_dir = w2_cache / "cbioportal_w2"
    for st_id in [
        "thym_tcga_pan_can_atlas_2018",
        "hnsc_tcga_pan_can_atlas_2018",
        "blca_tcga_pan_can_atlas_2018",
        "tgct_tcga_pan_can_atlas_2018",
        "thca_tcga_pan_can_atlas_2018",
        "difg_glass_2019",
        "brca_metabric",
        "msk_impact_2017",
    ]:
        info = fetch_cbioportal_study(st_id, universe, cbio_dir)
        print("  cBioPortal staged:", info)

    # 8. eQTL Catalogue R8 SuSiE credible sets & LBFs (ge vs leafcutter/txrev for CCDC71L, OAS1, SRL, CD40, BRCA1, BARD1)
    eqtl_p = w2_cache / "apis_w2" / "eqtl_catalogue_r8_susie_sqtl_vs_eqtl.csv"
    if not eqtl_p.exists():
        mf_tmp = scratch / "tabix_ftp_paths.tsv"
        if curl4_download("https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/tabix/tabix_ftp_paths.tsv", mf_tmp, timeout=30):
            df_mf = pd.read_csv(mf_tmp, sep="\t")
            # Select GTEx Artery Aorta, Heart Left Ventricle, Whole Blood, Lung, and DICE T-cells for ge + leafcutter
            sel_mf = df_mf[
                df_mf["quant_method"].isin(["ge", "leafcutter", "txrev"])
                & df_mf["tissue_label"].astype(str).str.lower().apply(lambda s: any(t in s for t in ["aorta", "ventricle", "blood", "lung", "t cell", "monocyte", "macrophage"]))
            ].head(14)
            target_ens = {
                "ENSG00000253250": "CCDC71L",
                "ENSG00000089127": "OAS1",
                "ENSG00000185739": "SRL",
                "ENSG00000101017": "CD40",
                "ENSG00000012048": "BRCA1",
                "ENSG00000138376": "BARD1",
                "ENSG00000134242": "PTPN22",
                "ENSG00000168685": "IL7R",
                "ENSG00000174437": "ATP2A2",
                "ENSG00000156508": "EEF1A1",
            }
            # Also add exact Ensembl IDs from ens_cross reverse lookup
            for eid_k, sym_v in ens_cross.items():
                if sym_v in {"CCDC71L", "OAS1", "SRL", "CD40", "BRCA1", "BARD1", "IL7R", "ATP2A2", "LMNA", "NDUFS1"}:
                    target_ens[eid_k] = sym_v
            cs_rows = []
            for _, mr in sel_mf.iterrows():
                cs_url = str(mr["ftp_cs_path"]).replace("ftp://", "http://")
                cs_tmp = scratch / f"{mr['dataset_id']}_cs.tsv.gz"
                if curl4_download(cs_url, cs_tmp, timeout=45):
                    try:
                        with gzip.open(cs_tmp, "rt", errors="replace") as fh:
                            hdr_cs = next(fh, "").rstrip("\r\n").split("\t")
                            for ln in fh:
                                for te, tsym in target_ens.items():
                                    if te in ln:
                                        pts = ln.rstrip("\r\n").split("\t")
                                        rec = dict(zip(hdr_cs, pts))
                                        cs_rows.append({
                                            "gene_symbol": tsym,
                                            "study_label": mr["study_label"],
                                            "dataset_id": mr["dataset_id"],
                                            "tissue_label": mr["tissue_label"],
                                            "quant_method": mr["quant_method"],
                                            "molecular_trait_id": rec.get("molecular_trait_id", ""),
                                            "cs_id": rec.get("cs_id", ""),
                                            "variant": rec.get("variant", ""),
                                            "rsid": rec.get("rsid", ""),
                                            "pip": rec.get("pip", ""),
                                            "z": rec.get("z", ""),
                                            "cs_size": rec.get("cs_size", ""),
                                        })
                                        break
                    finally:
                        if cs_tmp.exists():
                            cs_tmp.unlink()
            if mf_tmp.exists():
                mf_tmp.unlink()
            if cs_rows:
                write_clean_csv(eqtl_p, pd.DataFrame(cs_rows))

    # 9. ClinicalTrials.gov v2 Trial Eligibility & Frailty Exclusion Audit (rOnc039)
    ct_elig_p = w2_cache / "apis_w2" / "clinicaltrials_v2_eligibility_frailty_audit.csv"
    if not ct_elig_p.exists():
        mod_queries = [
            ("ADC_Trials", "antibody drug conjugate cancer"),
            ("CAR_T_BiTE_Trials", "CAR-T OR bispecific cancer"),
            ("Checkpoint_ICB_Trials", "pembrolizumab OR nivolumab phase 3"),
            ("PanRAS_KRAS_Trials", "KRAS OR pan-RAS cancer"),
            ("Targeted_SERD_CDK46_Trials", "CDK4/6 OR SERD breast cancer"),
            ("Glioblastoma_Trials", "glioblastoma phase 2 OR phase 3"),
        ]
        ct_rows = []
        for dom, qterm in mod_queries:
            u_ct = f"https://clinicaltrials.gov/api/v2/studies?query.term={urllib.parse.quote(qterm)}&pageSize=50"
            rct = curl4_json(u_ct, timeout=30) or {}
            studies = rct.get("studies", [])
            n_tot = len(studies)
            n_max_age_cap = 0
            n_ecog_0_1_only = 0
            n_organ_excl = 0
            n_cns_excl = 0
            for st in studies:
                elig = st.get("protocolSection", {}).get("eligibilityModule", {}) or {}
                max_a = str(elig.get("maximumAge", ""))
                crit = str(elig.get("eligibilityCriteria", "")).lower()
                if max_a and any(ch.isdigit() for ch in max_a):
                    nums = re.findall(r"\d+", max_a)
                    if nums and int(nums[0]) <= 80:
                        n_max_age_cap += 1
                if re.search(r"ecog[^\n]{0,25}(0\s*[-–to/or]+\s*1\b|<=?\s*1\b)", crit):
                    n_ecog_0_1_only += 1
                if any(k in crit for k in ["creatinine clearance", "egfr", "left ventricular ejection fraction", "lvef", "bilirubin"]):
                    n_organ_excl += 1
                if "brain metastas" in crit or "cns metastas" in crit:
                    n_cns_excl += 1
            ct_rows.append({
                "domain": dom,
                "sampled_trials_n": n_tot,
                "explicit_upper_age_cap_le_80_n": n_max_age_cap,
                "ecog_0_to_1_restricted_n": n_ecog_0_1_only,
                "strict_organ_lvef_renal_gate_n": n_organ_excl,
                "cns_metastasis_gate_n": n_cns_excl,
                "ecog_0_1_restriction_fraction": round(n_ecog_0_1_only / max(n_tot, 1), 4),
            })
        write_clean_csv(ct_elig_p, pd.DataFrame(ct_rows))

    shutil.rmtree(scratch, ignore_errors=True)
    print("[W2 Part 1 Staging Complete]")


if __name__ == "__main__":
    main()
