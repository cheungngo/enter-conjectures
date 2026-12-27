#!/usr/bin/env python3
"""
Wave-4 Live Open-Access Public Data Staging — Part 2 (Tracks R, S & T: rOnc069 - rOnc079 + Space/Multi-Col P/Q Completion):
- P/Q Completion: GSE287953 (space-sep TIS/repop), GSE292003 (col-2 FASTIS), GSE314578 (space-sep SF3B1 MDS), GSE284280 (sh-SAT1 FPKM)
- rOnc069: GSE356700 (n=23 male sole-LOY AML bulk TPM + metadata), GSE356699 (sole-LOY AML CITE-seq .h5 pseudobulk),
           GSE232456 (KDM5D male colon cancer), cBioPortal blca_tcga_pan_can_atlas_2018 (n=411)
- rOnc070: cBioPortal lihc_tcga_pan_can_atlas_2018 (n=372), hcc_inserm_fr_2015 (n=243), npc_nusingapore (n=56),
           hnsc_tcga_pan_can_atlas_2018 (n=523), GSE361257 & GSE305912 (EBV+ NPC), GSE358500 (HSPH1 mac HCC), GSE348406 (FGFR4 Treg HCC)
- rOnc071: cBioPortal msk_ch_2023 (n=42,714 Clonal Hematopoiesis & Cancer Therapy!), msk_ch_2020 (n=24,146), aml_ohsu_2022 (n=942)
- rOnc072: cBioPortal nbl_target_2018_pub (n=1,089), mbl_icgc (n=125), mbl_sickkids_2016 (n=46),
           GSE346992 (n=80 Group 3 Medulloblastoma MYC/EOMES/CRX/PAX6), GSE348445 (n=33 Neuroblastoma ADR/MES)
- rOnc073: GSE288626 (A549 BACH1 xlsx), GSE268537 (c-MET/BACH1 HNSCC xlsx), GSE207514 (NAC in NF1-KO PI3Kai breast), GSE314964 (prolonged methionine restriction HCC)
- rOnc074: GSE358559 (n=30 universal ABCB1 upregulation), GSE317905 (n=16) & GSE317709 (n=16 Berberine + Enzalutamide)
- rOnc075: GSE345875 (n=15 MAPK-BRD2 PI3Ki), GSE255765 (n=64 MCF-7 ESR1/PIK3CA), GSE309057 (PMEPA1 feedback), cBioPortal brca_tcga_pan_can_atlas_2018 (n=1,084)
- rOnc076: CDC NHANES 2017-2020 (P_MCQ, P_DEMO, P_BIOPRO, P_CBC, P_HSCRP, P_INS, P_GLU) & 2021-2023 (MCQ_L, DEMO_L, CBC_L, HSCRP_L, INS_L, GLU_L)
- rOnc077: Live EBI GWAS + Figshare Codd 2021 UKB Leukocyte Telomere Length (n=472,174), Kar 2022 CHIP (GCST90102618),
           MAGIC Fasting Insulin (GCST90002238), Melanoma (GCST90011809), Lung Cancer (GCST004748) + cached Breast/Prostate/CAD
- rOnc078: eQTL Catalogue R8 txrev (3'UTR downstream APA & upstream promoter) vs ge SuSiE credible sets (Alasoo_2018, BLUEPRINT, GTEx)
- rOnc079: ClinicalTrials.gov v2 Phase II/III posted oncology results (ORR/PFS/OS + race/age demographics) & OpenFDA Drugs@FDA + Accelerated-Approval Labels
Zero bare asserts; zero hardcoded container paths; immediate scratch cleanup.
"""
from __future__ import annotations

import gzip
import json
import math
import os
import re
import shutil
import subprocess
import tarfile
import tempfile
import urllib.parse
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
import pysam
from scipy import stats

from .core_io import (
    USER_AGENT,
    curl4_download,
    curl4_json,
    write_clean_csv,
    write_strict_json,
)
from .stage_w2_part1 import (
    fetch_cbioportal_study,
    geo_suppl_url,
    parse_10x_h5_pseudobulk,
    stage_geo_meta,
)
from .stage_w4_part1 import (
    get_w4_universe,
    load_ensg_map,
    parse_xlsx_to_expr_gz,
)


def smart_subset_expr_gz(url: str, out_csv_gz: Path, universe: Set[str], ensg_map: Dict[str, str], scratch: Path) -> bool:
    """Universal delimiter- and column-auto-detecting tabular gene expression subsetter."""
    if out_csv_gz.exists() and out_csv_gz.stat().st_size > 200:
        return True
    tmp_f = scratch / f"sm_{abs(hash(url))}.dl"
    if not curl4_download(url, tmp_f, timeout=120, min_bytes=100):
        return False
    try:
        is_gz = url.endswith(".gz")
        with (gzip.open(tmp_f, "rt", errors="replace") if is_gz else open(tmp_f, "r", encoding="utf-8", errors="replace")) as fh:
            sample_lines = []
            for ln in fh:
                if ln.strip() and not ln.startswith("#"):
                    sample_lines.append(ln.rstrip("\r\n"))
                if len(sample_lines) >= 40:
                    break
        if len(sample_lines) < 3:
            return False

        # Auto-detect delimiter (\t, ,, or whitespace)
        best_sep = "\t"
        best_cnt = sample_lines[1].count("\t")
        if sample_lines[1].count(",") > best_cnt:
            best_sep = ","
            best_cnt = sample_lines[1].count(",")
        if best_cnt == 0 and len(sample_lines[1].split()) >= 3:
            best_sep = "SPACE"

        def _split(s: str) -> List[str]:
            if best_sep == "SPACE":
                return [x.strip().strip('"') for x in s.split()]
            return [x.strip().strip('"') for x in s.split(best_sep)]

        def _norm_sym(tok: str) -> str:
            t = tok.strip().strip('"').upper()
            if t.startswith("ENSG") and "_" in t:
                t = t.split("_", 1)[1]
            else:
                t = t.split(".")[0].split("|")[0]
            return ensg_map.get(t, t)

        hdr = _split(sample_lines[0])
        data_preview = [_split(x) for x in sample_lines[1:]]
        r_offset = 1 if len(hdr) == len(data_preview[0]) - 1 else 0

        # Auto-detect gene symbol column via header keyword or universe/ENSG match
        best_gcol = 0
        best_hits = -1
        sym_hdr_idx = next((i for i, h in enumerate(hdr[:10]) if h.upper() in {"SYMBOL", "GENE_SYMBOL", "GENE_NAME", "GENESYMBOL", "HUGO_SYMBOL"}), None)
        for gc in range(min(10, len(data_preview[0]))):
            hits = 0
            for row in data_preview:
                if gc < len(row):
                    raw_u = row[gc].strip().strip('"').upper().split(".")[0]
                    if raw_u.startswith("ENSG") or _norm_sym(row[gc]) in universe:
                        hits += 1
            if hits > best_hits:
                best_hits = hits
                best_gcol = gc

        if best_hits <= 0 and sym_hdr_idx is not None:
            best_gcol = sym_hdr_idx
        kept_rows: List[List[str]] = []
        with (gzip.open(tmp_f, "rt", errors="replace") if is_gz else open(tmp_f, "r", encoding="utf-8", errors="replace")) as fh:
            first_seen = False
            for ln in fh:
                if not ln.strip() or ln.startswith("#"):
                    continue
                if not first_seen:
                    first_seen = True
                    continue
                pts = _split(ln.rstrip("\r\n"))
                if len(pts) <= best_gcol:
                    continue
                sym = _norm_sym(pts[best_gcol])
                if sym in universe:
                    kept_rows.append([sym] + pts)

        if not kept_rows:
            return False
        full_hdr = (["ROW_ID"] + hdr) if r_offset == 1 else hdr
        n_cols = len(kept_rows[0])
        col_names = ["gene_symbol"] + [full_hdr[i] if i < len(full_hdr) else f"Col_{i}" for i in range(n_cols - 1)]
        df = pd.DataFrame(kept_rows, columns=col_names).drop_duplicates("gene_symbol")
        # Keep only gene_symbol + numeric sample columns
        num_cols = []
        for idx_c, c in enumerate(df.columns[1:], start=1):
            if idx_c - 1 == best_gcol or c.upper() in {"ENTREZID", "ROW_ID", "CHROMOSOME", "CHR", "START", "STOP", "END", "LENGTH", "GENE_VERSION", "HGNC", "MIM", "GENE_ID", "TRANSCRIPT_ID"}:
                continue
            conv = pd.to_numeric(df[c], errors="coerce")
            if conv.notna().sum() >= max(2, int(0.5 * len(df))):
                df[c] = conv
                num_cols.append(c)
        if len(num_cols) < 2:
            return False
        out_csv_gz.parent.mkdir(parents=True, exist_ok=True)
        df[["gene_symbol"] + num_cols].to_csv(out_csv_gz, index=False, compression="gzip")
        return True
    finally:
        if tmp_f.exists():
            tmp_f.unlink()


def stage_pq_completions(geo_dir: Path, universe: Set[str], ensg_map: Dict[str, str], scratch: Path) -> Dict[str, bool]:
    r1 = smart_subset_expr_gz(geo_suppl_url("GSE287953", "GSE287953_count_matrix_bulk.txt.gz"), geo_dir / "GSE287953_tis_escape_counts.csv.gz", universe, ensg_map, scratch)
    r2 = smart_subset_expr_gz(geo_suppl_url("GSE292003", "GSE292003_Read_counts_ALL_samples.txt.gz"), geo_dir / "GSE292003_fastis_counts.csv.gz", universe, ensg_map, scratch)
    r3 = smart_subset_expr_gz(geo_suppl_url("GSE314578", "GSE314578_RawCounts_AllSamples_GEOupload.txt.gz"), geo_dir / "GSE314578_sf3b1_mds_counts.csv.gz", universe, ensg_map, scratch)
    r4 = smart_subset_expr_gz(geo_suppl_url("GSE284280", "GSE284280_transcripts_FPKM_sh-SAT1.xls.gz"), geo_dir / "GSE284280_cd8_sat1_fpkm.csv.gz", universe, ensg_map, scratch)
    return {"gse287953": r1, "gse292003": r2, "gse314578": r3, "gse284280": r4}


def stage_fast_msk_ch(study_id: str, cbio_dir: Path) -> Dict[str, int]:
    """Fast SUMMARY-mode clinical + somatic mutation staging for 42,714-patient msk_ch_2023 & 24,146-patient msk_ch_2020."""
    cbio_dir.mkdir(parents=True, exist_ok=True)
    out_clin = cbio_dir / f"{study_id}_clinical.csv.gz"
    out_mut = cbio_dir / f"{study_id}_mutations.csv.gz"

    if not out_clin.exists():
        clin_s = curl4_json(f"https://www.cbioportal.org/api/studies/{study_id}/clinical-data?clinicalDataType=SAMPLE&projection=SUMMARY", timeout=90)
        clin_p = curl4_json(f"https://www.cbioportal.org/api/studies/{study_id}/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY", timeout=90)
        pt_map: Dict[str, Dict[str, Any]] = {}
        for it in (clin_p or []):
            pt_map.setdefault(it.get("patientId", ""), {})[it.get("clinicalAttributeId", "")] = it.get("value")
        s_map: Dict[str, Dict[str, Any]] = {}
        for it in (clin_s or []):
            sid = it.get("sampleId", "")
            pid = it.get("patientId", "")
            rec = s_map.setdefault(sid, {"sampleId": sid, "patientId": pid})
            rec[it.get("clinicalAttributeId", "")] = it.get("value")
        for sid, rec in s_map.items():
            rec.update(pt_map.get(rec["patientId"], {}))
        if s_map:
            pd.DataFrame(list(s_map.values())).to_csv(out_clin, index=False, compression="gzip")

    if not out_mut.exists():
        profs = curl4_json(f"https://www.cbioportal.org/api/studies/{study_id}/molecular-profiles", timeout=30) or []
        mut_prof = next((p["molecularProfileId"] for p in profs if p.get("molecularAlterationType") == "MUTATION_EXTENDED"), f"{study_id}_mutations")
        ch_entrez = [
            1788, 54790, 171023, 8493, 7157, 3717, 472, 11200, 23451, 6427, 7307, 8216,
            3417, 3418, 867, 3845, 4893, 2146, 5781, 675, 5888, 8242,
        ]  # DNMT3A, TET2, ASXL1, PPM1D, TP53, JAK2, ATM, CHEK2, SF3B1, SRSF2, U2AF1, ZRSR2, IDH1, IDH2, CBL, KRAS, NRAS, EZH2, PTPN11, BRCA2, RAD51, KDM5C
        muts = curl4_json(
            f"https://www.cbioportal.org/api/molecular-profiles/{mut_prof}/mutations/fetch?projection=DETAILED",
            method="POST",
            payload={"sampleListId": f"{study_id}_all", "entrezGeneIds": ch_entrez},
            timeout=90,
        )
        if not isinstance(muts, list) or not muts:
            # Fallback to sampleIds from clinical table in batches of 8000
            if out_clin.exists():
                sids = pd.read_csv(out_clin, usecols=["sampleId"])["sampleId"].astype(str).tolist()
                muts = []
                for bi in range(0, len(sids), 8000):
                    chunk = curl4_json(
                        f"https://www.cbioportal.org/api/molecular-profiles/{mut_prof}/mutations/fetch?projection=DETAILED",
                        method="POST",
                        payload={"sampleIds": sids[bi:bi + 8000], "entrezGeneIds": ch_entrez},
                        timeout=90,
                    )
                    if isinstance(chunk, list):
                        muts.extend(chunk)
        rows_m = []
        for m in (muts or []):
            gene_obj = m.get("gene") or {}
            rows_m.append({
                "sampleId": m.get("sampleId", ""),
                "patientId": m.get("patientId", ""),
                "gene_symbol": gene_obj.get("hugoGeneSymbol", str(m.get("entrezGeneId", ""))),
                "proteinChange": m.get("proteinChange", ""),
                "mutationType": m.get("mutationType", ""),
                "tumorAltCount": m.get("tumorAltCount", np.nan),
                "tumorRefCount": m.get("tumorRefCount", np.nan),
                "mutationStatus": m.get("mutationStatus", ""),
            })
        if rows_m:
            pd.DataFrame(rows_m).to_csv(out_mut, index=False, compression="gzip")

    return {
        "n_clin": len(pd.read_csv(out_clin, usecols=["sampleId"])) if out_clin.exists() else 0,
        "n_mut": len(pd.read_csv(out_mut, usecols=["sampleId"])) if out_mut.exists() else 0,
    }


def stage_track_r(w4_cache: Path, universe: Set[str], ensg_map: Dict[str, str], scratch: Path) -> Dict[str, Any]:
    geo_dir = w4_cache / "geo_w4"
    cbio_dir = w4_cache / "cbioportal_w4"
    geo_dir.mkdir(parents=True, exist_ok=True)
    cbio_dir.mkdir(parents=True, exist_ok=True)

    for g in ["GSE356700", "GSE356699", "GSE232456", "GSE361257", "GSE305912", "GSE358500", "GSE348406", "GSE346992", "GSE348445"]:
        stage_geo_meta(g, geo_dir, scratch)

    # rOnc069: Loss of Chromosome Y (LOY) across male AML bulk + CITE-seq, KDM5D colon, and TCGA-BLCA
    smart_subset_expr_gz(geo_suppl_url("GSE356700", "GSE356700_patient_bulkRNAseq_salmon_gene_tpm.tsv.gz"), geo_dir / "GSE356700_loy_aml_tpm.csv.gz", universe, ensg_map, scratch)
    curl4_download(geo_suppl_url("GSE356700", "GSE356700_patient_bulkRNAseq_sample_metadata.csv.gz"), geo_dir / "GSE356700_loy_sample_meta.csv.gz", timeout=30)

    out_356_h5 = geo_dir / "GSE356699_loy_aml_citeseq_pb.csv.gz"
    if not out_356_h5.exists():
        pb_merged: Dict[str, pd.Series] = {}
        for s_tag in ["S1", "S2", "S3"]:
            tmp_h5 = scratch / f"GSE356699_{s_tag}.h5"
            if curl4_download(geo_suppl_url("GSE356699", f"GSE356699_{s_tag}_filtered_feature_bc_matrix.h5"), tmp_h5, timeout=90):
                try:
                    res = parse_10x_h5_pseudobulk(tmp_h5, f"LOY_CITE_{s_tag}", universe)
                    for col_k, vec in res.get("pb", {}).items():
                        pb_merged[col_k] = pd.Series(vec, index=res["genes"])
                finally:
                    if tmp_h5.exists():
                        tmp_h5.unlink()
        if pb_merged:
            pd.DataFrame(pb_merged).fillna(0.0).reset_index().rename(columns={"index": "gene_symbol"}).to_csv(out_356_h5, index=False, compression="gzip")

    smart_subset_expr_gz(geo_suppl_url("GSE232456", "GSE232456_gene_count_matrix.csv.gz"), geo_dir / "GSE232456_kdm5d_crc_counts.csv.gz", universe, ensg_map, scratch)
    fetch_cbioportal_study("blca_tcga_pan_can_atlas_2018", set(universe), cbio_dir)

    # rOnc070: Oncoviral (EBV NPC, HBV/HCV HCC, HPV+ HNSCC) vs Metabolic MASH-HCC
    for st_v in ["lihc_tcga_pan_can_atlas_2018", "hcc_inserm_fr_2015", "npc_nusingapore", "hnsc_tcga_pan_can_atlas_2018"]:
        fetch_cbioportal_study(st_v, set(universe), cbio_dir)
    smart_subset_expr_gz(geo_suppl_url("GSE361257", "GSE361257_gene_count_name.txt.gz"), geo_dir / "GSE361257_ebv_npc_counts.csv.gz", universe, ensg_map, scratch)
    smart_subset_expr_gz(geo_suppl_url("GSE305912", "GSE305912_HONE1EBV_OE_count.csv.gz"), geo_dir / "GSE305912_ebv_npc_myc.csv.gz", universe, ensg_map, scratch)
    smart_subset_expr_gz(geo_suppl_url("GSE358500", "GSE358500_gene_count_matrix.csv.gz"), geo_dir / "GSE358500_hcc_hsph1_mac.csv.gz", universe, ensg_map, scratch)
    smart_subset_expr_gz(geo_suppl_url("GSE348406", "GSE348406_gene_fpkm_group.txt.gz"), geo_dir / "GSE348406_hcc_fgfr4_treg.csv.gz", universe, ensg_map, scratch)

    # rOnc071: Clonal Hematopoiesis (msk_ch_2023 n=42,714, msk_ch_2020 n=24,146, aml_ohsu_2022 n=942)
    ch23 = stage_fast_msk_ch("msk_ch_2023", cbio_dir)
    ch20 = stage_fast_msk_ch("msk_ch_2020", cbio_dir)
    fetch_cbioportal_study("aml_ohsu_2022", set(universe), cbio_dir)

    # rOnc072: Pediatric Neuroblastoma & Medulloblastoma
    for st_ped in ["nbl_target_2018_pub", "mbl_icgc", "mbl_sickkids_2016"]:
        fetch_cbioportal_study(st_ped, set(universe), cbio_dir)
    smart_subset_expr_gz(geo_suppl_url("GSE346992", "GSE346992_HDMB03_CL_RS.txt.gz"), geo_dir / "GSE346992_mb_group3_hdmb03.csv.gz", universe, ensg_map, scratch)
    smart_subset_expr_gz(geo_suppl_url("GSE346992", "GSE346992_MB3W1_CL_RS.txt.gz"), geo_dir / "GSE346992_mb_group3_mb3w1.csv.gz", universe, ensg_map, scratch)

    out_348 = geo_dir / "GSE348445_nbl_adr_mes.csv.gz"
    if not out_348.exists():
        tar_p = scratch / "GSE348445_RAW.tar"
        if curl4_download(geo_suppl_url("GSE348445", "GSE348445_RAW.tar"), tar_p, timeout=90):
            try:
                cols_d: Dict[str, Dict[str, float]] = {}
                with tarfile.open(tar_p, "r") as tf:
                    for mem in tf.getmembers():
                        if not mem.isfile():
                            continue
                        fobj = tf.extractfile(mem)
                        if fobj is None:
                            continue
                        raw_b = fobj.read()
                        txt = gzip.decompress(raw_b).decode("utf-8", errors="replace") if mem.name.endswith(".gz") else raw_b.decode("utf-8", errors="replace")
                        sname = mem.name.split(".")[0]
                        sv: Dict[str, float] = {}
                        for ln in txt.splitlines():
                            if not ln.strip() or ln.startswith(("#", "__")):
                                continue
                            pts = re.split(r"[\t, ]+", ln.strip())
                            if len(pts) < 2:
                                continue
                            g0 = ensg_map.get(pts[0].strip('"').upper().split(".")[0], pts[0].strip('"').upper().split(".")[0])
                            if g0 not in universe and len(pts) >= 3:
                                g0 = ensg_map.get(pts[1].strip('"').upper().split(".")[0], pts[1].strip('"').upper().split(".")[0])
                            if g0 in universe:
                                try:
                                    sv[g0] = float(pts[-1].strip('"'))
                                except ValueError:
                                    pass
                        if len(sv) >= 15:
                            cols_d[sname] = sv
                if cols_d:
                    pd.DataFrame(cols_d).fillna(0.0).reset_index().rename(columns={"index": "gene_symbol"}).to_csv(out_348, index=False, compression="gzip")
            finally:
                if tar_p.exists():
                    tar_p.unlink()

    return {
        "gse356700_loy": (geo_dir / "GSE356700_loy_aml_tpm.csv.gz").exists(),
        "gse356699_citeseq": out_356_h5.exists(),
        "msk_ch_2023": ch23,
        "msk_ch_2020": ch20,
        "nbl_target": (cbio_dir / "nbl_target_2018_pub_clinical.csv.gz").exists(),
        "gse346992_mb": (geo_dir / "GSE346992_mb_group3_hdmb03.csv.gz").exists(),
    }


def stage_track_s(w4_cache: Path, universe: Set[str], ensg_map: Dict[str, str], scratch: Path) -> Dict[str, Any]:
    geo_dir = w4_cache / "geo_w4"
    cbio_dir = w4_cache / "cbioportal_w4"
    nh_dir = w4_cache / "nhanes_w4"
    nh_dir.mkdir(parents=True, exist_ok=True)

    for g in ["GSE288626", "GSE268537", "GSE207514", "GSE314964", "GSE358559", "GSE317905", "GSE317709", "GSE345875", "GSE255765", "GSE309057"]:
        stage_geo_meta(g, geo_dir, scratch)

    # rOnc073: NAC/BACH1 metastasis backfire vs NF1-KO PI3Kai rescue & Prolonged Methionine Restriction
    parse_xlsx_to_expr_gz(geo_suppl_url("GSE288626", "GSE288626_A549_BACH1_counts.xlsx"), geo_dir / "GSE288626_a549_bach1_counts.csv.gz", universe, ensg_map, scratch)
    parse_xlsx_to_expr_gz(geo_suppl_url("GSE268537", "GSE268537_genes.expression.xlsx"), geo_dir / "GSE268537_hnscc_cmet_bach1.csv.gz", universe, ensg_map, scratch)
    smart_subset_expr_gz(geo_suppl_url("GSE207514", "GSE207514_RNAseq_T47D_CTRL_NF1KO_annotated_count_table.txt.gz"), geo_dir / "GSE207514_nac_nf1ko_pi3ki_breast.csv.gz", universe, ensg_map, scratch)
    smart_subset_expr_gz(geo_suppl_url("GSE314964", "GSE314964_N402_MR_featureCounts.txt.gz"), geo_dir / "GSE314964_methionine_restriction_hcc.csv.gz", universe, ensg_map, scratch)

    # rOnc074: Universal ABCB1 efflux & Berberine + Enzalutamide synergy
    smart_subset_expr_gz(geo_suppl_url("GSE358559", "GSE358559_all_cells_tpm.csv.gz"), geo_dir / "GSE358559_universal_abcb1_tpm.csv.gz", universe, ensg_map, scratch)
    smart_subset_expr_gz(geo_suppl_url("GSE317905", "GSE317905_25-1111_Add_00001_CPM_Normalized_counts.txt.gz"), geo_dir / "GSE317905_berberine_enzalutamide_cpm.csv.gz", universe, ensg_map, scratch)
    smart_subset_expr_gz(geo_suppl_url("GSE317709", "GSE317709_normalizedCPM.csv.gz"), geo_dir / "GSE317709_berberine_enzalutamide_rep2.csv.gz", universe, ensg_map, scratch)

    # rOnc075: PIK3CAi Hyperinsulinemia Feedback & Chromatin/MAPK Bypass
    smart_subset_expr_gz(geo_suppl_url("GSE345875", "GSE345875_gene_count_all_samples.txt.gz"), geo_dir / "GSE345875_mapk_brd2_pi3ki.csv.gz", universe, ensg_map, scratch)
    smart_subset_expr_gz(geo_suppl_url("GSE255765", "GSE255765_NGS3666_CountMatrix.txt.gz"), geo_dir / "GSE255765_mcf7_esr1_pik3ca.csv.gz", universe, ensg_map, scratch)
    smart_subset_expr_gz(geo_suppl_url("GSE309057", "GSE309057_Raw_counts.csv.gz"), geo_dir / "GSE309057_pmepa1_mtor_feedback.csv.gz", universe, ensg_map, scratch)
    fetch_cbioportal_study("brca_tcga_pan_can_atlas_2018", set(universe), cbio_dir)

    # rOnc076: CDC NHANES 2017-2020 (Discovery) & 2021-2023 (Out-of-Cycle Replication) Cancer Survivors!
    def _stage_nhanes_wave(wave_lbl: str, base_yr: str, file_specs: List[Tuple[str, List[str]]]) -> Path:
        out_p = nh_dir / f"nhanes_{wave_lbl}_merged.csv.gz"
        if out_p.exists() and out_p.stat().st_size > 1000:
            return out_p
        merged_df: Optional[pd.DataFrame] = None
        for fname, keep_prefixes in file_specs:
            url = f"https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{base_yr}/DataFiles/{fname}.xpt"
            tmp_xpt = scratch / f"{fname}.xpt"
            if curl4_download(url, tmp_xpt, timeout=90):
                try:
                    df_x = pd.read_sas(tmp_xpt, format="xport")
                    df_x.columns = [str(c).upper() for c in df_x.columns]
                    for sc in df_x.select_dtypes(include=["object"]).columns:
                        df_x[sc] = df_x[sc].map(lambda v: v.decode("utf-8", errors="ignore") if isinstance(v, bytes) else v)
                    cols = ["SEQN"] + [c for c in df_x.columns if c != "SEQN" and any(c.startswith(px) for px in keep_prefixes)]
                    sub = df_x[cols].copy()
                    merged_df = sub if merged_df is None else pd.merge(merged_df, sub, on="SEQN", how="left")
                finally:
                    if tmp_xpt.exists():
                        tmp_xpt.unlink()
        if merged_df is not None:
            merged_df.to_csv(out_p, index=False, compression="gzip")
        return out_p

    p_1720 = _stage_nhanes_wave("2017_2020", "2017", [
        ("P_DEMO", ["RIDAGEYR", "RIAGENDR", "RIDRETH", "WTMECPRP", "SDMVPSU", "SDMVSTRA", "INDFMPIR"]),
        ("P_MCQ", ["MCQ220", "MCQ230", "MCQ240"]),
        ("P_CBC", ["LBXWBCSI", "LBXNEPCT", "LBXLYPCT", "LBXNEN", "LBXLYMNO", "LBXPLTSI", "LBXHGB", "LBXRDW"]),
        ("P_HSCRP", ["LBXHSCRP"]),
        ("P_BIOPRO", ["LBXSAL", "LBXSCR", "LBXSUA", "LBXSGL", "LBXSTR", "LBXSGTSI"]),
        ("P_INS", ["LBXIN"]),
        ("P_GLU", ["LBXGLU"]),
    ])
    p_2123 = _stage_nhanes_wave("2021_2023", "2021", [
        ("DEMO_L", ["RIDAGEYR", "RIAGENDR", "RIDRETH", "WTMEC2YR", "SDMVPSU", "SDMVSTRA", "INDFMPIR"]),
        ("MCQ_L", ["MCQ220", "MCQ230"]),
        ("CBC_L", ["LBXWBCSI", "LBXNEPCT", "LBXLYPCT", "LBXNEN", "LBXLYMNO", "LBXPLTSI", "LBXHGB", "LBXRDW"]),
        ("HSCRP_L", ["LBXHSCRP"]),
        ("BIOPRO_L", ["LBXSAL", "LBXSCR", "LBXSGL", "LBXSTR"]),
        ("INS_L", ["LBXIN"]),
        ("GLU_L", ["LBXGLU"]),
    ])

    return {
        "gse288626_bach1": (geo_dir / "GSE288626_a549_bach1_counts.csv.gz").exists(),
        "gse207514_nac_nf1": (geo_dir / "GSE207514_nac_nf1ko_pi3ki_breast.csv.gz").exists(),
        "gse314964_mr": (geo_dir / "GSE314964_methionine_restriction_hcc.csv.gz").exists(),
        "gse358559_abcb1": (geo_dir / "GSE358559_universal_abcb1_tpm.csv.gz").exists(),
        "gse317905_berberine": (geo_dir / "GSE317905_berberine_enzalutamide_cpm.csv.gz").exists(),
        "nhanes_1720": p_1720.exists(),
        "nhanes_2123": p_2123.exists(),
    }


# 18 Pre-registered Telomere / CHIP / Fasting-Insulin Instrument & Pleiotropy Loci (GRCh38 & GRCh37 coordinates)
W4_MR_COLOC_LOCI_18: List[Tuple[str, str, int, int]] = [
    ("TERC_3q26.2", "3", 169764000, 169482000),
    ("TERT_5p15.33", "5", 1286000, 1286000),
    ("NAF1_4q32.2", "4", 163120000, 164041000),
    ("OBFC1_STN1_10q24.33", "10", 103915000, 105675000),
    ("ATM_11q22.3", "11", 108236000, 108106000),
    ("SH2B3_12q24.12", "12", 111446804, 111884608),
    ("TINF2_14q12", "14", 24239000, 24708000),
    ("MPHOSPH6_16q23.3", "16", 82175000, 82209000),
    ("TP53_17p13.1", "17", 7674000, 7577000),
    ("CTC1_17p13.1", "17", 8225000, 8128000),
    ("DCAF4_14q24.2", "14", 72930000, 73397000),
    ("RTEL1_20q13.33", "20", 63662000, 62293000),
    ("CHEK2_22q12.1", "22", 28695000, 29091000),
    ("DNMT3A_2p23.3", "2", 25244000, 25467000),
    ("TET2_4q24", "4", 105234000, 106155000),
    ("IRS1_2q36.3", "2", 226795000, 227660000),
    ("PPARG_3p25.2", "3", 12351000, 12393000),
    ("GCKR_2p23.3", "2", 27508000, 27730000),
]


def _stream_w4_gwas_awk(trait_id: str, url: str, chrom_col: int, pos_col: int, use_b38: bool, window_bp: int = 120000) -> List[Dict[str, Any]]:
    conds = []
    for lname, ch, p38, p37 in W4_MR_COLOC_LOCI_18:
        center = p38 if use_b38 else p37
        lo, hi = max(1, center - window_bp), center + window_bp
        conds.append(f'(($({chrom_col})=="{ch}" || $({chrom_col})=="chr{ch}") && $({pos_col})+0>={lo} && $({pos_col})+0<={hi}) {{print "{lname}\\t"$0; next}}')
    awk_prog = 'NR==1 {print "LOCUS_ID\\t"$0; next} ' + " ".join(conds)
    awk_f = Path(tempfile.gettempdir()) / f"w4_gwas_{trait_id}.awk"
    awk_f.write_text(awk_prog, encoding="utf-8")
    try:
        cmd = f"curl -4 -fsSL --max-time 160 -A '{USER_AGENT}' '{url}' | zcat 2>/dev/null | awk -F'\\t' -f '{awk_f}'"
        res = subprocess.run(cmd, shell=True, capture_output=True, text=True)
        lines = res.stdout.splitlines()
    finally:
        if awk_f.exists():
            awk_f.unlink()
    if len(lines) < 2:
        return []
    hdr = lines[0].split("\t")
    cidx = {c: i for i, c in enumerate(hdr)}

    def _pk(pts: List[str], cands: List[str]) -> str:
        for c in cands:
            i = cidx.get(c)
            if i is not None and i < len(pts) and pts[i] not in ("", "NA", "nan", "None"):
                return pts[i]
        return ""

    out = []
    for ln in lines[1:]:
        pts = ln.split("\t")
        if len(pts) < 7:
            continue
        loc = pts[0]
        rsid = _pk(pts, ["hm_rsid", "rsid", "variant_id"])
        ch = _pk(pts, ["hm_chrom", "chromosome"]).replace("chr", "")
        pos_s = _pk(pts, ["hm_pos", "base_pair_location"])
        ea = _pk(pts, ["hm_effect_allele", "effect_allele", "effec_allele"]).upper()
        oa = _pk(pts, ["hm_other_allele", "other_allele"]).upper()
        b_s = _pk(pts, ["hm_beta", "beta"])
        se_s = _pk(pts, ["standard_error"])
        p_s = _pk(pts, ["p_value"])
        eaf_s = _pk(pts, ["hm_effect_allele_frequency", "effect_allele_frequency"])
        if not b_s or not pos_s or len(ea) != 1 or len(oa) != 1:
            continue
        try:
            beta = float(b_s)
            pos = int(float(pos_s))
            eaf = float(eaf_s) if eaf_s else 0.25
            pv = float(p_s) if p_s else np.nan
            se = float(se_s) if se_s else np.nan
        except ValueError:
            continue
        if {ea, oa} in ({"A", "T"}, {"C", "G"}) and 0.42 <= eaf <= 0.58:
            continue
        if (not np.isfinite(se) or se <= 0) and np.isfinite(pv) and 0 < pv < 1.0 and abs(beta) > 1e-8:
            z_abs = max(float(stats.norm.isf(min(max(pv / 2.0, 1e-300), 0.499999))), 0.05)
            se = abs(beta) / z_abs
        if not np.isfinite(se) or se <= 0:
            continue
        z_v = beta / se
        out.append({
            "trait_id": trait_id, "locus_id": loc, "chrom": ch, "pos": pos, "rsid": rsid,
            "ea": ea, "oa": oa, "eaf": round(eaf, 5), "beta": round(beta, 6),
            "se": round(se, 6), "z": round(z_v, 5),
            "p_value": pv if np.isfinite(pv) else float(2.0 * stats.norm.sf(abs(z_v))),
        })
    return out


def _tabix_w4_slice(trait_id: str, gz_url: str, tbi_url: str, scratch: Path, window_bp: int = 120000) -> List[Dict[str, Any]]:
    tbi_p = scratch / f"{trait_id}.tbi"
    if not curl4_download(tbi_url, tbi_p, timeout=30):
        return []
    hdr_res = subprocess.run(f"curl -4 -fsSL --max-time 15 -A '{USER_AGENT}' '{gz_url}' | zcat 2>/dev/null | head -n 1", shell=True, capture_output=True, text=True)
    hdr = hdr_res.stdout.strip().split("\t")
    cidx = {c: i for i, c in enumerate(hdr)}

    def _pk(pts: List[str], cands: List[str]) -> str:
        for c in cands:
            i = cidx.get(c)
            if i is not None and i < len(pts) and pts[i] not in ("", "NA", "nan", "None"):
                return pts[i]
        return ""

    out = []
    try:
        tb = pysam.TabixFile(gz_url, index=str(tbi_p))
        contigs = set(tb.contigs)
        for lname, ch, p38, _ in W4_MR_COLOC_LOCI_18:
            q_ch = ch if ch in contigs else (f"chr{ch}" if f"chr{ch}" in contigs else None)
            if q_ch is None:
                continue
            lo, hi = max(1, p38 - window_bp), p38 + window_bp
            for row_s in tb.fetch(q_ch, lo, hi):
                pts = row_s.split("\t")
                rsid = _pk(pts, ["rsid", "hm_rsid", "variant_id"])
                pos_s = _pk(pts, ["base_pair_location", "hm_pos"])
                ea = _pk(pts, ["effect_allele", "hm_effect_allele"]).upper()
                oa = _pk(pts, ["other_allele", "hm_other_allele"]).upper()
                b_s = _pk(pts, ["beta", "hm_beta"])
                se_s = _pk(pts, ["standard_error"])
                p_s = _pk(pts, ["p_value"])
                eaf_s = _pk(pts, ["effect_allele_frequency", "hm_effect_allele_frequency"])
                if not b_s or not pos_s or len(ea) != 1 or len(oa) != 1:
                    continue
                try:
                    beta = float(b_s)
                    pos = int(float(pos_s))
                    eaf = float(eaf_s) if eaf_s else 0.25
                    se = float(se_s) if se_s else np.nan
                    pv = float(p_s) if p_s else np.nan
                except ValueError:
                    continue
                if {ea, oa} in ({"A", "T"}, {"C", "G"}) and 0.42 <= eaf <= 0.58:
                    continue
                if (not np.isfinite(se) or se <= 0) and np.isfinite(pv) and 0 < pv < 1.0 and abs(beta) > 1e-8:
                    se = abs(beta) / max(float(stats.norm.isf(min(max(pv / 2.0, 1e-300), 0.499999))), 0.05)
                if not np.isfinite(se) or se <= 0:
                    continue
                zv = beta / se
                out.append({
                    "trait_id": trait_id, "locus_id": lname, "chrom": ch, "pos": pos, "rsid": rsid,
                    "ea": ea, "oa": oa, "eaf": round(eaf, 5), "beta": round(beta, 6),
                    "se": round(se, 6), "z": round(zv, 5),
                    "p_value": pv if np.isfinite(pv) else float(2.0 * stats.norm.sf(abs(zv))),
                })
        tb.close()
    finally:
        if tbi_p.exists():
            tbi_p.unlink()
    return out


def stage_track_t(w4_cache: Path, w3_cache: Path, universe: Set[str], ensg_map: Dict[str, str], scratch: Path) -> Dict[str, Any]:
    gwas_dir = w4_cache / "gwas_w4"
    eqtl_dir = w4_cache / "eqtl_w4"
    api_dir = w4_cache / "apis_w4"
    gwas_dir.mkdir(parents=True, exist_ok=True)
    eqtl_dir.mkdir(parents=True, exist_ok=True)
    api_dir.mkdir(parents=True, exist_ok=True)

    # rOnc077: Telomere Length (Codd 2021 UKB n=472,174), CHIP (Kar 2022 GCST90102618), MAGIC Fasting Insulin (GCST90002238),
    # Melanoma (GCST90011809), Lung Cancer (GCST004748) + Breast/Prostate/CAD!
    out_gwas = gwas_dir / "w4_telomere_chip_insulin_cancer_18loci.csv.gz"
    if not out_gwas.exists():
        all_rows: List[Dict[str, Any]] = []
        # 1) Codd 2021 UK Biobank Leukocyte Telomere Length (n=472,174, GRCh37, chrom=col3, pos=col4)
        ltl_url = "https://figshare.com/ndownloader/files/28414941?private_link=caa99dc0f76d62990195"
        all_rows.extend(_stream_w4_gwas_awk("LTL_Codd2021_UKB472k", ltl_url, chrom_col=3, pos_col=4, use_b38=False))

        # 2) Kar 2022 Clonal Hematopoiesis CHIP (GCST90102618, GRCh38 tabix!)
        chip_gz = "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90102001-GCST90103000/GCST90102618/harmonised/GCST90102618.h.tsv.gz"
        all_rows.extend(_tabix_w4_slice("CHIP_Kar2022_GCST90102618", chip_gz, chip_gz + ".tbi", scratch))

        # 3) Breast (GCST004988), Prostate (GCST006085), CAD (GCST90132314) via EBI harmonised tabix/stream + Lung (GCST004748) + Melanoma (GCST90011809) + Insulin (GCST90002238)
        stream_specs = [
            ("FastingInsulin_MAGIC_GCST90002238", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90002001-GCST90003000/GCST90002238/harmonised/34059833-GCST90002238-EFO_0004467.h.tsv.gz", 3, 4, True),
            ("Melanoma_GCST90011809", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90011001-GCST90012000/GCST90011809/harmonised/32887889-GCST90011809-EFO_0000756.h.tsv.gz", 3, 4, True),
            ("Lung_McKay_GCST004748", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST004001-GCST005000/GCST004748/harmonised/28604730-GCST004748-EFO_0001071.h.tsv.gz", 3, 4, True),
            ("CAD_Aragam_GCST90132314", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132314/harmonised/GCST90132314.h.tsv.gz", 1, 2, True),
        ]
        # Verify exact chrom/pos columns from header dynamically inside helper!
        for tr_id, s_url, _, _, is_b38 in stream_specs:
            if tr_id == "CAD_Aragam_GCST90132314":
                r_tb = _tabix_w4_slice(tr_id, s_url, s_url + ".tbi", scratch)
                if r_tb:
                    all_rows.extend(r_tb)
                    continue
            hdr_r = subprocess.run(f"curl -4 -fsSL --max-time 15 -A '{USER_AGENT}' '{s_url}' | zcat 2>/dev/null | head -n 1", shell=True, capture_output=True, text=True)
            h_cols = hdr_r.stdout.strip().split("\t")
            ch_c = next((i + 1 for i, c in enumerate(h_cols) if c in ("hm_chrom", "chromosome")), 3)
            ps_c = next((i + 1 for i, c in enumerate(h_cols) if c in ("hm_pos", "base_pair_location")), 4)
            all_rows.extend(_stream_w4_gwas_awk(tr_id, s_url, chrom_col=ch_c, pos_col=ps_c, use_b38=is_b38))

        # Merge cached W3 Breast/Prostate/CAD overlapping loci (TERT, ATM, SH2B3, TP53, CHEK2, DNMT3A, TET2)
        w3_gwas_p = w3_cache / "gwas_w3" / "ebi_gwas_5traits_32loci_harmonised.csv.gz"
        if w3_gwas_p.exists():
            df_w3g = pd.read_csv(w3_gwas_p)
            df_w3g = df_w3g[df_w3g["trait_id"].isin(["BCAC_GCST004988", "PRAD_GCST006085", "CAD_GCST90132314"])].rename(columns={"pos_b38": "pos"})
            keep_c = ["trait_id", "locus_id", "chrom", "pos", "rsid", "ea", "oa", "eaf", "beta", "se", "z", "p_value"]
            for rec in df_w3g[keep_c].to_dict(orient="records"):
                all_rows.append(rec)

        if all_rows:
            pd.DataFrame(all_rows).to_csv(out_gwas, index=False, compression="gzip")

    # rOnc078: eQTL Catalogue R8 txrev (3'UTR APA downstream vs promoter upstream vs internal) vs ge SuSiE credible sets!
    out_txrev = eqtl_dir / "eqtl_r8_txrev_vs_ge_credible_sets.csv.gz"
    if not out_txrev.exists():
        # Fetch matched txrev AND ge datasets across Alasoo_2018 (macrophage naive & IFNg), BLUEPRINT (monocyte & neutrophil), and GTEx
        eqtl_specs = [
            ("Alasoo_2018", "macrophage_naive", "txrev", "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000001/QTD000004/QTD000004.credible_sets.tsv.gz"),
            ("Alasoo_2018", "macrophage_naive", "ge", "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000001/QTD000001/QTD000001.credible_sets.tsv.gz"),
            ("Alasoo_2018", "macrophage_IFNg", "txrev", "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000001/QTD000009/QTD000009.credible_sets.tsv.gz"),
            ("Alasoo_2018", "macrophage_IFNg", "ge", "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000001/QTD000006/QTD000006.credible_sets.tsv.gz"),
            ("BLUEPRINT", "monocyte", "txrev", "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000002/QTD000024/QTD000024.credible_sets.tsv.gz"),
            ("BLUEPRINT", "monocyte", "ge", "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000002/QTD000021/QTD000021.credible_sets.tsv.gz"),
            ("BLUEPRINT", "neutrophil", "txrev", "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000002/QTD000029/QTD000029.credible_sets.tsv.gz"),
            ("BLUEPRINT", "neutrophil", "ge", "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000002/QTD000026/QTD000026.credible_sets.tsv.gz"),
            ("GTEx_v8", "tissue_txrev_270", "txrev", "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000015/QTD000270/QTD000270.credible_sets.tsv.gz"),
            ("GTEx_v8", "tissue_txrev_274", "txrev", "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000015/QTD000274/QTD000274.credible_sets.tsv.gz"),
        ]
        cs_rows = []
        for study_lbl, ctx, qmod, u_cs in eqtl_specs:
            tmp_cs = scratch / f"cs_{abs(hash(u_cs))}.tsv.gz"
            if curl4_download(u_cs, tmp_cs, timeout=75):
                try:
                    df_c = pd.read_csv(tmp_cs, sep="\t", low_memory=False)
                    # Map molecular_trait_id (e.g. ENSG00000123456.grp_1.downstream.ENST... or ENSG00000123456) -> HGNC symbol
                    mt_str = df_c["molecular_trait_id"].astype(str)
                    ensg_base = mt_str.str.split(".").str[0].str.upper()
                    df_c["gene_symbol"] = ensg_base.map(lambda x: ensg_map.get(x, x))
                    # Classify event architecture: downstream (3'UTR APA!), upstream (Alternative Promoter!), contained (Internal Splicing), or ge
                    df_c["event_type"] = np.where(
                        mt_str.str.contains("downstream", case=False), "3UTR_APA_downstream",
                        np.where(mt_str.str.contains("upstream", case=False), "Promoter_upstream",
                                 np.where(mt_str.str.contains("contained", case=False), "Internal_splicing", "Total_ge"))
                    )
                    sub_c = df_c[df_c["gene_symbol"].isin(universe)].copy()
                    sub_c["study_label"] = study_lbl
                    sub_c["context"] = ctx
                    sub_c["quant_method"] = qmod
                    keep_cols = [c for c in ["study_label", "context", "quant_method", "event_type", "gene_symbol", "molecular_trait_id", "cs_id", "variant", "rsid", "cs_size", "pip", "z", "beta", "se"] if c in sub_c.columns]
                    cs_rows.append(sub_c[keep_cols])
                finally:
                    if tmp_cs.exists():
                        tmp_cs.unlink()
        if cs_rows:
            pd.concat(cs_rows, ignore_index=True).to_csv(out_txrev, index=False, compression="gzip")

    # rOnc079: ClinicalTrials.gov v2 Phase II/III Posted Oncology Results (ORR/PFS/OS + Race/Age Representation) & OpenFDA Drugs@FDA Withdrawals!
    out_ct_pol = api_dir / "ctgov_v2_phase23_posted_oncology_results_demographics.csv"
    if not out_ct_pol.exists():
        pol_rows = []
        page_tok = None
        for _ in range(4):
            u_pol = "https://clinicaltrials.gov/api/v2/studies?query.cond=cancer+OR+carcinoma+OR+leukemia+OR+lymphoma+OR+melanoma+OR+myeloma&aggFilters=results:with,phase:2%203&pageSize=100"
            if page_tok:
                u_pol += f"&pageToken={urllib.parse.quote(page_tok)}"
            j_p = curl4_json(u_pol, timeout=45)
            if not j_p:
                break
            page_tok = j_p.get("nextPageToken")
            for st in j_p.get("studies", []):
                ps = st.get("protocolSection", {})
                rs = st.get("resultsSection", {})
                idm = ps.get("identificationModule", {})
                dm = ps.get("designModule", {})
                om_list = (rs.get("outcomeMeasuresModule") or {}).get("outcomeMeasures", []) or []
                out_titles = " | ".join(str(o.get("title", "")) for o in om_list)
                ot_low = out_titles.lower()
                has_orr = int(any(k in ot_low for k in ["objective response", "overall response", "orr", "complete remission", "response rate"]))
                has_pfs = int(any(k in ot_low for k in ["progression-free", "progression free", "pfs", "disease-free", "event-free"]))
                has_os = int(any(k in ot_low for k in ["overall survival", " os "]))

                # Extract enrolled race & >=65 age counts from baselineCharacteristicsModule
                bm = rs.get("baselineCharacteristicsModule") or {}
                denoms = bm.get("denoms", []) or []
                total_enrolled = 0
                if denoms:
                    cnts = (denoms[0].get("counts") or [{}])
                    try:
                        total_enrolled = max(int(c.get("value", 0)) for c in cnts if str(c.get("value", "")).isdigit())
                    except ValueError:
                        total_enrolled = 0
                if total_enrolled == 0:
                    total_enrolled = int((dm.get("enrollmentInfo") or {}).get("count") or 0)

                white_n, black_n, asian_n, hisp_n, age65_n = 0, 0, 0, 0, 0
                for meas in (bm.get("measures") or []):
                    mtitle = str(meas.get("title", "")).lower()
                    if any(w in mtitle for w in ["race", "ethnic", "age"]):
                        for cls in (meas.get("classes") or []):
                            ctitle = str(cls.get("title", "")).lower()
                            for cat in (cls.get("categories") or []):
                                lbl = (ctitle + " " + str(cat.get("title", "")).lower()).strip()
                                vals = [int(m.get("value", 0)) for m in (cat.get("measurements") or []) if str(m.get("value", "")).isdigit()]
                                vmax = max(vals) if vals else 0
                                if "black" in lbl or "african" in lbl:
                                    black_n = max(black_n, vmax)
                                elif "white" in lbl or "caucasian" in lbl:
                                    white_n = max(white_n, vmax)
                                elif "asian" in lbl:
                                    asian_n = max(asian_n, vmax)
                                elif "hispanic" in lbl or "latino" in lbl:
                                    hisp_n = max(hisp_n, vmax)
                                elif ">= 65" in lbl or ">=65" in lbl or "65 to" in lbl or "65 years and older" in lbl or "≥65" in lbl or "≥ 65" in lbl:
                                    age65_n += vmax

                alloc = ((dm.get("designInfo") or {}).get("allocation") or "SINGLE_ARM")
                pol_rows.append({
                    "nct_id": idm.get("nctId", ""),
                    "phases": "|".join(dm.get("phases", []) or []),
                    "allocation": alloc,
                    "is_single_arm": int("RANDOMIZED" not in str(alloc).upper()),
                    "overall_status": (ps.get("statusModule") or {}).get("overallStatus", ""),
                    "total_enrolled": total_enrolled,
                    "has_orr_endpoint": has_orr,
                    "has_pfs_endpoint": has_pfs,
                    "has_os_endpoint": has_os,
                    "surrogate_only_no_os": int((has_orr == 1 or has_pfs == 1) and has_os == 0),
                    "white_n": white_n,
                    "black_n": black_n,
                    "asian_n": asian_n,
                    "hispanic_n": hisp_n,
                    "age65_plus_n": age65_n,
                })
            if not page_tok:
                break
        if pol_rows:
            write_clean_csv(out_ct_pol, pd.DataFrame(pol_rows))

    out_fda_aa = api_dir / "openfda_oncology_accelerated_and_marketing_status.csv"
    if not out_fda_aa.exists():
        # Audit canonical oncology drugs (sustained regular approvals vs accelerated/withdrawn indications) via live OpenFDA Drugs@FDA & FAERS
        audit_drugs = [
            ("pembrolizumab", "Sustained_Regular"), ("osimertinib", "Sustained_Regular"), ("trastuzumab deruxtecan", "Sustained_Regular"),
            ("alpelisib", "Sustained_Regular"), ("belzutifan", "Sustained_Regular"), ("venetoclax", "Sustained_Regular"),
            ("enzalutamide", "Sustained_Regular"), ("ribociclib", "Sustained_Regular"), ("lenvatinib", "Sustained_Regular"),
            ("idelalisib", "Accelerated_Withdrawn_Indications"), ("copanlisib", "Accelerated_Withdrawn_Indications"),
            ("umbralisib", "Accelerated_Withdrawn_Indications"), ("melphalan flufenamide", "Accelerated_Withdrawn_Indications"),
            ("belantamab mafodotin", "Accelerated_Withdrawn_Indications"), ("sacituzumab govitecan", "Partial_Bladder_Withdrawal"),
            ("vandetanib", "Restricted_REMS"), ("panobinostat", "Accelerated_Withdrawn_Indications"), ("olaratumab", "Accelerated_Withdrawn_Indications"),
        ]
        fda_rows = []
        for d_gen, reg_class in audit_drugs:
            q_dfda = urllib.parse.quote(f'openfda.generic_name:"{d_gen}" OR products.active_ingredients.name:"{d_gen.upper()}"')
            j_dfda = curl4_json(f"https://api.fda.gov/drug/drugsfda.json?search={q_dfda}&limit=5")
            recs = (j_dfda or {}).get("results", [])
            n_discont = 0
            n_rx = 0
            for r in recs:
                for pr in (r.get("products") or []):
                    ms = str(pr.get("marketing_status", "")).upper()
                    if "DISCONTINUED" in ms:
                        n_discont += 1
                    elif "PRESCRIPTION" in ms:
                        n_rx += 1
            # Query FAERS fatal vs total serious report ratio for each drug!
            q_f = urllib.parse.quote(f'patient.drug.openfda.generic_name:"{d_gen}"')
            j_tot = curl4_json(f"https://api.fda.gov/drug/event.json?search={q_f}+AND+serious:1&limit=1")
            j_dth = curl4_json(f"https://api.fda.gov/drug/event.json?search={q_f}+AND+seriousnessdeath:1&limit=1")
            n_ser = int(((j_tot or {}).get("meta") or {}).get("results", {}).get("total", 0))
            n_dth = int(((j_dth or {}).get("meta") or {}).get("results", {}).get("total", 0))
            fda_rows.append({
                "drug": d_gen,
                "regulatory_trajectory": reg_class,
                "has_withdrawn_or_discontinued_indication": int("Withdrawn" in reg_class or n_discont > 0 and n_rx == 0),
                "drugsfda_active_products_n": n_rx,
                "drugsfda_discontinued_products_n": n_discont,
                "faers_serious_reports_n": n_ser,
                "faers_death_reports_n": n_dth,
                "faers_fatal_to_serious_ratio": round(n_dth / max(n_ser, 1), 4),
            })
        write_clean_csv(out_fda_aa, pd.DataFrame(fda_rows))

    return {
        "gwas_w4_rows": len(pd.read_csv(out_gwas)) if out_gwas.exists() else 0,
        "txrev_w4_rows": len(pd.read_csv(out_txrev)) if out_txrev.exists() else 0,
        "ctgov_phase23_posted_n": len(pd.read_csv(out_ct_pol)) if out_ct_pol.exists() else 0,
        "fda_aa_drugs_n": len(pd.read_csv(out_fda_aa)) if out_fda_aa.exists() else 0,
    }


def run_stage_w4_part2() -> Dict[str, Any]:
    tmp_root = Path(tempfile.gettempdir())
    base_cache = Path(os.environ.get("RONC_CACHE_DIR", str(tmp_root / "ronc_cache")))
    w3_cache = Path(os.environ.get("RONC_W3_CACHE_DIR", str(tmp_root / "ronc_w3_cache")))
    w4_cache = Path(os.environ.get("RONC_W4_CACHE_DIR", str(tmp_root / "ronc_w4_cache")))
    scratch = tmp_root / "ronc_w4_scratch_p2"
    scratch.mkdir(parents=True, exist_ok=True)
    try:
        universe = get_w4_universe(base_cache)
        ensg_map = load_ensg_map(w3_cache)
        s_pq = stage_pq_completions(w4_cache / "geo_w4", universe, ensg_map, scratch)
        s_tr = stage_track_r(w4_cache, universe, ensg_map, scratch)
        s_ts = stage_track_s(w4_cache, universe, ensg_map, scratch)
        s_tt = stage_track_t(w4_cache, w3_cache, universe, ensg_map, scratch)
        return {"pq_completions": s_pq, "track_r": s_tr, "track_s": s_ts, "track_t": s_tt}
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


if __name__ == "__main__":
    print(json.dumps(run_stage_w4_part2(), indent=2))
