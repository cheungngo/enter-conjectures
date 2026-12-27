#!/usr/bin/env python3
"""
Wave-4 Live Open-Access Public Data Staging — Part 1 (Tracks P & Q: rOnc061 - rOnc068 + Shared W4 GTEx/DepMap/PRISM/FAERS):
- Shared W4: Expanded GTEx v8 54-tissue median TPM, DepMap 24Q4 CRISPR/CN/Model subset for Wave-4 genes,
             Broad PRISM 24Q2 Wave-4 degraders/senolytics/ferroptosis/PI3Ki/phytochemicals, OpenFDA FAERS True-PS,
             ChEMBL direct ID + PubChem PUG-REST compound properties, ClinicalTrials.gov v2 registries.
- rOnc061: GSE329452 (TRI-611 brain-penetrant ALK glue), GSE313810 (BRD4 degrader), GSE309747 (PRMT7 PROTAC), GSE332748 (PAX3::FOXO1 PROTAC)
- rOnc062: cBioPortal mds_iwg_2022 (n=3,323), cll_broad_2022 (n=1,154), uvm_tcga_pan_can_atlas_2018 (n=80),
           GSE280925 (RBM39 degradation in AML), GSE314578 (SF3B1-mutant MDS), GSE312205 (splicing -> DDR collapse)
- rOnc063: GSE324039 (n=35 human ccRCC HIF-2a blockade), GSE290779 (BMAL1-HIF2a PT2399),
           cBioPortal kirc_tcga_pan_can_atlas_2018 (n=512), kirp_tcga_pan_can_atlas_2018 (n=283), kich_tcga_pan_can_atlas_2018 (n=65), ccrcc_dfci_2019 (n=35)
- rOnc064: GSE287953 (n=45 reversible TIS escape), GSE316754 (n=24 prostate senolytics), GSE292003 (n=24 FASTIS)
- rOnc065: GSE328510 (n=21), GSE328509 (n=12), GSE328511 (n=6) (GLP1R agonism boosting CAR-NK!), GSE349394 (GITRL-CAR-NK), GSE300552 (DYRK1A-CD47)
- rOnc066: GSE314096 (n=20 PMN-MDSC neutrophil ferroptosis), GSE284280 (SAT1 & IFN-g CD8 exhaustion), cBioPortal luad_tcga_pan_can_atlas_2018 (n=566)
- rOnc067: GSE295992 (n=147 systemic STING agonist), GSE275437 (FLASH vs CONV iron/lipid peroxidation), GSE311001 (n=28 human cortical organoids photon vs proton), GSE306599
- rOnc068: GSE233242 (n=86 tumor circadian clock & prognosis), GSE295834 (REV-ERBa plasticity), cBioPortal skcm_dfci_2015 & skcm_tcga_pan_can_atlas_2018
Zero bare asserts; zero hardcoded container paths; immediate scratch cleanup.
"""
from __future__ import annotations

import gzip
import json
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
    stage_geo_meta,
    subset_tabular_gz,
)
from .stage_w3_part1 import get_w3_universe

W4_EXTRA_GENES: Set[str] = {
    # Track P: Degraders, UPS, Spliceosome, ccRCC HIF2A, Senolytics
    "CRBN", "VHL", "DCAF15", "DCAF16", "DDB1", "CUL4A", "CUL4B", "CUL2", "ELOB", "ELOC",
    "UBE2M", "UBE2D1", "UBE2G1", "CAND1", "COPS5", "COPS6", "NEDD8", "USP7",
    "RBM39", "ZCCHC10", "SF3B1", "SRSF2", "U2AF1", "U2AF2", "ZRSR2", "PRPF8", "BRD9", "CDK8",
    "COASY", "ABCB7", "TARDBP", "UNC13A", "STMN2", "BRD4", "BRD2", "BRD3", "PRMT7", "GSPT1",
    "EPAS1", "HIF1A", "ARNT", "ARNTL", "PBRM1", "SETD2", "KDM5C", "FH", "MET", "NDUFA4L2", "EPO", "PTHLH",
    "BCL2L1", "BCL2", "MCL1", "BCL2A1", "BAX", "BAK1", "FASN", "SCD", "ACACA", "SREBF1", "C1S", "DSP",
    # Track Q: CAR-NK, CD47, Ferroptosis/Disulfidptosis, FLASH/STING/Proton, Circadian
    "CD47", "SIRPA", "DYRK1A", "CALR", "KLRC1", "KLRC2", "KLRD1", "KLRK1", "NCR1", "NCR3",
    "FCGR3A", "HLA-E", "MICA", "MICB", "TNFSF18", "TNFRSF18", "FASLG", "LAMP1",
    "NCKAP1", "CYFIP1", "WASF2", "ABI2", "BRK1", "RPN1", "SLC2A1", "SLC2A3", "G6PD", "PGD",
    "PTGS2", "ALOX5", "ALOX12", "ALOX15", "ACSL3", "DHODH", "TXNRD1", "GSS",
    "TREX1", "ENPP1", "NT5E", "ENTPD1", "IRF3", "TBK1", "IFNB1", "CRTC2", "XRCC5", "XRCC6",
    "CLOCK", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2", "RORA", "RORC", "DBP", "TEF", "ICAM1", "VCAM1",
    # Track R: LOY chrY + PAR1, Viral vs MASH HCC, CHIP, Pediatric Neuroblastoma/Medulloblastoma
    "RPS4Y1", "KDM5D", "UTY", "DDX3Y", "USP9Y", "ZFY", "EIF1AY", "TMSB4Y", "NLGN4Y", "PRKY",
    "CD99", "CSF2RA", "IL3RA", "CRLF2", "SLC25A6", "ASMTL", "P2RY8", "SHOX", "AKAP17A", "DHRSX",
    "BST2", "TRIM5", "SAMHD1", "IFITM1", "IFITM2", "IFITM3", "MX2", "RSAD2", "CXCR6", "BATF3", "XCL1", "XCR1",
    "CTNNB1", "AXIN1", "GLUL", "LGR5", "TBX3", "HSPH1", "ALB", "AFP",
    "SRSF2", "JAK2", "MPL", "CALR", "CBL", "BCOR", "STAG2", "RAD21", "SMC3", "EZH2", "IDH1", "IDH2",
    "MYCN", "PHOX2B", "HAND2", "ISL1", "GATA3", "ALK", "B4GALNT1", "ST8SIA1",
    "PRRX1", "NOTCH1", "NOTCH2", "YAP1", "WWTR1", "CRX", "OTX2", "EOMES", "PAX6", "NPR3", "KCNA1", "GAD1",
    # Track S & T: NAC/BACH1, Methionine Restriction, PXR/CYP3A4/ABCB1, PIK3CA/Insulin, APA txrev
    "BACH1", "NFE2L2", "KEAP1", "MAFG", "MAFK", "SQSTM1", "SESN2", "EIF2AK4", "PSAT1", "PHGDH", "SHMT2",
    "NR1I2", "NR1I3", "CYP3A4", "CYP3A5", "CYP2C9", "CYP2C19", "CYP2D6", "ABCB1", "ABCG2", "ABCC1", "SLCO1B1",
    "INSR", "IGF1R", "IRS1", "IRS2", "AKT1", "AKT2", "MTOR", "RICTOR", "RPTOR", "PMEPA1", "NF1",
    "NUDT21", "CPSF6", "CPSF1", "CPSF2", "PCF11", "CSTF2", "CSTF2T", "PABPN1",
    "RTEL1", "STN1", "OBFC1", "PARN", "NAF1", "DCAF4", "CTC1", "SH2B3", "TCL1A",
}


def get_w4_universe(base_cache: Path) -> Set[str]:
    return get_w3_universe(base_cache) | set(W4_EXTRA_GENES)


def load_ensg_map(w3_cache: Path) -> Dict[str, str]:
    p = w3_cache / "apis_w3" / "ensg_to_hgnc_gtex56k.json.gz"
    if p.exists():
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            return json.load(fh)
    return {}


def parse_xlsx_to_expr_gz(url: str, out_csv_gz: Path, universe: Set[str], ensg_map: Dict[str, str], scratch: Path) -> bool:
    if out_csv_gz.exists() and out_csv_gz.stat().st_size > 200:
        return True
    tmp_x = scratch / f"xl_{abs(hash(url))}.xlsx"
    if not curl4_download(url, tmp_x, timeout=90, min_bytes=200):
        return False
    try:
        xl = pd.ExcelFile(tmp_x)
        best_df = pd.DataFrame()
        for sh in xl.sheet_names:
            df_sh = xl.parse(sh)
            if df_sh.empty or df_sh.shape[1] < 2:
                continue
            for col in df_sh.columns[:5]:
                syms = []
                for v in df_sh[col]:
                    raw = str(v).strip().upper().split(".")[0].split("|")[0]
                    syms.append(ensg_map.get(raw, raw))
                hits = sum(1 for s in syms if s in universe)
                if hits > len(best_df):
                    sub = df_sh.copy()
                    sub["gene_symbol"] = syms
                    sub = sub[sub["gene_symbol"].isin(universe)].drop_duplicates("gene_symbol")
                    num_cols = []
                    for c in sub.columns:
                        if c == "gene_symbol" or c == col:
                            continue
                        conv = pd.to_numeric(sub[c], errors="coerce")
                        if conv.notna().sum() >= max(3, int(0.4 * len(sub))):
                            sub[c] = conv
                            num_cols.append(c)
                    if len(num_cols) >= 2:
                        best_df = sub[["gene_symbol"] + num_cols]
        if not best_df.empty:
            out_csv_gz.parent.mkdir(parents=True, exist_ok=True)
            best_df.to_csv(out_csv_gz, index=False, compression="gzip")
            return True
    finally:
        if tmp_x.exists():
            tmp_x.unlink()
    return False


def stage_shared_w4_portals(w4_cache: Path, w3_cache: Path, w2_cache: Path, universe: Set[str], scratch: Path) -> Dict[str, Any]:
    api_dir = w4_cache / "apis_w4"
    func_dir = w4_cache / "functional_w4"
    api_dir.mkdir(parents=True, exist_ok=True)
    func_dir.mkdir(parents=True, exist_ok=True)

    # 1) GTEx v8 54-tissue median TPM expanded to full W4 universe
    out_gtex = api_dir / "gtex_v8_54tissue_w4_universe.csv.gz"
    if not out_gtex.exists():
        gtex_url = "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"
        tmp_g = scratch / "gtex_v8_w4.gct.gz"
        if curl4_download(gtex_url, tmp_g, timeout=120):
            try:
                rows = []
                hdr = None
                with gzip.open(tmp_g, "rt", errors="replace") as fh:
                    next(fh, None)
                    next(fh, None)
                    for ln in fh:
                        pts = ln.rstrip("\r\n").split("\t")
                        if hdr is None:
                            hdr = pts
                            continue
                        if len(pts) < 4:
                            continue
                        sym = pts[1].strip().upper()
                        if sym in universe:
                            rows.append([sym] + pts[2:])
                if hdr and rows:
                    df_g = pd.DataFrame(rows, columns=["gene_symbol"] + hdr[2:]).drop_duplicates("gene_symbol")
                    df_g.to_csv(out_gtex, index=False, compression="gzip")
            finally:
                if tmp_g.exists():
                    tmp_g.unlink()

    # 2) DepMap 24Q4 (Figshare 27993248): Model.csv, CRISPRGeneEffect.csv, OmicsCNGene.csv for W4 universe
    out_mod = func_dir / "DepMap24Q4_Model.csv.gz"
    out_cri = func_dir / "DepMap24Q4_w4_crispr.csv.gz"
    out_cn = func_dir / "DepMap24Q4_w4_cn.csv.gz"
    if not (out_mod.exists() and out_cri.exists()):
        art = curl4_json("https://api.figshare.com/v2/articles/27993248")
        files_map = {f["name"]: f["download_url"] for f in (art or {}).get("files", [])}
        if "Model.csv" in files_map and not out_mod.exists():
            tmp_m = scratch / "Model.csv"
            if curl4_download(files_map["Model.csv"], tmp_m, timeout=90):
                try:
                    df_m = pd.read_csv(tmp_m, low_memory=False)
                    df_m.to_csv(out_mod, index=False, compression="gzip")
                finally:
                    if tmp_m.exists():
                        tmp_m.unlink()
        for fn_src, out_dest in [("CRISPRGeneEffect.csv", out_cri), ("OmicsCNGene.csv", out_cn)]:
            if fn_src in files_map and not out_dest.exists():
                tmp_c = scratch / fn_src
                if curl4_download(files_map[fn_src], tmp_c, timeout=180):
                    try:
                        with open(tmp_c, "r", encoding="utf-8", errors="replace") as fh:
                            hdr_line = fh.readline().rstrip("\r\n")
                        cols = hdr_line.split(",")
                        keep_idx = [0]
                        rename_map = {cols[0]: "ModelID"}
                        for idx, c in enumerate(cols[1:], start=1):
                            g = c.split(" ")[0].strip().strip('"').upper()
                            if g in universe and g not in rename_map.values():
                                keep_idx.append(idx)
                                rename_map[c] = g
                        df_sub = pd.read_csv(tmp_c, usecols=keep_idx, low_memory=False).rename(columns=rename_map)
                        df_sub.to_csv(out_dest, index=False, compression="gzip")
                    finally:
                        if tmp_c.exists():
                            tmp_c.unlink()

    # 3) Broad PRISM Repurposing 24Q2 (Figshare 25917643): extract Wave-4 drugs!
    out_prism_meta = api_dir / "prism_24q2_w4_compounds_matched.csv"
    out_prism_mat = func_dir / "prism_24q2_w4_drug_matrix.csv.gz"
    if not out_prism_mat.exists():
        art_p = curl4_json("https://api.figshare.com/v2/articles/25917643")
        f_p = {f["name"]: f["download_url"] for f in (art_p or {}).get("files", [])}
        comp_df = None
        w2_comp_p = w2_cache / "prism_lincs" / "prism_24q2_compounds.csv.gz"
        if w2_comp_p.exists():
            comp_df = pd.read_csv(w2_comp_p, low_memory=False)
        else:
            trt_Key = next((k for k in f_p if "treatment" in k.lower() or "compound" in k.lower()), None)
            if trt_Key:
                tmp_t = scratch / "prism_trt.csv"
                if curl4_download(f_p[trt_Key], tmp_t, timeout=60):
                    comp_df = pd.read_csv(tmp_t, low_memory=False)
                    tmp_t.unlink()
        target_drugs = [
            "DBET6", "DBET1", "ARV-825", "MZ1", "INDISULAM", "E7820", "LENALIDOMIDE", "POMALIDOMIDE", "IBERDOMIDE", "CC-885",
            "NAVITOCLAX", "ABT-737", "VENETOCLAX", "A-1331852", "A-1155463", "FISETIN", "QUERCETIN", "DASATINIB", "DAPORINAD", "FK866",
            "RSL3", "ML210", "ML162", "ERASTIN", "FIN56", "SULFASALAZINE", "SORAFENIB",
            "ALPELISIB", "BYL719", "INAVOLISIB", "GDC-0077", "CAPIVASERTIB", "IPATASERTIB", "COPANLISIB", "IDELALISIB",
            "BELZUTIFAN", "PT2385", "PT2399", "ENZALUTAMIDE", "ABIRATERONE", "DAROLUTAMIDE",
            "BERBERINE", "CURCUMIN", "RESVERATROL", "EPIGALLOCATECHIN", "EGCG", "ARTEMISININ", "DIHYDROARTEMISININ", "HYPERFORIN", "ACETYLCYSTEINE",
        ]
        if comp_df is not None:
            name_col = next((c for c in comp_df.columns if "name" in c.lower()), comp_df.columns[0])
            id_col = next((c for c in comp_df.columns if "column_name" in c.lower() or "broad_id" in c.lower() or "id" in c.lower()), comp_df.columns[0])
            pat = "|".join(re.escape(x) for x in target_drugs)
            m_comp = comp_df[comp_df[name_col].astype(str).str.upper().str.contains(pat, regex=True, na=False)].copy()
            write_clean_csv(out_prism_meta, m_comp)
            mat_key = next((k for k in f_p if "matrix" in k.lower() or "logfold_change" in k.lower() or "collapsed" in k.lower()), None)
            if mat_key and not m_comp.empty:
                tmp_mat = scratch / "prism_mat.csv"
                if curl4_download(f_p[mat_key], tmp_mat, timeout=180):
                    try:
                        with open(tmp_mat, "r", encoding="utf-8", errors="replace") as fh:
                            hdr_cols = [c.strip().strip('"') for c in fh.readline().rstrip("\r\n").split(",")]
                        want_ids = set(m_comp[id_col].astype(str).str.strip())
                        # Check if drugs are columns or rows
                        col_hits = [0] + [i for i, c in enumerate(hdr_cols[1:], start=1) if c in want_ids or any(c.startswith(w) for w in want_ids)]
                        if len(col_hits) >= 3:
                            df_pm = pd.read_csv(tmp_mat, usecols=col_hits, low_memory=False)
                            df_pm = df_pm.rename(columns={df_pm.columns[0]: "ModelID"})
                            df_pm.to_csv(out_prism_mat, index=False, compression="gzip")
                        else:
                            # Drugs as rows, cell lines as columns
                            kept = []
                            with open(tmp_mat, "r", encoding="utf-8", errors="replace") as fh:
                                hdr_l = fh.readline().rstrip("\r\n").split(",")
                                for ln in fh:
                                    c0 = ln.split(",", 1)[0].strip().strip('"')
                                    if c0 in want_ids or any(c0.startswith(w) for w in want_ids):
                                        kept.append([x.strip().strip('"') for x in ln.rstrip("\r\n").split(",")])
                            if kept:
                                df_tr = pd.DataFrame(kept, columns=hdr_l[:len(kept[0])]).set_index(hdr_l[0]).T.reset_index().rename(columns={"index": "ModelID"})
                                df_tr.to_csv(out_prism_mat, index=False, compression="gzip")
                    finally:
                        if tmp_mat.exists():
                            tmp_mat.unlink()

    # 4) ChEMBL Direct ID + PubChem PUG-REST + OpenFDA FAERS True-PS Wave-4 Safety Matrix
    out_chem = api_dir / "chembl_pubchem_w4_compounds.json"
    if not out_chem.exists():
        chem_payload: Dict[str, Any] = {}
        chembl_belz = curl4_json("https://www.ebi.ac.uk/chembl/api/data/molecule/CHEMBL4297434.json")
        if chembl_belz:
            chem_payload["belzutifan_chembl"] = {
                "chembl_id": chembl_belz.get("molecule_chembl_id"),
                "pref_name": chembl_belz.get("pref_name"),
                "max_phase": chembl_belz.get("max_phase"),
                "properties": chembl_belz.get("molecule_properties"),
            }
        for cname in ["belzutifan", "vepdegestrant", "navitoclax", "venetoclax", "alpelisib", "inavolisib", "berberine", "enzalutamide", "indisulam"]:
            pc = curl4_json(
                f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{cname}/property/MolecularFormula,MolecularWeight,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount/JSON"
            )
            props = ((pc or {}).get("PropertyTable", {}).get("Properties") or [{}])[0]
            chem_payload[cname] = props
        write_strict_json(out_chem, chem_payload)

    out_faers = api_dir / "openfda_faers_w4_true_ps_safety.csv"
    if not out_faers.exists():
        drugs_w4 = [
            ("belzutifan", ["ANAEMIA", "ANEMIA", "HYPOXIA", "FATIGUE"]),
            ("navitoclax", ["THROMBOCYTOPENIA", "PLATELET COUNT DECREASED", "NEUTROPENIA"]),
            ("venetoclax", ["THROMBOCYTOPENIA", "PLATELET COUNT DECREASED", "NEUTROPENIA"]),
            ("magrolimab", ["ANAEMIA", "HAEMOLYTIC ANAEMIA", "HEMOLYTIC ANEMIA", "INFUSION RELATED REACTION"]),
            ("alpelisib", ["HYPERGLYCAEMIA", "HYPERGLYCEMIA", "DIABETIC KETOACIDOSIS", "RASH"]),
            ("inavolisib", ["HYPERGLYCAEMIA", "HYPERGLYCEMIA", "DIABETIC KETOACIDOSIS", "STOMATITIS"]),
            ("capivasertib", ["HYPERGLYCAEMIA", "HYPERGLYCEMIA", "DIARRHOEA", "RASH"]),
            ("palbociclib", ["HYPERGLYCAEMIA", "NEUTROPENIA", "THROMBOCYTOPENIA"]),
            ("idelalisib", ["COLITIS", "PNEUMONITIS", "SEPSIS", "PNEUMONIA"]),
            ("enzalutamide", ["FATIGUE", "SEIZURE", "DRUG INTERACTION"]),
        ]
        faers_rows = []
        for dname, target_pts in drugs_w4:
            q_tot = urllib.parse.quote(f'patient.drug.openfda.generic_name:"{dname}" OR patient.drug.medicinalproduct:"{dname.upper()}"')
            j_tot = curl4_json(f"https://api.fda.gov/drug/event.json?search={q_tot}&limit=100")
            results = (j_tot or {}).get("results", [])
            tot_meta = int((j_tot or {}).get("meta", {}).get("results", {}).get("total", len(results)))
            # Element-wise True-PS verification on fetched 100-case sample + reaction breakdown query
            ps_n = 0
            ps_anemia = 0
            ps_thrombo = 0
            ps_hyperglyc = 0
            ps_dka = 0
            ps_fatal_or_serious = 0
            for rep in results:
                is_ps = False
                for dr in rep.get("patient", {}).get("drug", []):
                    role = str(dr.get("drugcharacterization", ""))
                    mp = str(dr.get("medicinalproduct", "")).upper()
                    gn = " ".join(dr.get("openfda", {}).get("generic_name", [])).upper()
                    if role == "1" and (dname.upper() in mp or dname.upper() in gn):
                        is_ps = True
                        break
                if is_ps:
                    ps_n += 1
                    if str(rep.get("seriousnessdeath", "")) == "1":
                        ps_fatal_or_serious += 1
                    rxns = {str(rx.get("reactionmeddrapt", "")).upper() for rx in rep.get("patient", {}).get("reaction", [])}
                    if any("ANAEMIA" in r or "ANEMIA" in r or "HAEMOLYSIS" in r or "HEMOLYSIS" in r for r in rxns):
                        ps_anemia += 1
                    if any("THROMBOCYTOPENIA" in r or "PLATELET COUNT DECREASED" in r for r in rxns):
                        ps_thrombo += 1
                    if any("HYPERGLYCAEMIA" in r or "HYPERGLYCEMIA" in r or "BLOOD GLUCOSE INCREASED" in r for r in rxns):
                        ps_hyperglyc += 1
                    if any("KETOACIDOSIS" in r for r in rxns):
                        ps_dka += 1
            # Also query global FAERS reaction count top terms for this drug
            j_cnt = curl4_json(f"https://api.fda.gov/drug/event.json?search={q_tot}&count=patient.reaction.reactionmeddrapt.exact&limit=50")
            term_counts = {str(x.get("term", "")).upper(): int(x.get("count", 0)) for x in (j_cnt or {}).get("results", [])}
            faers_rows.append({
                "drug": dname,
                "faers_total_reports": tot_meta,
                "sampled_reports_n": len(results),
                "elementwise_true_ps_n": ps_n,
                "true_ps_anemia_n": ps_anemia,
                "true_ps_thrombocytopenia_n": ps_thrombo,
                "true_ps_hyperglycemia_n": ps_hyperglyc,
                "true_ps_ketoacidosis_n": ps_dka,
                "true_ps_death_n": ps_fatal_or_serious,
                "global_anemia_count": sum(v for k, v in term_counts.items() if "ANAEMIA" in k or "ANEMIA" in k),
                "global_thrombocytopenia_count": sum(v for k, v in term_counts.items() if "THROMBOCYTOPENIA" in k or "PLATELET COUNT DECREASED" in k),
                "global_hyperglycemia_count": sum(v for k, v in term_counts.items() if "HYPERGLYCAEMIA" in k or "HYPERGLYCEMIA" in k or "BLOOD GLUCOSE INCREASED" in k),
                "global_colitis_infection_count": sum(v for k, v in term_counts.items() if any(w in k for w in ["COLITIS", "PNEUMONIA", "SEPSIS", "PNEUMONITIS"])),
            })
        write_clean_csv(out_faers, pd.DataFrame(faers_rows))

    return {
        "gtex_w4": out_gtex.exists(),
        "depmap_crispr_w4": out_cri.exists(),
        "prism_w4": out_prism_mat.exists(),
        "faers_w4": out_faers.exists(),
    }


def stage_track_p(w4_cache: Path, universe: Set[str], ensg_map: Dict[str, str], scratch: Path) -> Dict[str, Any]:
    geo_dir = w4_cache / "geo_w4"
    cbio_dir = w4_cache / "cbioportal_w4"
    api_dir = w4_cache / "apis_w4"
    geo_dir.mkdir(parents=True, exist_ok=True)
    cbio_dir.mkdir(parents=True, exist_ok=True)

    # rOnc061: Degraders (GSE329452, GSE313810, GSE309747, GSE332748 + CT.gov v2 PROTAC trials)
    for g in ["GSE329452", "GSE313810", "GSE309747", "GSE332748", "GSE280925", "GSE314578", "GSE312205", "GSE324039", "GSE290779", "GSE287953", "GSE316754", "GSE292003"]:
        stage_geo_meta(g, geo_dir, scratch)

    subset_tabular_gz(geo_suppl_url("GSE329452", "GSE329452_TPM_values.csv.gz"), geo_dir / "GSE329452_alk_glue_tpm.csv.gz", universe, scratch, sep=",", id_map=ensg_map)
    if not (geo_dir / "GSE329452_alk_glue_tpm.csv.gz").exists():
        # Try gene_col=1 if column 0 is ENSG and column 1 is symbol
        subset_tabular_gz(geo_suppl_url("GSE329452", "GSE329452_TPM_values.csv.gz"), geo_dir / "GSE329452_alk_glue_tpm.csv.gz", universe, scratch, sep=",", gene_col=1, id_map=ensg_map)
    parse_xlsx_to_expr_gz(geo_suppl_url("GSE313810", "GSE313810_H9_Bulk_RNAseq_counts.xlsx"), geo_dir / "GSE313810_brd4_counts.csv.gz", universe, ensg_map, scratch)
    parse_xlsx_to_expr_gz(geo_suppl_url("GSE309747", "GSE309747_prmt7_tcells_cuffnorm.xlsx"), geo_dir / "GSE309747_prmt7_protac.csv.gz", universe, ensg_map, scratch)
    parse_xlsx_to_expr_gz(geo_suppl_url("GSE332748", "GSE332748_featurecounts_galaxy.tabular.xlsx"), geo_dir / "GSE332748_pax3_foxo1_protac.csv.gz", universe, ensg_map, scratch)

    out_ct_deg = api_dir / "ctgov_v2_protac_degraders.csv"
    if not out_ct_deg.exists():
        j_ct = curl4_json("https://clinicaltrials.gov/api/v2/studies?query.intr=PROTAC+OR+vepdegestrant+OR+ARV-471+OR+bavdegalutamide+OR+ARV-110+OR+NX-2127+OR+NX-5948+OR+KT-333&pageSize=80")
        rows_ct = []
        for s in (j_ct or {}).get("studies", []):
            ps = s.get("protocolSection", {})
            idm = ps.get("identificationModule", {})
            st = ps.get("statusModule", {})
            dm = ps.get("designModule", {})
            rows_ct.append({
                "nct_id": idm.get("nctId", ""),
                "title": idm.get("briefTitle", ""),
                "status": st.get("overallStatus", ""),
                "phases": "|".join(dm.get("phases", []) or []),
                "enrollment": (dm.get("enrollmentInfo") or {}).get("count", np.nan),
            })
        write_clean_csv(out_ct_deg, pd.DataFrame(rows_ct))

    # rOnc062: Spliceosome & RBM39 (mds_iwg_2022, cll_broad_2022, uvm_tcga_pan_can_atlas_2018, GSE280925, GSE314578, GSE312205)
    for st_id, need_expr in [("mds_iwg_2022", False), ("cll_broad_2022", False), ("uvm_tcga_pan_can_atlas_2018", True)]:
        fetch_cbioportal_study(st_id, set(universe) if need_expr else {"SF3B1", "SRSF2", "U2AF1", "ZRSR2", "TP53", "DNMT3A", "TET2", "ASXL1", "BAP1", "GNAQ", "GNA11"}, cbio_dir)

    for g280_col in (0, 1):
        if not (geo_dir / "GSE280925_rbm39_aml_tpm.csv.gz").exists():
            subset_tabular_gz(geo_suppl_url("GSE280925", "GSE280925_gene_tpm.txt.gz"), geo_dir / "GSE280925_rbm39_aml_tpm.csv.gz", universe, scratch, sep="\t", gene_col=g280_col, id_map=ensg_map)
    for g314_col in (0, 1):
        if not (geo_dir / "GSE314578_sf3b1_mds_counts.csv.gz").exists():
            subset_tabular_gz(geo_suppl_url("GSE314578", "GSE314578_RawCounts_AllSamples_GEOupload.txt.gz"), geo_dir / "GSE314578_sf3b1_mds_counts.csv.gz", universe, scratch, sep="\t", gene_col=g314_col, id_map=ensg_map)
    subset_tabular_gz(geo_suppl_url("GSE312205", "GSE312205_raw_counts.txt.gz"), geo_dir / "GSE312205_splicing_ddr_counts.csv.gz", universe, scratch, sep="\t", id_map=ensg_map)

    # rOnc063: ccRCC & non-ccRCC HIF-2a (GSE324039 .gct.gz, GSE290779, kirc_tcga, kirp_tcga, kich_tcga, ccrcc_dfci_2019)
    out_324 = geo_dir / "GSE324039_ccrcc_hif2a_tpm.csv.gz"
    if not out_324.exists():
        # GCT files have 2 header lines (#1.2, rows\tcols) and gene symbol in col 1 or col 0
        if not subset_tabular_gz(geo_suppl_url("GSE324039", "GSE324039_Project_Knm32_2.gene_tpm.gct.gz"), out_324, universe, scratch, sep="\t", skiprows=2, gene_col=1, id_map=ensg_map):
            subset_tabular_gz(geo_suppl_url("GSE324039", "GSE324039_Project_Knm32_2.gene_tpm.gct.gz"), out_324, universe, scratch, sep="\t", skiprows=2, gene_col=0, id_map=ensg_map)

    for g290_col in (0, 1):
        if not (geo_dir / "GSE290779_bmal1_hif2a_pt2399.csv.gz").exists():
            subset_tabular_gz(geo_suppl_url("GSE290779", "GSE290779_human_aligned.PT2399.vs.VC.normalized_counts.txt.gz"), geo_dir / "GSE290779_bmal1_hif2a_pt2399.csv.gz", universe, scratch, sep="\t", gene_col=g290_col, id_map=ensg_map)

    for rcc_st in ["kirc_tcga_pan_can_atlas_2018", "kirp_tcga_pan_can_atlas_2018", "kich_tcga_pan_can_atlas_2018", "ccrcc_dfci_2019"]:
        fetch_cbioportal_study(rcc_st, set(universe), cbio_dir)

    # rOnc064: Therapy-Induced Senescence & Senolytics (GSE287953, GSE316754, GSE292003)
    for g287_col in (0, 1):
        if not (geo_dir / "GSE287953_tis_escape_counts.csv.gz").exists():
            subset_tabular_gz(geo_suppl_url("GSE287953", "GSE287953_count_matrix_bulk.txt.gz"), geo_dir / "GSE287953_tis_escape_counts.csv.gz", universe, scratch, sep="\t", gene_col=g287_col, id_map=ensg_map)
    parse_xlsx_to_expr_gz(geo_suppl_url("GSE316754", "GSE316754_TPM.xlsx"), geo_dir / "GSE316754_prostate_senolytic_tpm.csv.gz", universe, ensg_map, scratch)
    for g292_col in (0, 1):
        if not (geo_dir / "GSE292003_fastis_counts.csv.gz").exists():
            subset_tabular_gz(geo_suppl_url("GSE292003", "GSE292003_Read_counts_ALL_samples.txt.gz"), geo_dir / "GSE292003_fastis_counts.csv.gz", universe, scratch, sep="\t", gene_col=g292_col, id_map=ensg_map)

    return {
        "gse329452": (geo_dir / "GSE329452_alk_glue_tpm.csv.gz").exists(),
        "mds_3323": (cbio_dir / "mds_iwg_2022_clinical.csv.gz").exists(),
        "gse280925": (geo_dir / "GSE280925_rbm39_aml_tpm.csv.gz").exists(),
        "gse324039": out_324.exists(),
        "kirc_512": (cbio_dir / "kirc_tcga_pan_can_atlas_2018_expr.csv.gz").exists(),
        "gse287953": (geo_dir / "GSE287953_tis_escape_counts.csv.gz").exists(),
    }


def stage_track_q(w4_cache: Path, universe: Set[str], ensg_map: Dict[str, str], scratch: Path) -> Dict[str, Any]:
    geo_dir = w4_cache / "geo_w4"
    cbio_dir = w4_cache / "cbioportal_w4"
    api_dir = w4_cache / "apis_w4"
    geo_dir.mkdir(parents=True, exist_ok=True)

    for g in ["GSE328510", "GSE328509", "GSE349394", "GSE300552", "GSE314096", "GSE284280", "GSE295992", "GSE275437", "GSE311001", "GSE306599", "GSE233242", "GSE295834"]:
        stage_geo_meta(g, geo_dir, scratch)

    # rOnc065: CAR-NK GLP1R & CD47-SIRPA (GSE328510, GSE328509, GSE349394, GSE300552)
    for gse_nk in ["GSE328510", "GSE328509"]:
        out_nk = geo_dir / f"{gse_nk}_glp1r_carnk_counts.csv.gz"
        for gc in (0, 1):
            if not out_nk.exists():
                subset_tabular_gz(geo_suppl_url(gse_nk, f"{gse_nk}_gene_count.txt.gz"), out_nk, universe, scratch, sep="\t", gene_col=gc, id_map=ensg_map)
    parse_xlsx_to_expr_gz(geo_suppl_url("GSE349394", "GSE349394_4_genes_fpkm_expression.xlsx"), geo_dir / "GSE349394_gitrl_carnk_fpkm.csv.gz", universe, ensg_map, scratch)
    parse_xlsx_to_expr_gz(geo_suppl_url("GSE300552", "GSE300552_Supplementary_Table_1.xlsx"), geo_dir / "GSE300552_dyrk1a_cd47.csv.gz", universe, ensg_map, scratch)

    # rOnc066: SLC7A11 Ferroptosis-Disulfidptosis Quartet & PMN-MDSC Ferroptosis (GSE314096, GSE284280, luad_tcga)
    for gc in (0, 1):
        if not (geo_dir / "GSE314096_pmn_ferroptosis_counts.csv.gz").exists():
            subset_tabular_gz(geo_suppl_url("GSE314096", "GSE314096_FerroptosisPMN_rawcounts.csv.gz"), geo_dir / "GSE314096_pmn_ferroptosis_counts.csv.gz", universe, scratch, sep=",", gene_col=gc, id_map=ensg_map)
    for gc in (0, 1, 2):
        if not (geo_dir / "GSE284280_cd8_sat1_fpkm.csv.gz").exists():
            subset_tabular_gz(geo_suppl_url("GSE284280", "GSE284280_transcript_fpkm.xls.gz"), geo_dir / "GSE284280_cd8_sat1_fpkm.csv.gz", universe, scratch, sep="\t", gene_col=gc, id_map=ensg_map)
    fetch_cbioportal_study("luad_tcga_pan_can_atlas_2018", set(universe), cbio_dir)

    # rOnc067: FLASH / Proton / STING-TREX1 Radiation Window (GSE295992, GSE275437, GSE311001, GSE306599)
    for sub_fn, tag in [("GSE295992_raw_counts.4C4_MP106.tsv.gz", "mp106"), ("GSE295992_raw_counts.4C4_MP159.tsv.gz", "mp159")]:
        out_p = geo_dir / f"GSE295992_sting_{tag}.csv.gz"
        for gc in (0, 1):
            if not out_p.exists():
                subset_tabular_gz(geo_suppl_url("GSE295992", sub_fn), out_p, universe, scratch, sep="\t", gene_col=gc, id_map=ensg_map)
    for gc in (0, 1):
        if not (geo_dir / "GSE275437_flash_iron_fpkm.csv.gz").exists():
            subset_tabular_gz(geo_suppl_url("GSE275437", "GSE275437_gene_fpkm.txt.gz"), geo_dir / "GSE275437_flash_iron_fpkm.csv.gz", universe, scratch, sep="\t", gene_col=gc, id_map=ensg_map)
    parse_xlsx_to_expr_gz(geo_suppl_url("GSE311001", "GSE311001_countmtx.xlsx"), geo_dir / "GSE311001_cortical_organoid_photon_proton.csv.gz", universe, ensg_map, scratch)
    for gc in (0, 1):
        if not (geo_dir / "GSE306599_dnapk_rad_counts.csv.gz").exists():
            subset_tabular_gz(geo_suppl_url("GSE306599", "GSE306599_gene_count_matrix.csv.gz"), geo_dir / "GSE306599_dnapk_rad_counts.csv.gz", universe, scratch, sep=",", gene_col=gc, id_map=ensg_map)

    # rOnc068: Circadian Chrono-Immunotherapy (GSE233242, GSE295834 RAW.tar, skcm_dfci_2015, skcm_tcga, CT.gov circadian)
    for gc in (0, 1):
        if not (geo_dir / "GSE233242_tumor_circadian_tpm.csv.gz").exists():
            subset_tabular_gz(geo_suppl_url("GSE233242", "GSE233242_Processed_file_tpm.csv.gz"), geo_dir / "GSE233242_tumor_circadian_tpm.csv.gz", universe, scratch, sep=",", gene_col=gc, id_map=ensg_map)
    curl4_download(geo_suppl_url("GSE233242", "GSE233242_Sample_ID_to_GEO_ids.csv.gz"), geo_dir / "GSE233242_sample_map.csv.gz", timeout=30)

    out_295 = geo_dir / "GSE295834_reverba_plasticity.csv.gz"
    if not out_295.exists():
        tar_p = scratch / "GSE295834_RAW.tar"
        if curl4_download(geo_suppl_url("GSE295834", "GSE295834_RAW.tar"), tar_p, timeout=90):
            try:
                cols_dict: Dict[str, Dict[str, float]] = {}
                with tarfile.open(tar_p, "r") as tf:
                    for mem in tf.getmembers():
                        if not mem.isfile():
                            continue
                        fobj = tf.extractfile(mem)
                        if fobj is None:
                            continue
                        raw_bytes = fobj.read()
                        if mem.name.endswith(".gz"):
                            txt = gzip.decompress(raw_bytes).decode("utf-8", errors="replace")
                        else:
                            txt = raw_bytes.decode("utf-8", errors="replace")
                        sname = mem.name.split(".")[0]
                        s_vals: Dict[str, float] = {}
                        for ln in txt.splitlines():
                            if not ln.strip() or ln.startswith(("#", "__")):
                                continue
                            pts = re.split(r"[\t,]", ln.strip())
                            if len(pts) < 2:
                                continue
                            g0 = ensg_map.get(pts[0].strip().strip('"').upper().split(".")[0], pts[0].strip().strip('"').upper().split(".")[0])
                            if g0 not in universe and len(pts) >= 3:
                                g0 = ensg_map.get(pts[1].strip().strip('"').upper().split(".")[0], pts[1].strip().strip('"').upper().split(".")[0])
                            if g0 in universe:
                                try:
                                    val = float(pts[-1].strip().strip('"'))
                                    s_vals[g0] = val
                                except ValueError:
                                    pass
                        if len(s_vals) >= 15:
                            cols_dict[sname] = s_vals
                if cols_dict:
                    df_295 = pd.DataFrame(cols_dict).fillna(0.0).reset_index().rename(columns={"index": "gene_symbol"})
                    df_295.to_csv(out_295, index=False, compression="gzip")
            finally:
                if tar_p.exists():
                    tar_p.unlink()

    for sk_st in ["skcm_dfci_2015", "skcm_tcga_pan_can_atlas_2018"]:
        fetch_cbioportal_study(sk_st, set(universe), cbio_dir)

    out_ct_circ = api_dir / "ctgov_v2_circadian_immunotherapy.csv"
    if not out_ct_circ.exists():
        j_cc = curl4_json("https://clinicaltrials.gov/api/v2/studies?query.cond=cancer+OR+melanoma+OR+lung+cancer&query.term=circadian+OR+time-of-day+OR+chronotherapy+OR+morning+infusion&pageSize=60")
        rows_cc = []
        for s in (j_cc or {}).get("studies", []):
            ps = s.get("protocolSection", {})
            idm = ps.get("identificationModule", {})
            dm = ps.get("designModule", {})
            rows_cc.append({
                "nct_id": idm.get("nctId", ""),
                "title": idm.get("briefTitle", ""),
                "status": (ps.get("statusModule") or {}).get("overallStatus", ""),
                "phases": "|".join(dm.get("phases", []) or []),
                "enrollment": (dm.get("enrollmentInfo") or {}).get("count", np.nan),
            })
        write_clean_csv(out_ct_circ, pd.DataFrame(rows_cc))

    return {
        "gse328510": (geo_dir / "GSE328510_glp1r_carnk_counts.csv.gz").exists(),
        "gse314096": (geo_dir / "GSE314096_pmn_ferroptosis_counts.csv.gz").exists(),
        "gse295992": (geo_dir / "GSE295992_sting_mp106.csv.gz").exists(),
        "gse311001": (geo_dir / "GSE311001_cortical_organoid_photon_proton.csv.gz").exists(),
        "gse233242": (geo_dir / "GSE233242_tumor_circadian_tpm.csv.gz").exists(),
    }




W4_MUT_FOCUS_SYMS = {
    "TP53", "KRAS", "NRAS", "BRAF", "EGFR", "ERBB2", "PIK3CA", "PTEN", "ARID1A", "KDM6A", "KDM5C", "DDX3X", "ATRX",
    "EIF1AX", "PPM1D", "DNMT3A", "TET2", "ASXL1", "CHEK2", "ATM", "BRCA1", "BRCA2", "IDH1", "IDH2", "NPM1", "FLT3",
    "RB1", "CDKN2A", "MYC", "MYCN", "ESR1", "GATA3", "FOXA1", "SMARCB1", "WT1", "RET", "SF3B1", "SRSF2", "U2AF1",
    "ZRSR2", "RBM39", "PRPF8", "DDX41", "VHL", "PBRM1", "BAP1", "SETD2", "EPAS1", "HIF1A", "KEAP1", "NFE2L2",
    "STK11", "CTNNB1", "APC", "SMAD4", "FBXW7", "NF1", "ALK", "MET", "FGFR1", "FGFR2", "FGFR3", "JAK2", "CALR",
    "MPL", "CBL", "RUNX1", "EZH2", "BCOR", "STAG2", "RAD21", "SMC1A", "SMC3", "TERT", "POT1", "SH2B3", "NOTCH1",
    "XPO1", "BTK", "PLCG2", "GNAQ", "GNA11",
}


def refresh_cbioportal_w4_full_universe(w4_cache: Path, universe: List[str]) -> Dict[str, Any]:
    cbio_dir = w4_cache / "cbioportal_w4"
    cbio_dir.mkdir(parents=True, exist_ok=True)
    full_syms = sorted(set(universe) | {"CCR8", "FAS", "FGFR1", "IL2RA", "TNFRSF18", "TNFSF18"})
    entrez_to_sym: Dict[int, str] = {}
    for i in range(0, len(full_syms), 400):
        chunk = full_syms[i : i + 400]
        resp = curl4_json(
            "https://www.cbioportal.org/api/genes/fetch?geneIdType=HUGO_GENE_SYMBOL",
            method="POST",
            payload=chunk,
            timeout=35,
        ) or []
        for g in resp:
            if "entrezGeneId" in g and "hugoGeneSymbol" in g:
                entrez_to_sym[int(g["entrezGeneId"])] = str(g["hugoGeneSymbol"]).upper()

    mut_entrez = sorted([eid for eid, sym in entrez_to_sym.items() if sym in W4_MUT_FOCUS_SYMS])
    clin_files = sorted(cbio_dir.glob("*_clinical.csv.gz"))
    summary: Dict[str, Any] = {"mapped_entrez": len(entrez_to_sym), "mut_entrez": len(mut_entrez), "studies": {}}

    for cf in clin_files:
        study_id = cf.name.replace("_clinical.csv.gz", "")
        if study_id.startswith("msk_ch_"):
            continue
        expr_p = cbio_dir / f"{study_id}_expr.csv.gz"
        mut_p = cbio_dir / f"{study_id}_mutations.csv.gz"

        profs = curl4_json(f"https://www.cbioportal.org/api/studies/{study_id}/molecular-profiles", timeout=25) or []
        mrna_prof = None
        mut_prof = None
        for pr in profs:
            alt = str(pr.get("molecularAlterationType", ""))
            pid = str(pr.get("molecularProfileId", ""))
            if alt == "MRNA_EXPRESSION" and ("rna_seq" in pid or "mrna" in pid):
                if "zscores" not in pid and (mrna_prof is None or "v2_mrna" in pid):
                    mrna_prof = pid
            elif alt == "MUTATION_EXTENDED":
                mut_prof = pid

        added_expr = 0
        if mrna_prof and expr_p.exists():
            df_old = pd.read_csv(expr_p)
            have_syms = set(df_old["gene_symbol"].astype(str).str.upper())
            s_ids = [c for c in df_old.columns if c != "gene_symbol"]
            miss_ent = sorted([eid for eid, sym in entrez_to_sym.items() if sym not in have_syms])
            if miss_ent and s_ids:
                val_recs: List[Dict[str, Any]] = []
                for i in range(0, len(miss_ent), 160):
                    chunk_e = miss_ent[i : i + 160]
                    dat = curl4_json(
                        f"https://www.cbioportal.org/api/molecular-profiles/{mrna_prof}/molecular-data/fetch",
                        method="POST",
                        payload={"sampleIds": s_ids, "entrezGeneIds": chunk_e},
                        timeout=45,
                    )
                    if isinstance(dat, list):
                        for d in dat:
                            eg_id = d.get("entrezGeneId")
                            if eg_id in entrez_to_sym:
                                val_recs.append({
                                    "gene_symbol": entrez_to_sym[eg_id],
                                    "sampleId": d["sampleId"],
                                    "val": d["value"],
                                })
                if val_recs:
                    piv_new = (
                        pd.DataFrame(val_recs)
                        .pivot_table(index="gene_symbol", columns="sampleId", values="val", aggfunc="mean")
                        .reset_index()
                    )
                    df_merged = pd.concat([df_old, piv_new], ignore_index=True).drop_duplicates("gene_symbol", keep="last")
                    df_merged = df_merged.sort_values("gene_symbol").reset_index(drop=True)
                    df_merged.to_csv(expr_p, index=False, compression="gzip")
                    added_expr = int(len(df_merged) - len(df_old))

        mut_rows_n = 0
        if mut_prof and mut_entrez:
            slists = curl4_json(f"https://www.cbioportal.org/api/studies/{study_id}/sample-lists", timeout=25) or []
            sl_mut = next((s["sampleListId"] for s in slists if "sequenced" in s["sampleListId"]), f"{study_id}_all")
            mdat = curl4_json(
                f"https://www.cbioportal.org/api/molecular-profiles/{mut_prof}/mutations/fetch?projection=SUMMARY",
                method="POST",
                payload={"sampleListId": sl_mut, "entrezGeneIds": mut_entrez},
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
                mut_rows_n = len(mrows)

        summary["studies"][study_id] = {"added_expr_genes": added_expr, "mut_rows": mut_rows_n}
    return summary


def run_stage_w4_part1() -> Dict[str, Any]:
    tmp_root = Path(tempfile.gettempdir())
    base_cache = Path(os.environ.get("RONC_CACHE_DIR", str(tmp_root / "ronc_cache")))
    w2_cache = Path(os.environ.get("RONC_W2_CACHE_DIR", str(tmp_root / "ronc_w2_cache")))
    w3_cache = Path(os.environ.get("RONC_W3_CACHE_DIR", str(tmp_root / "ronc_w3_cache")))
    w4_cache = Path(os.environ.get("RONC_W4_CACHE_DIR", str(tmp_root / "ronc_w4_cache")))
    scratch = tmp_root / "ronc_w4_scratch_p1"
    scratch.mkdir(parents=True, exist_ok=True)
    try:
        universe = get_w4_universe(base_cache)
        ensg_map = load_ensg_map(w3_cache)
        s_port = stage_shared_w4_portals(w4_cache, w3_cache, w2_cache, universe, scratch)
        s_tp = stage_track_p(w4_cache, universe, ensg_map, scratch)
        s_tq = stage_track_q(w4_cache, universe, ensg_map, scratch)
        s_cbio = refresh_cbioportal_w4_full_universe(w4_cache, universe)
        return {"universe_size": len(universe), "shared": s_port, "track_p": s_tp, "track_q": s_tq, "cbio_refresh": s_cbio}
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


if __name__ == "__main__":
    print(json.dumps(run_stage_w4_part1(), indent=2))
