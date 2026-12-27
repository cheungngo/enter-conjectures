#!/usr/bin/env python3
"""
Wave-5 Live Open-Access Public Data Staging — Part 1 (Shared W5 Portals + Tracks U & V: rOnc081 - rOnc088).
Zero bare assert statements; zero hardcoded container paths; <=4 concurrent requests; immediate scratch cleanup.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import json
import os
import re
import shutil
import subprocess
import tempfile
import urllib.parse
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
from scipy.io import mmread

from .core_io import (
    USER_AGENT,
    curl4_download,
    curl4_json,
    write_clean_csv,
    write_strict_json,
)
from .stage_w2_part1 import geo_suppl_url, stage_geo_meta
from .stage_w4_part1 import get_w4_universe

W5_EXTRA_GENES: Set[str] = {
    # Track U: Nuclear Pore/Export, BARD1/Shieldin/PARG, NAMPT/NAPRT/SIRT5, SWI/SNF vs PRC2/HDAC1
    "NUP93", "NUP205", "NUP153", "NUP214", "NUP98", "NUP88", "NUP62", "RANBP2", "XPO1", "XPO5", "RAN",
    "UBTF", "LMNA", "LMNB1", "BANF1", "EMD", "RNF5", "DNAJA1", "NCOR1", "TP53INP1", "FOXO3", "NFKBIA", "NGFR",
    "BARD1", "TP53BP1", "SHLD1", "SHLD2", "SHLD3", "MAD2L2", "DYNLL1", "RIF1", "PARG", "PARP1", "PARP2",
    "SMARCAL1", "ZRANB3", "MUS81", "FANCD2", "NAMPT", "NAPRT", "NMRK1", "QPRT", "NADSYN1", "NMNAT1", "NMNAT2", "NMNAT3",
    "SIRT1", "SIRT3", "SIRT5", "SIRT6", "ODC1", "EIF5A", "DOHH", "DHPS",
    "SMARCA4", "SMARCA2", "ARID1A", "ARID1B", "SMARCB1", "PBRM1", "BRD7", "BRD9",
    "EZH2", "EZH1", "EED", "SUZ12", "HDAC1", "HDAC2", "HDAC3", "HDAC8",
    # Track V: LAG-3/TIGIT, IDO1/TDO2/IL4I1/AHR/ERAD, Gamma-Delta/MAIT, Spatial TLS & C4A/C5aR1 Complement
    "LAG3", "FGL1", "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "CIITA", "TIGIT", "CD226", "PVR", "NECTIN2", "CD96",
    "VSIR", "HAVCR2", "FCGR3A", "FCGR2A", "FCGR2B", "IDO1", "IDO2", "TDO2", "IL4I1", "AHR", "AHRR",
    "CYP1A1", "CYP1B1", "TIPARP", "KYNU", "KMO", "FOXRED2", "TXNDC16", "SEL1L", "SYVN1", "ATP2A2",
    "BTN3A1", "BTN3A2", "BTN2A1", "MR1", "TRGC1", "TRGC2", "TRDC", "GZMK", "FDPS", "GGPS1", "HMGCR", "CPT1A",
    "IL7R", "STAT5B", "NDUFS1", "NDUFV1", "NDUFS2",
    "C4A", "C4B", "C1QA", "C1QB", "C1QC", "C3", "C5", "C3AR1", "C5AR1", "CD55", "CD46", "CD59", "CR2",
    "CXCL13", "MS4A1", "CD19", "CD79A", "IGHG1", "JCHAIN", "MZB1", "BCL6", "AICDA", "SEMA4D",
    # Track W: Bone Met RANKL/SRL, Perineural Schwann, NBR1/C9orf72 Autophagy, TEP Platelets/NETosis
    "TNFSF11", "TNFRSF11A", "TNFRSF11B", "PTHLH", "DKK1", "SOST", "ACP5", "CTSK", "IBSP", "BGLAP", "RUNX2",
    "CASR", "SRL", "ORAI1", "STIM1", "TGFB1", "TGFBR1", "TGFBR2", "BMP2", "BMP4", "IL1B",
    "NGF", "NTRK1", "BDNF", "NTRK2", "NTF3", "NTRK3", "GDNF", "RET", "GFRA1", "L1CAM", "NCAM1", "GAP43",
    "STMN2", "SARM1", "JUN", "GFAP", "S100B", "MYB", "MYBL1", "NFIB", "CCR2",
    "NBR1", "ULK1", "ULK2", "ATG5", "ATG7", "BECN1", "MAP1LC3B", "SQSTM1", "OPTN", "LAMP2",
    "C9ORF72", "SMCR8", "WDR41", "RAB7A",
    "F3", "PDPN", "CLEC1B", "SERPINE1", "TFPI", "CSF3", "PADI4", "ELANE", "MPO",
    "PPBP", "PF4", "ITGA2B", "ITGB3", "SELP", "GP1BA", "CXCR4", "CXCL12",
    # Track X: Endocrine PanNET/PCPG/ACC, GIST Multi-TKI, Mesothelioma YAP-TEAD, Endometrial POLE/CCNE1
    "NR5A1", "CYP11B1", "CYP11A1", "CYP17A1", "CYP21A2", "STAR", "HSD3B2", "MC2R", "FDX1", "GPR139",
    "DAXX", "ATRX", "MEN1", "CHGA", "SYP", "SSTR2", "NR4A1", "SDHA", "SDHB", "SDHC", "SDHD", "MAX", "TMEM127",
    "KIT", "PDGFRA", "PTPN11", "FGF4", "FGFR1", "ETV1", "FTO",
    "NF2", "LATS1", "LATS2", "SAV1", "STK3", "STK4", "YAP1", "WWTR1", "TEAD1", "TEAD2", "TEAD3", "TEAD4",
    "CCN1", "CCN2", "ANKRD1", "TACSTD2", "MSLN", "CAD", "DHODH", "UMPS", "SPRY4", "DUSP6",
    "POLE", "POLD1", "MLH1", "MSH2", "MSH6", "PMS2", "CCNE1", "CDK2", "PKMYT1", "WEE1", "CHEK1",
    "FBXW7", "PPP2R1A", "LINC03112",
    # Track Y: 083G DTP Persisters, 5-Ancestry PGx, 3D Chromatin CTCF/STAG2
    "KRT17", "AXL", "GAS6", "PTK2", "CDKN1C", "HES1", "KDM5A", "KDM6B", "ALDH1A1", "FN1", "VIM",
    "APOBEC3A", "APOBEC3B", "POLK", "REV1", "DPYD", "DPYS", "UPB1", "TYMS", "UGT1A1", "CES2", "TOP1",
    "NUDT15", "TPMT", "HPRT1", "CTCF", "STAG2", "STAG1", "RAD21", "SMC1A", "SMC3", "WAPL", "PDS5A",
    "NIPBL", "HOXA9", "HOXA10", "MEIS1", "GFI1B",
}

W5_MUT_FOCUS_SYMS: Set[str] = {
    "TP53", "KRAS", "NRAS", "BRAF", "EGFR", "ERBB2", "PIK3CA", "PTEN", "ARID1A", "ARID1B", "SMARCA4", "SMARCB1",
    "PBRM1", "BAP1", "SETD2", "VHL", "NF1", "NF2", "LATS2", "RB1", "CDKN2A", "MTAP", "BRCA1", "BRCA2", "BARD1",
    "PALB2", "RAD51C", "RAD51D", "ATM", "ATR", "CHEK2", "TP53BP1", "POLE", "POLD1", "CCNE1", "FBXW7", "PPP2R1A",
    "CTNNB1", "APC", "MEN1", "DAXX", "ATRX", "SDHA", "SDHB", "SDHC", "SDHD", "RET", "MAX", "KIT", "PDGFRA",
    "MYB", "MYBL1", "NFIB", "NOTCH1", "XPO1", "STAG2", "STAG1", "RAD21", "SMC1A", "SMC3", "CTCF", "EZH2",
    "B2M", "JAK1", "JAK2", "STAT5B", "IDH1", "IDH2", "DNMT3A", "TET2", "ASXL1", "PPM1D", "SF3B1", "SRSF2", "U2AF1", "ZRSR2",
}


def get_w5_universe(base_cache: Path) -> Set[str]:
    return get_w4_universe(base_cache) | set(W5_EXTRA_GENES)


def build_or_load_w5_id_maps(w5_cache: Path, base_cache: Path, universe: Set[str], scratch: Path) -> Dict[str, Dict[str, str]]:
    out_p = w5_cache / "apis_w5" / "w5_id_maps.json.gz"
    if out_p.exists():
        with gzip.open(out_p, "rt", encoding="utf-8") as fh:
            return json.load(fh)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    ensg_to_sym: Dict[str, str] = {}
    entrez_to_sym: Dict[str, str] = {}
    enst_to_sym: Dict[str, str] = {}

    u_sorted = sorted(universe)
    u_set = set(u_sorted)
    for i in range(0, len(u_sorted), 350):
        batch = ",".join(u_sorted[i:i + 350])
        mg_f = scratch / f"mg_w5_{i}.json"
        subprocess.run(
            [
                "curl", "-fsSL", "-A", USER_AGENT, "-X", "POST", "https://mygene.info/v3/query",
                "--data-urlencode", f"q={batch}",
                "-d", "scopes=symbol,alias&fields=symbol,entrezgene,ensembl.gene,ensembl.transcript&species=human",
                "-o", str(mg_f),
            ],
            check=False,
        )
        if mg_f.exists():
            try:
                for rec in json.loads(mg_f.read_text(encoding="utf-8")):
                    if not isinstance(rec, dict):
                        continue
                    sym = str(rec.get("symbol") or "").upper()
                    qsym = str(rec.get("query") or "").upper()
                    tgt = sym if sym in u_set else (qsym if qsym in u_set else "")
                    if not tgt:
                        continue
                    if rec.get("entrezgene"):
                        entrez_to_sym[str(rec["entrezgene"])] = tgt
                    ens = rec.get("ensembl")
                    ens_l = ens if isinstance(ens, list) else ([ens] if isinstance(ens, dict) else [])
                    for eo in ens_l:
                        g = eo.get("gene")
                        if isinstance(g, str):
                            ensg_to_sym[g.split(".")[0].upper()] = tgt
                        elif isinstance(g, list):
                            for gg in g:
                                ensg_to_sym[str(gg).split(".")[0].upper()] = tgt
                        tr = eo.get("transcript")
                        if isinstance(tr, str):
                            enst_to_sym[tr.split(".")[0].upper()] = tgt
                        elif isinstance(tr, list):
                            for tt in tr:
                                enst_to_sym[str(tt).split(".")[0].upper()] = tgt
            finally:
                mg_f.unlink()

    maps = {"ensg": ensg_to_sym, "entrez": entrez_to_sym, "enst": enst_to_sym}
    with gzip.open(out_p, "wt", encoding="utf-8") as fh:
        json.dump(maps, fh)
    return maps


def list_geo_suppl_files(gse: str, scratch: Path) -> List[str]:
    num = gse[3:]
    pref = "GSE" + (num[:-3] if len(num) > 3 else "") + "nnn"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{pref}/{gse}/suppl/"
    idx_f = scratch / f"{gse}_{os.getpid()}_{abs(hash(gse))}_idx.html"
    if not curl4_download(url, idx_f, timeout=45, min_bytes=40):
        return []
    try:
        html = idx_f.read_text(encoding="utf-8", errors="replace")
        return [urllib.parse.unquote(x) for x in re.findall(r'href="([^"?/]+)"', html) if not x.startswith(".")]
    finally:
        if idx_f.exists():
            idx_f.unlink()


def map_gene_token(tok: Any, id_maps: Dict[str, Dict[str, str]]) -> str:
    s = str(tok).strip().strip('"').upper()
    if not s or s == "NAN":
        return ""
    if s.startswith("ENSG") and "_" in s:
        cand = s.split("_", 1)[1].split(".")[0]
        if not cand.startswith("ENSG"):
            return cand
    base = s.split(".")[0].split("|")[0].split(";")[0].strip()
    if base in id_maps["ensg"]:
        return id_maps["ensg"][base]
    if base in id_maps["entrez"]:
        return id_maps["entrez"][base]
    if base in id_maps["enst"]:
        return id_maps["enst"][base]
    return base


def stage_geo_matrix_auto(
    gse: str,
    out_csv_gz: Path,
    universe: Set[str],
    id_maps: Dict[str, Dict[str, str]],
    scratch: Path,
    preferred_substr: Optional[str] = None,
) -> bool:
    if out_csv_gz.exists() and out_csv_gz.stat().st_size > 250:
        return True
    sub_scr = Path(tempfile.mkdtemp(prefix=f"{gse}_", dir=str(scratch)))
    try:
        files = list_geo_suppl_files(gse, sub_scr)
        if not files:
            return False

        mtx_files = [f for f in files if f.endswith(".mtx.gz")]
        feat_files = [f for f in files if ("features" in f.lower() or "genes" in f.lower()) and f.endswith(".gz")]
        if mtx_files and feat_files and not any(f.endswith((".csv.gz", ".tsv.gz", ".txt.gz", ".xlsx")) and "barcodes" not in f.lower() and "features" not in f.lower() and "genes" not in f.lower() for f in files):
            fmtx = sub_scr / mtx_files[0]
            ffeat = sub_scr / feat_files[0]
            if curl4_download(geo_suppl_url(gse, mtx_files[0]), fmtx, timeout=150) and curl4_download(geo_suppl_url(gse, feat_files[0]), ffeat, timeout=60):
                feats = pd.read_csv(ffeat, sep="\t", header=None, compression="gzip")
                c_sym = 1 if feats.shape[1] >= 2 else 0
                syms = [map_gene_token(x, id_maps) for x in feats[c_sym]]
                keep_idx = [i for i, s in enumerate(syms) if s in universe]
                mat = mmread(gzip.open(fmtx, "rb")).tocsr()
                n_cells = mat.shape[1]
                n_bins = min(44, max(6, n_cells // 150))
                edges = np.linspace(0, n_cells, n_bins + 1, dtype=int)
                sub_m = mat[keep_idx, :]
                cols_d: Dict[str, Any] = {"gene_symbol": [syms[i] for i in keep_idx]}
                for b in range(n_bins):
                    if edges[b + 1] > edges[b]:
                        cols_d[f"{gse}_PB_{b+1:02d}"] = np.asarray(sub_m[:, edges[b]:edges[b + 1]].sum(axis=1)).ravel()
                df_pb = pd.DataFrame(cols_d).groupby("gene_symbol", as_index=False).sum(numeric_only=True)
                out_csv_gz.parent.mkdir(parents=True, exist_ok=True)
                df_pb.to_csv(out_csv_gz, index=False, compression="gzip")
                return True

        cands = [
            f for f in files
            if "RAW" not in f and not f.endswith((".tar", ".bw", ".bigWig", ".bedpe.gz", ".hic", ".rds.gz", ".h5", ".h5ad.gz", ".RData.gz"))
        ]
        if preferred_substr:
            pref = [f for f in cands if preferred_substr.lower() in f.lower()]
            cands = pref + [f for f in cands if f not in pref]

        for fn in cands:
            dl_p = sub_scr / Path(fn).name
            if not curl4_download(geo_suppl_url(gse, fn), dl_p, timeout=150, min_bytes=100):
                continue
            try:
                with open(dl_p, "rb") as bfh:
                    magic = bfh.read(4)
                is_zip_xlsx = magic.startswith(b"PK\x03\x04")
                if is_zip_xlsx or fn.lower().endswith(".xlsx"):
                    xl = pd.ExcelFile(dl_p)
                    best_df = pd.DataFrame()
                    for sh in xl.sheet_names:
                        dsh = xl.parse(sh)
                        if dsh.empty or dsh.shape[1] < 3:
                            continue
                        for col in list(dsh.columns[:5]):
                            mapped = pd.Series([map_gene_token(v, id_maps) for v in dsh[col]], index=dsh.index)
                            mask = mapped.isin(universe)
                            if int(mask.sum()) > len(best_df) and int(mask.sum()) >= 5:
                                sub = dsh.loc[mask].copy()
                                sub["gene_symbol"] = mapped.loc[mask].values
                                sub = sub.drop_duplicates("gene_symbol")
                                nc = [c for c in sub.columns if c not in (col, "gene_symbol")]
                                ndf = sub[nc].apply(pd.to_numeric, errors="coerce")
                                gc = [c for c in nc if int(ndf[c].notna().sum()) >= max(2, int(0.25 * len(sub)))]
                                if len(gc) >= 2:
                                    best_df = pd.concat([sub[["gene_symbol"]].reset_index(drop=True), ndf[gc].reset_index(drop=True)], axis=1)
                    if not best_df.empty:
                        out_csv_gz.parent.mkdir(parents=True, exist_ok=True)
                        best_df.to_csv(out_csv_gz, index=False, compression="gzip")
                        return True
                    continue

                comp = "gzip" if magic.startswith(b"\x1f\x8b") else None
                opener = (lambda p: gzip.open(p, "rt", errors="replace")) if comp == "gzip" else (lambda p: open(p, "rt", errors="replace"))
                with opener(dl_p) as fh:
                    head_lines = [next(fh, "") for _ in range(4)]
                h0 = head_lines[0].rstrip("\r\n")
                if not h0:
                    continue

                if "ENST00000" in h0 and h0.count("ENST0") >= 20:
                    hdr_parts = h0.split(",")
                    keep_c = [hdr_parts[0], hdr_parts[1]]
                    c_to_sym: Dict[str, str] = {}
                    for c in hdr_parts[2:]:
                        eb = c.strip().strip('"').split(".")[0].upper()
                        if eb in id_maps["enst"]:
                            keep_c.append(c)
                            c_to_sym[c] = id_maps["enst"][eb]
                    if len(c_to_sym) >= 20:
                        dft = pd.read_csv(dl_p, usecols=keep_c, compression=comp, low_memory=False)
                        snames = [f"{r[hdr_parts[1]]}_{idx}" for idx, (_, r) in enumerate(dft.iterrows())]
                        mt = dft[list(c_to_sym.keys())].T
                        mt.columns = snames
                        mt["gene_symbol"] = [c_to_sym[c] for c in mt.index]
                        ag = mt.groupby("gene_symbol", as_index=False).sum(numeric_only=True)
                        out_csv_gz.parent.mkdir(parents=True, exist_ok=True)
                        ag.to_csv(out_csv_gz, index=False, compression="gzip")
                        return True

                counts_sep = {s: h0.count(s) + head_lines[1].count(s) for s in ["\t", ";", ","]}
                sep = max(counts_sep, key=counts_sep.get) if max(counts_sep.values()) >= 2 else r"\s+"
                dec = "," if (sep in ("\t", ";") and re.search(r"\d+,\d{3,}", head_lines[1])) else "."

                n_h = len(h0.split(sep)) if sep != r"\s+" else len(h0.split())
                n_r1 = len(head_lines[1].rstrip("\r\n").split(sep)) if (head_lines[1] and sep != r"\s+") else len(head_lines[1].split())
                idx_col: Any = 0 if (n_r1 == n_h + 1 or h0.startswith((";", ",", "\t"))) else None

                dfr = pd.read_csv(dl_p, sep=sep, decimal=dec, compression=comp, index_col=idx_col, low_memory=False, on_bad_lines="skip")
                if dfr.empty or dfr.shape[1] < 2:
                    continue

                cand_series: List[Tuple[str, pd.Series]] = []
                if idx_col is not None or not isinstance(dfr.index, pd.RangeIndex):
                    cand_series.append(("__index__", pd.Series(dfr.index.astype(str), index=dfr.index)))
                for c in list(dfr.columns[:6]):
                    cand_series.append((str(c), dfr[c]))

                best_out = pd.DataFrame()
                for cname, ser in cand_series:
                    mapped = pd.Series([map_gene_token(v, id_maps) for v in ser], index=dfr.index)
                    mask = mapped.isin(universe)
                    hits = int(mask.sum())
                    if hits > len(best_out) and hits >= 5:
                        sub = dfr.loc[mask].copy()
                        sub["gene_symbol"] = mapped.loc[mask].values
                        sub = sub.drop_duplicates("gene_symbol")
                        cand_c = [c for c in dfr.columns if str(c) != cname and str(c) != "gene_symbol"]
                        if len(cand_c) > 450:
                            cand_c = cand_c[:450]
                        ndf = sub[cand_c].apply(pd.to_numeric, errors="coerce")
                        min_v = max(2, int(0.20 * len(sub)))
                        good_c = [c for c in cand_c if int(ndf[c].notna().sum()) >= min_v]
                        if len(good_c) >= 2:
                            best_out = pd.concat([sub[["gene_symbol"]].reset_index(drop=True), ndf[good_c].reset_index(drop=True)], axis=1)
                if not best_out.empty:
                    out_csv_gz.parent.mkdir(parents=True, exist_ok=True)
                    best_out.to_csv(out_csv_gz, index=False, compression="gzip")
                    return True
            except Exception:
                continue
    finally:
        shutil.rmtree(sub_scr, ignore_errors=True)
    return False


def get_cbio_entrez_map(universe: Set[str], w5_cache: Path) -> Dict[int, str]:
    cache_p = w5_cache / "apis_w5" / "cbio_entrez_map.json"
    if cache_p.exists():
        raw = json.loads(cache_p.read_text(encoding="utf-8"))
        return {int(k): str(v) for k, v in raw.items()}
    genes_res = curl4_json("https://www.cbioportal.org/api/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", method="POST", payload=sorted(universe), timeout=45)
    entrez_to_hugo: Dict[int, str] = {}
    if isinstance(genes_res, list):
        for g in genes_res:
            if isinstance(g, dict) and g.get("entrezGeneId") and g.get("hugoGeneSymbol"):
                entrez_to_hugo[int(g["entrezGeneId"])] = str(g["hugoGeneSymbol"]).upper()
    cache_p.parent.mkdir(parents=True, exist_ok=True)
    cache_p.write_text(json.dumps(entrez_to_hugo), encoding="utf-8")
    return entrez_to_hugo


def fetch_cbioportal_w5_study(study_id: str, entrez_to_hugo: Dict[int, str], out_dir: Path, fetch_proteomics: bool = False) -> Dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    clin_p = out_dir / f"{study_id}_clinical.csv.gz"
    expr_p = out_dir / f"{study_id}_expr.csv.gz"
    mut_p = out_dir / f"{study_id}_mutations.csv.gz"
    prot_p = out_dir / f"{study_id}_protein.csv.gz"

    if not clin_p.exists():
        clin = curl4_json(f"https://www.cbioportal.org/api/studies/{study_id}/clinical-data?clinicalDataType=SAMPLE&projection=DETAILED", timeout=60)
        clin_pt = curl4_json(f"https://www.cbioportal.org/api/studies/{study_id}/clinical-data?clinicalDataType=PATIENT&projection=DETAILED", timeout=60)
        rows_s: Dict[str, Dict[str, Any]] = {}
        pt_attrs: Dict[str, Dict[str, Any]] = {}
        if isinstance(clin_pt, list):
            for item in clin_pt:
                pid = str(item.get("patientId", ""))
                pt_attrs.setdefault(pid, {})[str(item.get("clinicalAttributeId", ""))] = item.get("value")
        if isinstance(clin, list):
            for item in clin:
                sid = str(item.get("sampleId", ""))
                pid = str(item.get("patientId", ""))
                rec = rows_s.setdefault(sid, {"sampleId": sid, "patientId": pid, **pt_attrs.get(pid, {})})
                rec[str(item.get("clinicalAttributeId", ""))] = item.get("value")
        if rows_s:
            pd.DataFrame(list(rows_s.values())).to_csv(clin_p, index=False, compression="gzip")

    profs = curl4_json(f"https://www.cbioportal.org/api/studies/{study_id}/molecular-profiles", timeout=45)
    profs_l = profs if isinstance(profs, list) else []
    all_entrez = sorted(entrez_to_hugo.keys())

    if not mut_p.exists():
        mut_prof = next((p["molecularProfileId"] for p in profs_l if p.get("molecularAlterationType") == "MUTATION_EXTENDED"), None)
        if mut_prof and all_entrez:
            focus_entrez = [eid for eid, sym in entrez_to_hugo.items() if sym in W5_MUT_FOCUS_SYMS]
            m_data = curl4_json(
                f"https://www.cbioportal.org/api/molecular-profiles/{mut_prof}/mutations/fetch?projection=DETAILED",
                method="POST",
                payload={"sampleListId": f"{study_id}_all", "entrezGeneIds": focus_entrez or all_entrez[:120]},
                timeout=90,
            )
            if not isinstance(m_data, list):
                samps = curl4_json(f"https://www.cbioportal.org/api/studies/{study_id}/samples", timeout=45)
                sids = [s["sampleId"] for s in (samps or []) if isinstance(s, dict) and s.get("sampleId")]
                m_data = curl4_json(
                    f"https://www.cbioportal.org/api/molecular-profiles/{mut_prof}/mutations/fetch?projection=DETAILED",
                    method="POST",
                    payload={"sampleIds": sids[:5000], "entrezGeneIds": focus_entrez or all_entrez[:120]},
                    timeout=90,
                )
            if isinstance(m_data, list) and m_data:
                m_rows = []
                for m in m_data:
                    eid = int(m.get("entrezGeneId", 0))
                    sym = entrez_to_hugo.get(eid) or str((m.get("gene") or {}).get("hugoGeneSymbol", "")).upper()
                    m_rows.append({
                        "sampleId": m.get("sampleId"),
                        "patientId": m.get("patientId"),
                        "gene_symbol": sym,
                        "hugoGeneSymbol": sym,
                        "entrezGeneId": eid,
                        "mutationType": m.get("mutationType"),
                        "proteinChange": m.get("proteinChange"),
                        "chr": m.get("chr"),
                        "startPosition": m.get("startPosition"),
                        "variantAllele": m.get("variantAllele"),
                    })
                pd.DataFrame(m_rows).to_csv(mut_p, index=False, compression="gzip")

    def _fetch_numeric_profile(prof_id: str, dest_p: Path) -> None:
        if dest_p.exists() or not prof_id or not all_entrez:
            return
        samps = curl4_json(f"https://www.cbioportal.org/api/studies/{study_id}/samples", timeout=45)
        sids = [s["sampleId"] for s in (samps or []) if isinstance(s, dict) and s.get("sampleId")]
        if not sids:
            return
        acc_rows: List[Dict[str, Any]] = []
        for i in range(0, len(all_entrez), 350):
            chunk_e = all_entrez[i:i + 350]
            dat = curl4_json(
                f"https://www.cbioportal.org/api/molecular-profiles/{prof_id}/molecular-data/fetch",
                method="POST",
                payload={"sampleIds": sids[:900], "entrezGeneIds": chunk_e},
                timeout=90,
            )
            if isinstance(dat, list):
                for r in dat:
                    eid = int(r.get("entrezGeneId", 0))
                    sym = entrez_to_hugo.get(eid, "")
                    if sym:
                        acc_rows.append({"gene_symbol": sym, "sampleId": r.get("sampleId"), "value": r.get("value")})
        if acc_rows:
            piv = pd.DataFrame(acc_rows).pivot_table(index="gene_symbol", columns="sampleId", values="value", aggfunc="mean").reset_index()
            piv.to_csv(dest_p, index=False, compression="gzip")

    if not expr_p.exists():
        mrna_cands = [
            p["molecularProfileId"] for p in profs_l
            if p.get("molecularAlterationType") == "MRNA_EXPRESSION" and "ZSCORES" not in str(p.get("datatype", "")).upper() and "zscores" not in str(p.get("molecularProfileId", "")).lower()
        ]
        if not mrna_cands:
            mrna_cands = [p["molecularProfileId"] for p in profs_l if p.get("molecularAlterationType") == "MRNA_EXPRESSION"]
        pref_mrna = next((x for x in mrna_cands if "rna_seq" in x.lower()), mrna_cands[0] if mrna_cands else "")
        if pref_mrna:
            _fetch_numeric_profile(pref_mrna, expr_p)

    if fetch_proteomics and not prot_p.exists():
        prot_cands = [
            p["molecularProfileId"] for p in profs_l
            if p.get("molecularAlterationType") == "PROTEIN_LEVEL" and "rppa" not in str(p.get("molecularProfileId", "")).lower()
        ]
        if prot_cands:
            _fetch_numeric_profile(prot_cands[0], prot_p)

    return {"study_id": study_id, "clin": clin_p.exists(), "expr": expr_p.exists(), "mut": mut_p.exists(), "prot": prot_p.exists()}


def stage_shared_w5_portals(w5_cache: Path, base_cache: Path, universe: Set[str], id_maps: Dict[str, Dict[str, str]], scratch: Path) -> None:
    api_dir = w5_cache / "apis_w5"
    func_dir = w5_cache / "functional_w5"
    eqtl_dir = w5_cache / "eqtl_w5"
    for d in (api_dir, func_dir, eqtl_dir):
        d.mkdir(parents=True, exist_ok=True)

    # 1) PRISM 24Q2 (exact stage_w4_part1 line-streamer)
    out_pmeta = api_dir / "prism_24q2_w5_compounds_matched.csv"
    out_pmat = func_dir / "prism_24q2_w5_drug_matrix.csv.gz"
    if not out_pmat.exists() or out_pmat.stat().st_size < 1000:
        art_p = curl4_json("https://api.figshare.com/v2/articles/25917643", timeout=45)
        fp = {f["name"]: f["download_url"] for f in (art_p or {}).get("files", []) if isinstance(f, dict)}
        trt_k = next((k for k in fp if "treatment" in k.lower() or "compound" in k.lower()), None)
        mat_k = next((k for k in fp if "matrix" in k.lower() or "logfold_change" in k.lower() or "collapsed" in k.lower()), None)
        if trt_k and mat_k:
            tt = scratch / "prism_trt.csv"
            if curl4_download(fp[trt_k], tt, timeout=60):
                cdf = pd.read_csv(tt, low_memory=False)
                tt.unlink()
                ncol = next((c for c in cdf.columns if "name" in c.lower()), cdf.columns[0])
                id_col = next((c for c in cdf.columns if "column_name" in c.lower() or "broad_id" in c.lower() or "id" in c.lower()), cdf.columns[0])
                target_w5_drugs = [
                    "SELINEXOR", "KPT-330", "VERDINEXOR", "DAPORINAD", "FK866", "FK-866", "CHS-828", "GMX1778",
                    "TAZEMETOSTAT", "EPZ-6438", "GSK126", "ENTINOSTAT", "VORINOSTAT",
                    "OLAPARIB", "NIRAPARIB", "TALAZOPARIB", "RUCAPARIB", "VENETOCLAX", "ZOLEDRONATE", "ZOLEDRONIC",
                    "LAROTRECTINIB", "ENTRECTINIB", "SELPERCATINIB", "TRAMETINIB", "COBIMETINIB", "HYDROXYCHLOROQUINE",
                    "IMATINIB", "SUNITINIB", "REGORAFENIB", "RIPRETINIB", "AVAPRITINIB", "SHP099",
                    "ADAVOSERTIB", "AZD1775", "PREXASERTIB", "OSIMERTINIB", "ERLOTINIB", "GEFITINIB", "DABRAFENIB",
                    "FLUOROURACIL", "CAPECITABINE", "IRINOTECAN", "SN-38", "MERCAPTOPURINE",
                ]
                pat = "|".join(re.escape(x) for x in target_w5_drugs)
                m_comp = cdf[cdf[ncol].astype(str).str.upper().str.contains(pat, regex=True, na=False)].copy()
                write_clean_csv(out_pmeta, m_comp)
                tm = scratch / "prism_mat.csv"
                if not m_comp.empty and curl4_download(fp[mat_k], tm, timeout=180):
                    try:
                        want_ids = set(m_comp[id_col].astype(str).str.strip())
                        with open(tm, "r", encoding="utf-8", errors="replace") as fh:
                            hdr_cols = [c.strip().strip('"') for c in fh.readline().rstrip("\r\n").split(",")]
                        col_hits = [0] + [i for i, c in enumerate(hdr_cols[1:], start=1) if c in want_ids or any(c.startswith(w) for w in want_ids)]
                        if len(col_hits) >= 3:
                            df_pm = pd.read_csv(tm, usecols=col_hits, low_memory=False)
                            df_pm = df_pm.rename(columns={df_pm.columns[0]: "ModelID"})
                            df_pm.to_csv(out_pmat, index=False, compression="gzip")
                        else:
                            kept = []
                            with open(tm, "r", encoding="utf-8", errors="replace") as fh:
                                hdr_l = [c.strip().strip('"') for c in fh.readline().rstrip("\r\n").split(",")]
                                for ln in fh:
                                    c0 = ln.split(",", 1)[0].strip().strip('"')
                                    if c0 in want_ids or any(c0.startswith(w) for w in want_ids):
                                        kept.append([x.strip().strip('"') for x in ln.rstrip("\r\n").split(",")])
                            if kept:
                                df_tr = pd.DataFrame(kept, columns=hdr_l[:len(kept[0])]).drop_duplicates(hdr_l[0]).set_index(hdr_l[0]).T.reset_index().rename(columns={"index": "ModelID"})
                                df_tr.to_csv(out_pmat, index=False, compression="gzip")
                    finally:
                        if tm.exists():
                            tm.unlink()

    # 2) PubChem PUG-REST + fast ChEMBL compound properties (fast <3s total)
    out_chem = api_dir / "chembl_pubchem_w5_compounds.json"
    if not out_chem.exists():
        c_recs = []
        for cname in ["selinexor", "tazemetostat", "epacadostat", "hydroxychloroquine", "ripretinib", "avapritinib", "adavosertib", "fluorouracil", "irinotecan", "venetoclax"]:
            pj = curl4_json(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{cname}/property/MolecularFormula,MolecularWeight,XLogP,TPSA/JSON", timeout=15)
            props = (((pj or {}).get("PropertyTable") or {}).get("Properties") or [{}])[0]
            if props:
                c_recs.append({"compound_name": cname.upper(), "source": "PubChem_PUG_REST", **props})
        cj = curl4_json("https://www.ebi.ac.uk/chembl/api/data/molecule/CHEMBL3545185.json", timeout=8)
        if isinstance(cj, dict) and cj.get("molecule_chembl_id"):
            c_recs.append({"chembl_id": cj.get("molecule_chembl_id"), "pref_name": cj.get("pref_name"), "max_phase": cj.get("max_phase")})
        write_strict_json(out_chem, c_recs)

    # 3) ClinicalTrials.gov v2 LAG-3 vs TIGIT
    out_ct = api_dir / "ctgov_v2_lag3_vs_tigit_trials.csv"
    if not out_ct.exists():
        ct_rows = []
        for cls_name, intr in [("LAG3_RELATLIMAB", "relatlimab"), ("TIGIT_BLOCKADE", "tiragolumab OR vibostolimab OR ociperlimab")]:
            q_i = urllib.parse.quote(intr)
            cj = curl4_json(f"https://clinicaltrials.gov/api/v2/studies?query.intr={q_i}&pageSize=100", timeout=30)
            for st in ((cj or {}).get("studies") or []):
                ps = st.get("protocolSection") or {}
                idm = ps.get("identificationModule") or {}
                stm = ps.get("statusModule") or {}
                dsm = ps.get("designModule") or {}
                ct_rows.append({
                    "checkpoint_class": cls_name,
                    "nct_id": idm.get("nctId"),
                    "title": idm.get("briefTitle"),
                    "overall_status": stm.get("overallStatus"),
                    "phases": ",".join(dsm.get("phases") or []),
                    "has_results": bool(st.get("hasResults")),
                })
        write_clean_csv(out_ct, pd.DataFrame(ct_rows))

    # 4) EBI eQTL Catalogue R8 SuSiE Credible Sets (HTTPS ftp.ebi.ac.uk)
    out_eqtl = eqtl_dir / "eqtl_r8_w5_immune_complement_credible_sets.csv.gz"
    if not out_eqtl.exists():
        eq_rows = []
        for ctx, url in [
            ("GTEx_Lung_QTD000266", "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000015/QTD000266/QTD000266.credible_sets.tsv.gz"),
            ("BLUEPRINT_Monocyte_QTD000024", "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000002/QTD000024/QTD000024.credible_sets.tsv.gz"),
        ]:
            tf = scratch / f"{ctx}.tsv.gz"
            if curl4_download(url, tf, timeout=90):
                try:
                    df_q = pd.read_csv(tf, sep="\t", compression="gzip", low_memory=False)
                    mid_col = "molecular_trait_id" if "molecular_trait_id" in df_q.columns else df_q.columns[0]
                    df_q["gene_symbol"] = df_q[mid_col].astype(str).str.split(".").str[0].str.upper().map(lambda x: id_maps["ensg"].get(x, ""))
                    sub_q = df_q[df_q["gene_symbol"].isin(universe)].copy()
                    sub_q["context"] = ctx
                    eq_rows.append(sub_q)
                finally:
                    if tf.exists():
                        tf.unlink()
        if eq_rows:
            pd.concat(eq_rows, ignore_index=True).to_csv(out_eqtl, index=False, compression="gzip")


def run_stage_w5_part1() -> None:
    tmp_root = Path(tempfile.gettempdir())
    base_cache = Path(os.environ.get("RONC_CACHE_DIR", str(tmp_root / "ronc_cache")))
    w5_cache = Path(os.environ.get("RONC_W5_CACHE_DIR", str(tmp_root / "ronc_w5_cache")))
    geo_dir = w5_cache / "geo_w5"
    cbio_dir = w5_cache / "cbioportal_w5"
    geo_dir.mkdir(parents=True, exist_ok=True)
    cbio_dir.mkdir(parents=True, exist_ok=True)

    scratch = Path(tempfile.mkdtemp(prefix="ronc_w5_p1_"))
    try:
        universe = get_w5_universe(base_cache)
        id_maps = build_or_load_w5_id_maps(w5_cache, base_cache, universe, scratch)
        stage_shared_w5_portals(w5_cache, base_cache, universe, id_maps, scratch)
        print("[W5-P1] Shared portals complete.", flush=True)

        geo_specs = [
            ("GSE290438", "GSE290438_eltanexor_ubtf_aml.csv.gz", "normalized_counts", True),
            ("GSE256064", "GSE256064_selinexor_gbm_tpm.csv.gz", "selinexor", False),
            ("GSE315234", "GSE315234_xpo1_atrt_counts.csv.gz", "counts", True),
            ("GSE280576", "GSE280576_selinexor_mm.csv.gz", None, True),
            ("GSE318009", "GSE318009_xpo1_hcc.csv.gz", None, False),
            ("GSE341672", "GSE341672_mediola_olaparib_durva_tpm.csv.gz", "MEDIOLA", True),
            ("GSE315878", "GSE315878_ar_parpi_prostate_counts.csv.gz", "Counts", True),
            ("GSE342642", "GSE342642_olaparib_res_hgsoc.csv.gz", None, False),
            ("GSE247654", "GSE247654_bard1_ovarian.csv.gz", None, False),
            ("GSE319723", "GSE319723_nad_depletion_tpm.csv.gz", "TPM", True),
            ("GSE320431", "GSE320431_nad_parpi_res.csv.gz", "count", True),
            ("GSE310487", "GSE310487_fk866_ctcf_looping.csv.gz", "FK866", False),
            ("GSE285015", "GSE285015_tazemetostat_entinostat_tumor.csv.gz", "tazemetostat", False),
            ("GSE359002", "GSE359002_valemetostat_ezh12_tpm.csv.gz", "gene_tpm", True),
            ("GSE335381", "GSE335381_ezh2_immune_evasion_tpm.csv.gz", None, True),
            ("GSE265769", "GSE265769_pd1_tigit_human_hcc.csv.gz", "counts", True),
            ("GSE241212", "GSE241212_nonfucosylated_tigit_fcgr_tpm.csv.gz", None, True),
            ("GSE253237", "GSE253237_tdo2_ido1_at0174_tnbc.csv.gz", "AT0174", True),
            ("GSE253238", "GSE253238_at0174_rep.csv.gz", None, False),
            ("GSE319832", "GSE319832_ido1_metab_mcf7.csv.gz", None, False),
            ("GSE305292", "GSE305292_macrophage_ido1.csv.gz", None, False),
            ("GSE306605", "GSE306605_venetoclax_gammadelta_fao.csv.gz", "gene_counts", True),
            ("GSE320009", "GSE320009_mr1_mait_intratumoral.csv.gz", "gene_count", True),
            ("GSE271616", "GSE271616_stat5b_gammadelta_human.csv.gz", "normalized_counts_human", False),
            ("GSE355082", "GSE355082_human_lung_tls_geomx_q3.csv.gz", "TargetCountMatrix", False),
            ("GSE332987", "GSE332987_pepinemab_ici_tls.csv.gz", None, True),
        ]

        def _do_geo(spec: Tuple[str, str, Optional[str], bool]) -> str:
            gse, out_fn, pref, need_meta = spec
            ok = stage_geo_matrix_auto(gse, geo_dir / out_fn, universe, id_maps, scratch, preferred_substr=pref)
            if need_meta:
                sub_m = Path(tempfile.mkdtemp(prefix=f"m_{gse}_", dir=str(scratch)))
                try:
                    stage_geo_meta(gse, geo_dir, sub_m)
                finally:
                    shutil.rmtree(sub_m, ignore_errors=True)
            return f"{gse}:{ok}"

        with ThreadPoolExecutor(max_workers=4) as pool:
            futs = [pool.submit(_do_geo, sp) for sp in geo_specs]
            for f in as_completed(futs):
                print("[W5-P1-GEO]", f.result(), flush=True)

        stage_geo_meta("GSE225063", geo_dir, scratch)
        seg_out = geo_dir / "GSE355082_human_lung_tls_geomx_segments.tsv.gz"
        if not seg_out.exists():
            curl4_download(geo_suppl_url("GSE355082", "GSE355082_human_lung_TLS_GeoMx_SegmentProperties.tsv.gz"), seg_out, timeout=90)

        entrez_to_hugo = get_cbio_entrez_map(universe, w5_cache)
        cbio_p1 = [
            "ov_tcga_pan_can_atlas_2018",
            "prad_su2c_2019",
            "skcm_tcga_pan_can_atlas_2018",
            "skcm_dfci_2015",
            "luad_tcga_pan_can_atlas_2018",
            "coadread_tcga_pan_can_atlas_2018",
            "sarc_tcga_pan_can_atlas_2018",
        ]
        with ThreadPoolExecutor(max_workers=4) as pool:
            cfuts = [pool.submit(fetch_cbioportal_w5_study, sid, entrez_to_hugo, cbio_dir, False) for sid in cbio_p1]
            for cf in as_completed(cfuts):
                print("[W5-P1-CBIO]", cf.result(), flush=True)
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


if __name__ == "__main__":
    run_stage_w5_part1()
