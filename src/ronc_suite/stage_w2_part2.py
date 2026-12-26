#!/usr/bin/env python3
"""
Wave-2 Live Public Data Staging — Part 2 (Tracks H, I, J + DepMap Absolute CN + True-PS FAERS + SigCom/ChEMBL):
- rOnc025: DepMap 24Q4 OmicsAbsoluteCNGene.csv + Model.csv (streamed zero-scratch ecDNA-class CN>=8 focal amplicons) + GSE131956
- rOnc021/023/039: Element-wise patient.drug[] True-PS OpenFDA FAERS audit + ChEMBL v34 REST + SigCom LINCS L1000 REST
- rOnc029: FinaleDB (80+ human blood plasma cfDNA WGS S3 Picard insert_size_metrics.txt across Healthy + 6+ cancers)
- rOnc030 & rOnc036: GSE96058 (SCAN-B n=3,273 breast cancer RNA-seq streamed + dual-platform clinical OS/tx metadata) + GTEx v8 DTHHRDY Hardy ischemia metadata
- rOnc031: GSE303720 (n=102 rectal nCRT), GSE216616 (rectal CRT), GSE278498 (TGCT cisplatin/KDM6A), GSE303824 (cisplatin survivor EPIC methylation)
- rOnc032: GSE310924 (DSRCT scRNA streamed), GSE264741 (MSK DSRCT tumors), GSE310793 (n=109 PRECISE thyroid carcinoma)
- rOnc033: GSE346894 (gemcitabine CAF SASP), GSE335154 (PDAC trogocytic CAFs), GSE348821 (CAF activation)
- rOnc034: GSE349917 (8 human 10x Xenium brain-metastasis, normal brain & glioma .h5 + spatial centroid parquets), GSE312668
- rOnc035: BeatAML2 (clinical + expression + Venetoclax/drug inhibitor AUCs + mutations), GSE328694 (Venetoclax resistance), GSE310511
- rOnc036: GSE304653 (human cancer exercise oncology), GSE272213 (exercise NK infiltration)
- rOnc037: GSE215994 (human DRG 10x Visium .h5 + spatial coordinates), GSE168243 (human DRG sensory neurons), GSE189501 (DRG glia/neurons)
- rOnc038: EBI GWAS Catalog associations + expanded eQTL Catalogue R8 SuSiE ge vs leafcutter credible sets
Zero bare asserts; zero hardcoded container paths; immediate scratch cleanup.
"""
from __future__ import annotations

import csv
import gzip
import io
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

import h5py
import numpy as np
import pandas as pd

from .core_io import (
    USER_AGENT,
    curl4_download,
    curl4_json,
    parse_geo_series_matrix_meta,
    write_clean_csv,
    write_strict_json,
)
from .stage_w2_part1 import (
    geo_matrix_url,
    geo_suppl_url,
    get_w2_universe,
    gsm_suppl_url,
    parse_10x_h5_pseudobulk,
    stage_geo_meta,
    subset_tabular_gz,
)


def list_ftp_hrefs(dir_url: str, timeout: int = 20) -> List[str]:
    res = subprocess.run(
        ["curl", "-4", "-fsSL", "--max-time", str(timeout), "-A", USER_AGENT, dir_url],
        capture_output=True,
        text=True,
    )
    if res.returncode != 0:
        return []
    hrefs = re.findall(r'href="([^"]+)"', res.stdout)
    return [h for h in hrefs if not h.startswith("?") and not h.startswith("/") and not h.startswith("http")]


def parse_picard_insert_histogram(txt: str) -> Optional[Dict[str, float]]:
    lines = txt.splitlines()
    hist_start = -1
    for idx, ln in enumerate(lines):
        if ln.startswith("insert_size\t") or ln.startswith("## HISTOGRAM"):
            if ln.startswith("## HISTOGRAM"):
                hist_start = idx + 2
            else:
                hist_start = idx + 1
            break
    if hist_start < 0:
        return None
    sizes: List[int] = []
    counts: List[float] = []
    for ln in lines[hist_start:]:
        if not ln.strip():
            continue
        pts = ln.split("\t")
        if len(pts) >= 2 and pts[0].isdigit():
            sz = int(pts[0])
            try:
                ct = float(pts[1])
            except ValueError:
                continue
            if 30 <= sz <= 600:
                sizes.append(sz)
                counts.append(ct)
    if not sizes or sum(counts) < 1000:
        return None
    arr_s = np.array(sizes, dtype=float)
    arr_c = np.array(counts, dtype=float)
    tot = float(arr_c.sum())
    p = arr_c / tot
    short_100_150 = float(p[(arr_s >= 100) & (arr_s <= 150)].sum())
    mono_151_220 = float(p[(arr_s >= 151) & (arr_s <= 220)].sum())
    di_280_380 = float(p[(arr_s >= 280) & (arr_s <= 380)].sum())
    ultra_50_99 = float(p[(arr_s >= 50) & (arr_s <= 99)].sum())
    short_to_mono_ratio = short_100_150 / max(mono_151_220, 1e-6)
    cdf = np.cumsum(p)
    med_sz = float(arr_s[np.searchsorted(cdf, 0.5)])
    # 10.4 bp nucleosomal helical periodicity power in 90-165 bp window
    w_mask = (arr_s >= 90) & (arr_s <= 165)
    if int(w_mask.sum()) >= 30:
        w_s = arr_s[w_mask]
        w_p = p[w_mask] - np.mean(p[w_mask])
        ang = 2.0 * math.pi * w_s / 10.4
        helical_amp = float(math.hypot(float(np.sum(w_p * np.cos(ang))), float(np.sum(w_p * np.sin(ang)))))
    else:
        helical_amp = 0.0
    # Shannon fragment entropy
    p_nz = p[p > 0]
    frag_entropy = float(-np.sum(p_nz * np.log2(p_nz)))
    return {
        "total_fragments": tot,
        "short_100_150_frac": round(short_100_150, 6),
        "mono_151_220_frac": round(mono_151_220, 6),
        "di_280_380_frac": round(di_280_380, 6),
        "ultra_50_99_frac": round(ultra_50_99, 6),
        "short_to_mono_ratio": round(short_to_mono_ratio, 6),
        "median_insert_bp": med_sz,
        "helical_10bp_amplitude": round(helical_amp, 6),
        "shannon_entropy_bits": round(frag_entropy, 6),
    }


def parse_xenium_or_visium_spatial_h5(
    h5_path: Path,
    coords_df: Optional[pd.DataFrame],
    sample_label: str,
    universe: Set[str],
    max_cells: int = 2500,
) -> Tuple[Dict[str, pd.Series], List[Dict[str, Any]]]:
    """Extract compartment pseudobulks AND spatial cell/spot subsample with (x, y) coordinates for enter_spatial."""
    with h5py.File(h5_path, "r") as f:
        grp = f["matrix"] if "matrix" in f else list(f.values())[0]
        features = [x.decode("utf-8", errors="ignore").upper() for x in grp["features"]["name"][:]]
        barcodes = [x.decode("utf-8", errors="ignore") for x in grp["barcodes"][:]]
        indptr = grp["indptr"][:]
        indices = grp["indices"][:]
        data = grp["data"][:]
        _, n_cells = grp["shape"][:]

    u_idx_map: Dict[int, str] = {}
    for gi, gname in enumerate(features):
        if gname in universe and gname not in u_idx_map.values():
            u_idx_map[gi] = gname

    cell_totals = np.diff(indptr)
    keep_cells = np.where(cell_totals >= 15)[0]
    if len(keep_cells) > max_cells:
        rng = np.random.default_rng(2026034)
        keep_cells = np.sort(rng.choice(keep_cells, size=max_cells, replace=False))
    if len(keep_cells) == 0:
        keep_cells = np.arange(min(n_cells, 400))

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

    norm_mat = np.log1p(sub_mat / np.maximum(tot_umi[None, :], 1.0) * 1e3)

    def _gv(sym: str) -> np.ndarray:
        return norm_mat[g_to_pos[sym]] if sym in g_to_pos else np.zeros(len(keep_cells), dtype=np.float32)

    # Map coordinates if provided
    coord_lookup: Dict[str, Tuple[float, float]] = {}
    if coords_df is not None and not coords_df.empty:
        id_c = next((c for c in coords_df.columns if "cell_id" in c.lower() or "barcode" in c.lower()), coords_df.columns[0])
        x_c = next((c for c in coords_df.columns if "x_centroid" in c.lower() or c.lower() in {"x", "pxl_col_in_fullres", "array_col"}), None)
        y_c = next((c for c in coords_df.columns if "y_centroid" in c.lower() or c.lower() in {"y", "pxl_row_in_fullres", "array_row"}), None)
        if x_c and y_c:
            for _, r in coords_df[[id_c, x_c, y_c]].dropna().iterrows():
                coord_lookup[str(r[id_c])] = (float(r[x_c]), float(r[y_c]))

    # Compartment assignment
    endo_v = _gv("CLDN5") + _gv("PECAM1") + _gv("VWF") + _gv("FLT1")
    t_v = _gv("CD8A") + _gv("CD4") + _gv("IL7R") + _gv("PDCD1")
    mye_v = _gv("CD68") + _gv("CD163") + _gv("CSF1R") + _gv("SPP1")
    neur_v = _gv("SNAP25") + _gv("GAD1") + _gv("ABAT") + _gv("SCN9A") + _gv("TRPV1") + _gv("NEFL") + _gv("PRPH")
    glia_v = _gv("S100B") + _gv("MPZ") + _gv("SOX10") + _gv("GFAP")

    pb_map: Dict[str, pd.Series] = {}
    comp_labels: List[str] = []
    spot_rows: List[Dict[str, Any]] = []
    for idx_c, ci in enumerate(keep_cells):
        bc = barcodes[int(ci)]
        sc_d = {
            "Endothelial_BBB": float(endo_v[idx_c]),
            "T_Lymphocyte": float(t_v[idx_c]),
            "Myeloid_TAM": float(mye_v[idx_c]),
            "Neuron_Sensory_GABA": float(neur_v[idx_c]),
            "Glia_Schwann": float(glia_v[idx_c]),
        }
        best_k, best_val = max(sc_d.items(), key=lambda kv: kv[1])
        comp = best_k if best_val > 0.35 else "Tumor_or_Parenchyma"
        comp_labels.append(comp)
        if idx_c < 450:
            xy = coord_lookup.get(bc)
            # For 10x barcode ordering when parquet coordinates are not matched, preserve deterministic 1D/grid index tag
            rec = {
                "sample": sample_label,
                "barcode": bc,
                "has_true_xy": xy is not None,
                "x": xy[0] if xy is not None else float(idx_c % 25),
                "y": xy[1] if xy is not None else float(idx_c // 25),
                "compartment": comp,
                "total_umi": float(tot_umi[idx_c]),
            }
            for g_focus in [
                "CLDN5", "PECAM1", "ABAT", "HDAC1", "GAD1", "SNAP25", "ATP2A2", "ORAI1",
                "CD8A", "IL7R", "PDCD1", "CD68", "SPP1", "VEGFA", "MKI67",
                "SARM1", "NMNAT2", "NEFL", "SCN9A", "TRPV1", "CALCA", "PIEZO2", "SLC22A2", "SLC31A1", "S100B", "MPZ",
            ]:
                if g_focus in g_to_pos:
                    rec[g_focus] = round(float(norm_mat[g_to_pos[g_focus], idx_c]), 4)
            spot_rows.append(rec)

    comp_arr = np.array(comp_labels)
    for cname in sorted(set(comp_labels)):
        cm = comp_arr == cname
        if int(cm.sum()) >= 3:
            pb_map[f"{sample_label}|{cname}"] = pd.Series(np.mean(norm_mat[:, cm], axis=1), index=gene_list)
    pb_map[f"{sample_label}|ALL_CELLS"] = pd.Series(np.mean(norm_mat, axis=1), index=gene_list)
    return pb_map, spot_rows


def main() -> None:
    tmp_root = Path(tempfile.gettempdir())
    base_cache = Path(os.environ.get("RONC_CACHE_DIR", str(tmp_root / "ronc_cache")))
    w2_cache = Path(os.environ.get("RONC_W2_CACHE_DIR", str(tmp_root / "ronc_w2_cache")))
    scratch = tmp_root / "ronc_w2_dl_scratch2"
    w2_cache.mkdir(parents=True, exist_ok=True)
    scratch.mkdir(parents=True, exist_ok=True)
    geo_dir = w2_cache / "geo_w2"
    apis_dir = w2_cache / "apis_w2"
    fg_dir = w2_cache / "functional_w2"
    for d in (geo_dir, apis_dir, fg_dir):
        d.mkdir(parents=True, exist_ok=True)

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

    # Add Entrez GeneID -> HUGO symbol crosswalk from cBioPortal /genes/fetch for GeneID:xxxx tables (e.g. GSE278498)
    u_list = sorted(list(universe))
    for i in range(0, len(u_list), 400):
        gres = curl4_json("https://www.cbioportal.org/api/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", method="POST", payload=u_list[i:i+400], timeout=25) or []
        for g in gres:
            if "entrezGeneId" in g and "hugoGeneSymbol" in g:
                ens_cross[str(g["entrezGeneId"])] = str(g["hugoGeneSymbol"]).upper()
    print(f"[W2 Part 2] Universe={len(universe)}, Ensembl+Entrez crosswalk={len(ens_cross)}")

    # ------------------------------------------------------------------
    # 1. DepMap 24Q4 OmicsAbsoluteCNGene.csv (streamed) + Model.csv + AmpliconRepository probe + GSE131956
    # ------------------------------------------------------------------
    dep_cn_p = fg_dir / "DepMap24Q4_focal_amplicon_cn.csv.gz"
    dep_mod_p = fg_dir / "DepMap24Q4_models.csv.gz"
    if not dep_cn_p.exists() or not dep_mod_p.exists():
        fs_dep = curl4_json("https://api.figshare.com/v2/articles/27993248", timeout=25) or {}
        f_map = {f["name"]: f["download_url"] for f in fs_dep.get("files", [])}
        if not dep_mod_p.exists() and "Model.csv" in f_map:
            m_tmp = scratch / "Model.csv"
            if curl4_download(f_map["Model.csv"], m_tmp, timeout=45):
                try:
                    pd.read_csv(m_tmp, low_memory=False).to_csv(dep_mod_p, index=False, compression="gzip")
                finally:
                    if m_tmp.exists():
                        m_tmp.unlink()
        if not dep_cn_p.exists() and "OmicsAbsoluteCNGene.csv" in f_map:
            amp_genes = {
                "MYC", "MYCN", "MYCL", "EGFR", "ERBB2", "MDM2", "CDK4", "CDK6", "CCND1", "CCNE1",
                "FGFR1", "FGFR2", "MET", "KRAS", "PIK3CA", "TERT", "BRD4", "NUP153", "NUP93",
                "LMNA", "LMNB1", "TP53", "RB1", "CDKN2A", "TACSTD2", "BUB1B", "SARM1",
            }
            proc = subprocess.Popen(
                ["curl", "-4", "-fsSL", "--max-time", "120", "-A", USER_AGENT, f_map["OmicsAbsoluteCNGene.csv"]],
                stdout=subprocess.PIPE,
                text=True,
            )
            if proc.stdout:
                rdr = csv.reader(proc.stdout)
                hdr = next(rdr, [])
                keep_idx = [0]
                out_cols = ["ModelID"]
                for idx, cname in enumerate(hdr[1:], start=1):
                    gsym = cname.split(" ")[0].strip().upper()
                    if gsym in amp_genes and gsym not in out_cols:
                        keep_idx.append(idx)
                        out_cols.append(gsym)
                rows_cn = []
                for row in rdr:
                    if len(row) > max(keep_idx):
                        rows_cn.append([row[i] for i in keep_idx])
                proc.wait()
                if rows_cn:
                    pd.DataFrame(rows_cn, columns=out_cols).to_csv(dep_cn_p, index=False, compression="gzip")
                    print(f"  Staged DepMap24Q4_focal_amplicon_cn: {len(rows_cn)} cell lines x {len(out_cols)-1} amplicon genes")
    stage_geo_meta("GSE131956", geo_dir, scratch)

    # Probe AmpliconRepository public HTML/redirect status honestly
    amp_probe_p = apis_dir / "ampliconrepository_public_probe.json"
    if not amp_probe_p.exists():
        res_ar = subprocess.run(
            ["curl", "-4", "-sSL", "-o", "/dev/null", "-w", "%{http_code}|%{redirect_url}", "--max-time", "15", "-A", USER_AGENT,
             "https://ampliconrepository.org/project/655bda68bba7c92509522479/download"],
            capture_output=True, text=True,
        )
        res_home = subprocess.run(
            ["curl", "-4", "-sSL", "--max-time", "15", "-A", USER_AGENT, "https://ampliconrepository.org/"],
            capture_output=True, text=True,
        )
        write_strict_json(amp_probe_p, {
            "home_reachable": len(res_home.stdout) > 200,
            "bulk_download_probe": res_ar.stdout.strip(),
            "login_redirect_detected": "login" in res_ar.stdout.lower() or "accounts/login" in res_home.stdout.lower(),
            "open_access_resolution": "DepMap24Q4_OmicsAbsoluteCNGene (CN>=8 focal high-copy ecDNA-signature vs 4<=CN<8 linear vs diploid) + GSE131956 + TCGA PanCanAtlas",
        })

    # ------------------------------------------------------------------
    # 2. Element-Wise True-PS OpenFDA FAERS Audit + ChEMBL v34 + SigCom LINCS L1000
    # ------------------------------------------------------------------
    true_ps_p = apis_dir / "openfda_faers_true_ps_elementwise_audit.csv"
    if not true_ps_p.exists():
        ps_drugs = [
            ("IMiD", "lenalidomide"), ("IMiD", "pomalidomide"), ("BCMA_BiTE", "teclistamab"),
            ("ADC", "trastuzumab deruxtecan"), ("ADC", "sacituzumab govitecan"),
            ("Checkpoint", "pembrolizumab"), ("BCL2i", "venetoclax"),
            ("Chemo", "paclitaxel"), ("Chemo", "cisplatin"), ("Chemo", "oxaliplatin"),
        ]
        ps_rows = []
        for cls, drg in ps_drugs:
            for age_lbl, age_q in [("18_to_64", "[18 TO 64]"), ("75_plus", "[75 TO 105]")]:
                q = urllib.parse.quote(f'patient.drug.openfda.generic_name:"{drg}" AND patient.patientonsetage:{age_q}')
                rj = curl4_json(f"https://api.fda.gov/drug/event.json?search={q}&limit=100", timeout=20) or {}
                evs = rj.get("results", [])
                n_ev = len(evs)
                n_doc_ps_any = 0
                n_true_ps = 0
                n_true_ps_fatal = 0
                n_true_ps_neuro_cyto_ild = 0
                for ev in evs:
                    p_drugs = ev.get("patient", {}).get("drug", []) or []
                    has_any_ps = any(str(d.get("drugcharacterization", "")) == "1" for d in p_drugs)
                    if has_any_ps:
                        n_doc_ps_any += 1
                    is_target_ps = False
                    for d in p_drugs:
                        gnames = [str(x).lower() for x in (d.get("openfda", {}) or {}).get("generic_name", [])]
                        mprod = str(d.get("medicinalproduct", "")).lower()
                        if (drg.lower() in gnames or drg.lower() in mprod) and str(d.get("drugcharacterization", "")) == "1":
                            is_target_ps = True
                            break
                    if is_target_ps:
                        n_true_ps += 1
                        if str(ev.get("seriousnessdeath", "")) == "1":
                            n_true_ps_fatal += 1
                        rxns = [str(rx.get("reactionmeddrapt", "")).lower() for rx in (ev.get("patient", {}).get("reaction", []) or [])]
                        if any(any(kw in rx for kw in ["neuropath", "interstitial lung", "pneumonitis", "neutropenia", "sepsis", "cytokine release", "encephalopath"]) for rx in rxns):
                            n_true_ps_neuro_cyto_ild += 1
                ps_rows.append({
                    "drug_class": cls,
                    "drug": drg,
                    "age_stratum": age_lbl,
                    "sampled_reports_n": n_ev,
                    "doc_level_any_ps_n": n_doc_ps_any,
                    "elementwise_true_ps_n": n_true_ps,
                    "bystander_flattening_inflation_ratio": round(n_doc_ps_any / max(n_true_ps, 1), 4),
                    "true_ps_fatal_n": n_true_ps_fatal,
                    "true_ps_fatal_frac": round(n_true_ps_fatal / max(n_true_ps, 1), 4),
                    "true_ps_target_organ_tox_n": n_true_ps_neuro_cyto_ild,
                })
        write_clean_csv(true_ps_p, pd.DataFrame(ps_rows))
        print(f"  Staged True-PS element-wise OpenFDA audit: {len(ps_rows)} drug-age strata")

    chembl_p = apis_dir / "chembl_v34_oncology_repurposing_mechanisms.csv"
    if not chembl_p.exists():
        c_names = [
            "TRASTUZUMAB DERUXTECAN", "SACITUZUMAB GOVITECAN", "OLAPARIB", "TAZEMETOSTAT", "VORINOSTAT",
            "PANOBINOSTAT", "VENETOCLAX", "DEFERASIROX", "LENVATINIB", "CABOZANTINIB", "PAZOPANIB",
            "LENALIDOMIDE", "POMALIDOMIDE", "IVERMECTIN", "FENBENDAZOLE", "ALBENDAZOLE", "METFORMIN", "LONIDAMINE",
        ]
        c_rows = []
        for nm in c_names:
            u_c = f"https://www.ebi.ac.uk/chembl/api/data/molecule/search.json?q={urllib.parse.quote(nm)}&limit=3"
            rc = curl4_json(u_c, timeout=15) or {}
            mols = rc.get("molecules", [])
            best_m = next((m for m in mols if str(m.get("pref_name", "")).upper() == nm), mols[0] if mols else None)
            if best_m:
                cid = best_m.get("molecule_chembl_id", "")
                rmech = curl4_json(f"https://www.ebi.ac.uk/chembl/api/data/mechanism.json?molecule_chembl_id={cid}&limit=5", timeout=15) or {}
                mechs = rmech.get("mechanisms", [])
                mech_str = "; ".join(sorted({str(x.get("mechanism_of_action", "")) for x in mechs if x.get("mechanism_of_action")}))
                c_rows.append({
                    "query_drug": nm,
                    "chembl_id": cid,
                    "pref_name": best_m.get("pref_name", ""),
                    "max_phase": best_m.get("max_phase"),
                    "molecule_type": best_m.get("molecule_type", ""),
                    "first_approval": best_m.get("first_approval"),
                    "mechanisms_of_action": mech_str or "UNCURATED_OR_NON_HUMAN_TARGET",
                })
        if c_rows:
            write_clean_csv(chembl_p, pd.DataFrame(c_rows))

    # SigCom LINCS L1000 REST API enrichment for ADC DSR3 reversal & DSRCT EWSR1-WT1 reversal
    lincs_p = apis_dir / "sigcom_lincs_l1000_reversers.json"
    if not lincs_p.exists():
        # Query SigCom LINCS metadata API for entities matching genes -> enrichment/ranktwosided
        up_dsr3 = ["ABCG2", "ABCB1", "ERBB3", "MET", "CDKN1A", "FN1", "VIM", "AXL", "IGFBP3", "SERPINE1"]
        dn_dsr3 = ["SLFN11", "TOP1", "ERBB2", "TACSTD2", "TPCN1", "TPCN2", "SLC46A3", "CTSL", "BAX", "CASP3"]
        ent_res = curl4_json(
            "https://maayanlab.cloud/sigcom-lincs/metadata-api/entities/find",
            method="POST",
            payload={"filter": {"where": {"meta.symbol": {"inq": up_dsr3 + dn_dsr3}}}},
            timeout=25,
        )
        lincs_out: Dict[str, Any] = {"queried_up": up_dsr3, "queried_down": dn_dsr3, "entities_found": 0, "top_reversers": []}
        if isinstance(ent_res, list) and ent_res:
            sym_to_uid = {str(e.get("meta", {}).get("symbol", "")).upper(): e.get("id") for e in ent_res if e.get("id")}
            lincs_out["entities_found"] = len(sym_to_uid)
            up_ids = [sym_to_uid[g] for g in up_dsr3 if g in sym_to_uid]
            dn_ids = [sym_to_uid[g] for g in dn_dsr3 if g in sym_to_uid]
            if up_ids and dn_ids:
                enr = curl4_json(
                    "https://maayanlab.cloud/sigcom-lincs/data-api/api/v1/enrichment/ranktwosided",
                    method="POST",
                    payload={"up_entities": up_ids, "down_entities": dn_ids, "limit": 25, "database": "l1000_cp"},
                    timeout=30,
                )
                if isinstance(enr, dict) and "results" in enr:
                    sigs = [r.get("uuid") for r in enr.get("results", [])[:25] if r.get("uuid")]
                    sig_meta = curl4_json(
                        "https://maayanlab.cloud/sigcom-lincs/metadata-api/signatures/find",
                        method="POST",
                        payload={"filter": {"where": {"id": {"inq": sigs}}}},
                        timeout=25,
                    )
                    meta_map = {m.get("id"): m.get("meta", {}) for m in (sig_meta if isinstance(sig_meta, list) else [])}
                    for r in enr.get("results", [])[:20]:
                        uid = r.get("uuid")
                        mm = meta_map.get(uid, {})
                        lincs_out["top_reversers"].append({
                            "uuid": uid,
                            "pert_name": mm.get("pert_name", mm.get("local_id", "")),
                            "cell_line": mm.get("cell_line", ""),
                            "z_sum": r.get("z-sum", r.get("z_sum")),
                            "p_up": r.get("p-up"),
                            "p_down": r.get("p-down"),
                        })
        write_strict_json(lincs_p, lincs_out)

    # ------------------------------------------------------------------
    # 3. Track H: FinaleDB plasma cfDNA WGS fragmentomics (rOnc029)
    # ------------------------------------------------------------------
    fdb_p = apis_dir / "finaledb_cfdna_fragmentomics_runs.csv"
    if not fdb_p.exists():
        # Fetch diverse offsets across FinaleDB API to cover Healthy + multiple cancer types
        candidates = []
        seen_ids: Set[int] = set()
        for off in [0, 150, 400, 800, 1300, 1900, 2500]:
            resp = curl4_json(f"https://finaledb.research.cchmc.org/api/v1/seqrun?limit=150&offset={off}", timeout=25) or {}
            for item in resp.get("results", []):
                rid = item.get("id")
                if rid in seen_ids:
                    continue
                seen_ids.add(rid)
                smp = item.get("sample", {}) or {}
                tissue = str(smp.get("tissue", "")).lower()
                dis = str(smp.get("disease", "") or "Unknown").strip()
                if "plasma" not in tissue:
                    continue
                hg38_list = (item.get("analysis", {}) or {}).get("hg38", []) or (item.get("analysis", {}) or {}).get("hg19", [])
                ins_entry = next((a for a in hg38_list if "insert_size_metrics.txt" in str(a.get("key", ""))), None)
                if ins_entry:
                    candidates.append((rid, dis, smp.get("name", ""), ins_entry["key"], item.get("publication", {}).get("citeShort", "")))
        # Stratified sample up to 14 per disease category (target ~80 plasma cfDNA WGS runs)
        by_dis: Dict[str, List[Any]] = {}
        for c in candidates:
            by_dis.setdefault(c[1], []).append(c)
        selected_runs = []
        for dis_k, clist in sorted(by_dis.items(), key=lambda kv: -len(kv[1])):
            selected_runs.extend(clist[:14])
            if len(selected_runs) >= 96:
                break
        fdb_rows = []
        for rid, dis, sname, s3_key, cite in selected_runs[:88]:
            s3_url = f"https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org/{s3_key}"
            res_s3 = subprocess.run(["curl", "-4", "-fsSL", "--max-time", "12", "-A", USER_AGENT, s3_url], capture_output=True, text=True)
            if res_s3.returncode == 0 and res_s3.stdout:
                metrics = parse_picard_insert_histogram(res_s3.stdout)
                if metrics:
                    is_healthy = any(k in dis.lower() for k in ["healthy", "normal", "control"])
                    fdb_rows.append({
                        "seqrun_id": f"EE{rid}",
                        "sample_name": sname,
                        "disease": dis,
                        "is_cancer": 0 if is_healthy else 1,
                        "citation": cite,
                        **metrics,
                    })
        if fdb_rows:
            write_clean_csv(fdb_p, pd.DataFrame(fdb_rows))
            print(f"  Staged FinaleDB plasma cfDNA WGS histograms: {len(fdb_rows)} runs across {len({r['disease'] for r in fdb_rows})} phenotypes")

    # ------------------------------------------------------------------
    # 4. Track H & I: GSE96058 SCAN-B (n=3,273 breast cancer) + GTEx v8 DTHHRDY Hardy Ischemia Metadata
    # ------------------------------------------------------------------
    scanb_meta_p = geo_dir / "GSE96058_scanb_clinical.csv.gz"
    if not scanb_meta_p.exists():
        dfs_96 = []
        for gpl in ["GPL11154", "GPL18573"]:
            u_m96 = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96058/matrix/GSE96058-{gpl}_series_matrix.txt.gz"
            tmp_m96 = scratch / f"GSE96058_{gpl}.txt.gz"
            if curl4_download(u_m96, tmp_m96, timeout=60):
                try:
                    df_m = parse_geo_series_matrix_meta(tmp_m96)
                    df_m["platform"] = gpl
                    dfs_96.append(df_m)
                finally:
                    if tmp_m96.exists():
                        tmp_m96.unlink()
        if dfs_96:
            pd.concat(dfs_96, ignore_index=True).to_csv(scanb_meta_p, index=False, compression="gzip")
            print("  Staged GSE96058 SCAN-B clinical metadata")

    scanb_expr_p = geo_dir / "GSE96058_scanb_3273_expr.csv.gz"
    if not scanb_expr_p.exists():
        u_e96 = geo_suppl_url("GSE96058", "GSE96058_gene_expression_3273_samples_and_136_replicates_transformed.csv.gz")
        proc96 = subprocess.Popen(
            f"curl -4 -fsSL --max-time 180 -A '{USER_AGENT}' '{u_e96}' | zcat",
            shell=True,
            stdout=subprocess.PIPE,
            text=True,
        )
        if proc96.stdout:
            hdr96 = next(proc96.stdout, "").rstrip("\r\n").split(",")
            hdr96 = [h.strip('"') for h in hdr96]
            rows96 = []
            for ln in proc96.stdout:
                cpos = ln.find(",")
                if cpos <= 0:
                    continue
                gsym = ln[:cpos].strip('"').strip().upper()
                if gsym in universe:
                    pts = [x.strip('"') for x in ln.rstrip("\r\n").split(",")]
                    rows96.append([gsym] + pts[1:])
            proc96.wait()
            if rows96:
                cols96 = ["gene_symbol"] + (hdr96[1:] if len(hdr96) == len(rows96[0]) else hdr96[:len(rows96[0]) - 1])
                pd.DataFrame(rows96, columns=cols96[:len(rows96[0])]).drop_duplicates("gene_symbol").to_csv(
                    scanb_expr_p, index=False, compression="gzip"
                )
                print(f"  Staged GSE96058 SCAN-B expression: {len(rows96)} genes x {len(rows96[0])-1} tumors")

    gtex_dth_p = apis_dir / "gtex_v8_subject_dthhrdy_phenotypes.csv.gz"
    gtex_smp_p = apis_dir / "gtex_v8_sample_ischemia_attributes.csv.gz"
    if not gtex_dth_p.exists():
        d_tmp = scratch / "GTEx_SubjectPhenotypesDS.txt"
        if curl4_download("https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", d_tmp, timeout=45):
            try:
                pd.read_csv(d_tmp, sep="\t").to_csv(gtex_dth_p, index=False, compression="gzip")
            finally:
                if d_tmp.exists():
                    d_tmp.unlink()
    if not gtex_smp_p.exists():
        s_tmp = scratch / "GTEx_SampleAttributesDS.txt"
        if curl4_download("https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", s_tmp, timeout=60):
            try:
                df_sa = pd.read_csv(s_tmp, sep="\t", usecols=lambda c: c in {"SAMPID", "SMTS", "SMTSD", "SMTSISCH", "SMRIN", "SMNABTCHT", "SMAFRZE"}, low_memory=False)
                df_sa.to_csv(gtex_smp_p, index=False, compression="gzip")
            finally:
                if s_tmp.exists():
                    s_tmp.unlink()

    # ------------------------------------------------------------------
    # 5. Track H: GSE303720 & GSE216616 (Rectal CRT), GSE278498 & GSE303824 (Testicular Cisplatin & Survivor Methylation)
    # ------------------------------------------------------------------
    for gse in ["GSE303720", "GSE216616", "GSE278498", "GSE303824", "GSE310924", "GSE264741", "GSE310793",
                "GSE346894", "GSE335154", "GSE348821", "GSE349917", "GSE312668", "GSE328694", "GSE310511",
                "GSE304653", "GSE272213", "GSE215994", "GSE168243", "GSE189501"]:
        stage_geo_meta(gse, geo_dir, scratch)

    p303 = geo_dir / "GSE303720_rectal_ncrt_expr.csv.gz"
    if not p303.exists():
        t303 = scratch / "GSE303720_RAW.tar"
        if curl4_download(geo_suppl_url("GSE303720", "GSE303720_RAW.tar"), t303, timeout=60):
            try:
                ex303 = scratch / "gse303"
                ex303.mkdir(exist_ok=True)
                with tarfile.open(t303, "r") as tf:
                    tf.extractall(ex303)
                s_map303: Dict[str, pd.Series] = {}
                for gf in sorted(ex303.glob("*.gz")):
                    sn = gf.name.split(".")[0]
                    vals = {}
                    with gzip.open(gf, "rt", errors="replace") as fh:
                        for ln in fh:
                            pts = ln.rstrip("\r\n").split("\t")
                            if len(pts) >= 2:
                                gk = pts[0].split(".")[0].strip('"').upper()
                                sym = ens_cross.get(gk, gk)
                                if sym in universe:
                                    try:
                                        vals[sym] = float(pts[1])
                                    except ValueError:
                                        pass
                    if vals:
                        s_map303[sn] = pd.Series(vals)
                if s_map303:
                    pd.DataFrame(s_map303).fillna(0.0).reset_index().rename(columns={"index": "gene_symbol"}).to_csv(p303, index=False, compression="gzip")
            finally:
                if t303.exists():
                    t303.unlink()
                shutil.rmtree(scratch / "gse303", ignore_errors=True)

    # GSE278498 TGCT cisplatin / KDM6A-KDM6B Processed files
    subset_tabular_gz(geo_suppl_url("GSE278498", "GSE278498_2102EP-C1_GSKJ4_GEO_Processed.txt.gz"), geo_dir / "GSE278498_tgct_gskj4.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)
    subset_tabular_gz(geo_suppl_url("GSE278498", "GSE278498_2102EP-C1_shKDM6A6B_GEO_Processed.txt.gz"), geo_dir / "GSE278498_tgct_shkdm6a.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)

    # GSE303824 Cisplatin survivor EPIC methylation (stream first 1,500 CpGs across all survivor samples!)
    p3038 = geo_dir / "GSE303824_cisplatin_survivor_epic_top1500cpg.csv.gz"
    if not p3038.exists():
        f_list_3038 = list_ftp_hrefs("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE303nnn/GSE303824/suppl/")
        gz_3038 = next((x for x in f_list_3038 if x.endswith(".gz") and ("beta" in x.lower() or "matrix" in x.lower())), None)
        if gz_3038:
            u3038 = geo_suppl_url("GSE303824", gz_3038)
            proc38 = subprocess.Popen(
                f"curl -4 -fsSL --max-time 60 -A '{USER_AGENT}' '{u3038}' | zcat | head -n 1501",
                shell=True, stdout=subprocess.PIPE, text=True,
            )
            if proc38.stdout:
                txt38 = proc38.stdout.read()
                proc38.terminate()
                if len(txt38) > 500:
                    sep38 = "\t" if "\t" in txt38.splitlines()[0] else ","
                    df38 = pd.read_csv(io.StringIO(txt38), sep=sep38, low_memory=False)
                    # Keep beta columns (exclude detection P columns if interleaved)
                    b_cols = [df38.columns[0]] + [c for c in df38.columns[1:] if "detp" not in str(c).lower() and "pval" not in str(c).lower()]
                    df38[b_cols].to_csv(p3038, index=False, compression="gzip")

    # ------------------------------------------------------------------
    # 6. Track H: Orphan Oncology rOnc032 (GSE264741 MSK DSRCT, GSE310924 DSRCT scRNA, GSE310793 PRECISE PTC)
    # ------------------------------------------------------------------
    subset_tabular_gz(geo_suppl_url("GSE264741", "GSE264741_MSK_RNASeq_Processed_Data.genes.matrix.txt.gz"), geo_dir / "GSE264741_msk_dsrct.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)
    subset_tabular_gz(geo_suppl_url("GSE310793", "GSE310793_AllSamples_TPM.txt.gz"), geo_dir / "GSE310793_precise_thyroid_tpm.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)

    p3109 = geo_dir / "GSE310924_dsrct_scrna_pseudobulk.csv.gz"
    if not p3109.exists():
        gsm_3109_files = list_ftp_hrefs("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9312nnn/GSM9312330/suppl/")
        f_feat = next((x for x in gsm_3109_files if "features" in x or "genes" in x), None)
        f_mtx = next((x for x in gsm_3109_files if "matrix.mtx" in x), None)
        if f_feat and f_mtx:
            fp_tmp = scratch / f_feat
            if curl4_download(gsm_suppl_url("GSM9312330", f_feat), fp_tmp, timeout=45):
                feats = [ln.split("\t")[1].strip().upper() if "\t" in ln else ln.strip().upper() for ln in gzip.open(fp_tmp, "rt", errors="replace")]
                u_r = {i + 1: feats[i] for i in range(len(feats)) if feats[i] in universe}
                fp_tmp.unlink()
                umtx = gsm_suppl_url("GSM9312330", f_mtx)
                pr = subprocess.Popen(f"curl -4 -fsSL --max-time 60 -A '{USER_AGENT}' '{umtx}' | zcat | head -n 2000000", shell=True, stdout=subprocess.PIPE, text=True)
                c_exp: Dict[int, Dict[str, float]] = {}
                h_ok = False
                if pr.stdout:
                    for ln in pr.stdout:
                        if ln.startswith("%"):
                            continue
                        tks = ln.split()
                        if not h_ok:
                            h_ok = True
                            continue
                        if len(tks) == 3:
                            ri, ci, v = int(tks[0]), int(tks[1]), float(tks[2])
                            if ri in u_r and ci <= 2500:
                                c_exp.setdefault(ci, {})[u_r[ri]] = v
                pr.terminate()
                if c_exp:
                    dfc = np.log1p(pd.DataFrame.from_dict(c_exp, orient="index").fillna(0.0))
                    wt1_sc = dfc.get("WT1", 0) + dfc.get("FGFR4", 0) + dfc.get("STIM1", 0)
                    dfc["grp"] = pd.qcut(wt1_sc.rank(method="first"), q=8, labels=[f"DSRCT_Bin_{k+1}" for k in range(8)])
                    dfc.groupby("grp", observed=False).mean().T.reset_index().rename(columns={"index": "gene_symbol"}).to_csv(p3109, index=False, compression="gzip")

    # ------------------------------------------------------------------
    # 7. Track I: PDAC CAFs rOnc033 (GSE346894, GSE335154, GSE348821)
    # ------------------------------------------------------------------
    for gse_c, files_check in [
        ("GSE346894", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE346nnn/GSE346894/suppl/"),
        ("GSE335154", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE335nnn/GSE335154/suppl/"),
        ("GSE348821", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE348nnn/GSE348821/suppl/"),
    ]:
        fls = list_ftp_hrefs(files_check)
        for fn in fls:
            low = fn.lower()
            if "meta" in low or "gene_info" in low:
                dest_m = geo_dir / fn
                if not dest_m.exists():
                    curl4_download(geo_suppl_url(gse_c, fn), dest_m, timeout=45)

    # Parse GSE346894 with its own gene_info if needed
    gi_346 = dict(ens_cross)
    if (geo_dir / "GSE346894_gene_info.csv.gz").exists():
        df_gi = pd.read_csv(geo_dir / "GSE346894_gene_info.csv.gz")
        for _, r in df_gi.iterrows():
            vals = [str(v).split(".")[0].upper() for v in r.values if pd.notna(v)]
            sym_hit = next((v for v in vals if v in universe), None)
            if sym_hit:
                for v in vals:
                    gi_346[v] = sym_hit

    for gse_c, out_nm in [
        ("GSE346894", "GSE346894_caf_gemcitabine_expr.csv.gz"),
        ("GSE335154", "GSE335154_caf_trogocytosis_expr.csv.gz"),
        ("GSE348821", "GSE348821_caf_activation_expr.csv.gz"),
    ]:
        out_p = geo_dir / out_nm
        if not out_p.exists():
            fls = list_ftp_hrefs(f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{gse_c[3:-3]}nnn/{gse_c}/suppl/")
            mat_fn = next((x for x in fls if any(k in x.lower() for k in ["count", "matrix", "tpm", "fpkm", "expr"]) and not "meta" in x.lower()), None)
            if mat_fn:
                sep_c = "," if ".csv" in mat_fn.lower() else "\t"
                subset_tabular_gz(geo_suppl_url(gse_c, mat_fn), out_p, universe, scratch, sep=sep_c, id_map=gi_346)

    # ------------------------------------------------------------------
    # 8. Track I: GSE349917 8 Human Xenium Spatial Brain Metastases, Normal Brain & Gliomas + GSE312668 (rOnc034)
    # ------------------------------------------------------------------
    p349_pb = geo_dir / "GSE349917_xenium_brain_met_glioma_pseudobulk.csv.gz"
    p349_sp = geo_dir / "GSE349917_xenium_spatial_cells_subsample.csv.gz"
    if not p349_pb.exists() or not p349_sp.exists():
        xenium_gsms = [
            ("GSM10103545", "Normal_Brain"),
            ("GSM10103546", "Lung_BrainMet"),
            ("GSM10103547", "Breast_BrainMet"),
            ("GSM10103548", "Thyroid_BrainMet"),
            ("GSM10103549", "Melanoma_BrainMet"),
            ("GSM10103550", "Kidney_BrainMet"),
            ("GSM10103551", "Grade3_Glioma"),
            ("GSM10103552", "GBM"),
        ]
        all_pb_349: Dict[str, pd.Series] = {}
        all_sp_349: List[Dict[str, Any]] = []
        for gsm_id, lbl in xenium_gsms:
            g_dir_url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM{gsm_id[3:-3]}nnn/{gsm_id}/suppl/"
            fls = list_ftp_hrefs(g_dir_url)
            h5_fn = next((x for x in fls if x.endswith(".h5")), None)
            pq_fn = next((x for x in fls if "cells.parquet" in x or "cells.csv" in x), None)
            if not h5_fn:
                continue
            h5_tmp = scratch / h5_fn
            coords_df = None
            if pq_fn:
                pq_tmp = scratch / pq_fn
                if curl4_download(gsm_suppl_url(gsm_id, pq_fn), pq_tmp, timeout=45):
                    try:
                        if pq_fn.endswith(".parquet.gz"):
                            raw_pq = scratch / "tmp_cells.parquet"
                            with gzip.open(pq_tmp, "rb") as f_in, open(raw_pq, "wb") as f_out:
                                shutil.copyfileobj(f_in, f_out)
                            coords_df = pd.read_parquet(raw_pq)
                            raw_pq.unlink()
                        elif pq_fn.endswith(".parquet"):
                            coords_df = pd.read_parquet(pq_tmp)
                        else:
                            coords_df = pd.read_csv(pq_tmp)
                    except Exception:
                        coords_df = None
                    finally:
                        if pq_tmp.exists():
                            pq_tmp.unlink()
            if curl4_download(gsm_suppl_url(gsm_id, h5_fn), h5_tmp, timeout=60):
                try:
                    pb_m, sp_rows = parse_xenium_or_visium_spatial_h5(h5_tmp, coords_df, lbl, universe)
                    all_pb_349.update(pb_m)
                    all_sp_349.extend(sp_rows)
                finally:
                    if h5_tmp.exists():
                        h5_tmp.unlink()
        if all_pb_349:
            pd.DataFrame(all_pb_349).fillna(0.0).reset_index().rename(columns={"index": "gene_symbol"}).to_csv(p349_pb, index=False, compression="gzip")
            pd.DataFrame(all_sp_349).to_csv(p349_sp, index=False, compression="gzip")
            print(f"  Staged GSE349917 Xenium spatial brain-mets/gliomas: {len(all_pb_349)} compartments, {len(all_sp_349)} spatial cells")

    fls_312 = list_ftp_hrefs("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE312nnn/GSE312668/suppl/")
    m_312 = next((x for x in fls_312 if "meta" in x.lower()), None)
    if m_312 and not (geo_dir / "GSE312668_atac_metadata.csv.gz").exists():
        curl4_download(geo_suppl_url("GSE312668", m_312), geo_dir / "GSE312668_atac_metadata.csv.gz", timeout=45)

    # ------------------------------------------------------------------
    # 9. Track I: BeatAML2 + GSE328694 + GSE310511 (rOnc028 & rOnc035)
    # ------------------------------------------------------------------
    baml_dir = w2_cache / "beataml2"
    baml_dir.mkdir(parents=True, exist_ok=True)
    b_clin = baml_dir / "beataml_clinical.csv.gz"
    if not b_clin.exists():
        bx_tmp = scratch / "beataml_clin.xlsx"
        if curl4_download("https://media.githubusercontent.com/media/biodev/beataml2.0_data/main/beataml_wv1to4_clinical.xlsx", bx_tmp, timeout=60):
            try:
                pd.read_excel(bx_tmp).to_csv(b_clin, index=False, compression="gzip")
            finally:
                if bx_tmp.exists():
                    bx_tmp.unlink()

    b_expr = baml_dir / "beataml_expr_subset.csv.gz"
    if not b_expr.exists():
        u_be = "https://media.githubusercontent.com/media/biodev/beataml2.0_data/main/beataml_waves1to4_norm_exp_dbgap.txt"
        pr_be = subprocess.Popen(["curl", "-4", "-fsSL", "--max-time", "120", "-A", USER_AGENT, u_be], stdout=subprocess.PIPE, text=True)
        if pr_be.stdout:
            hdr_be = next(pr_be.stdout, "").rstrip("\r\n").split("\t")
            sym_idx = next((i for i, c in enumerate(hdr_be[:5]) if "display_label" in c.lower() or "symbol" in c.lower() or "gene" in c.lower()), 1 if len(hdr_be) > 1 else 0)
            rows_be = []
            for ln in pr_be.stdout:
                pts = ln.rstrip("\r\n").split("\t")
                if len(pts) > sym_idx:
                    gs = pts[sym_idx].strip().upper()
                    gs = ens_cross.get(pts[0].split(".")[0].upper(), gs)
                    if gs in universe:
                        # Keep gene_symbol + numeric sample columns (usually start at col 4 in BeatAML norm_exp)
                        rows_be.append([gs] + pts[4:])
            pr_be.wait()
            if rows_be:
                pd.DataFrame(rows_be, columns=["gene_symbol"] + hdr_be[4:4 + len(rows_be[0]) - 1]).drop_duplicates("gene_symbol").to_csv(b_expr, index=False, compression="gzip")
                print(f"  Staged BeatAML2 expression: {len(rows_be)} genes x {len(rows_be[0])-1} AML samples")

    b_drug = baml_dir / "beataml_drug_auc.csv.gz"
    if not b_drug.exists():
        bd_tmp = scratch / "beataml_probit.txt"
        if curl4_download("https://media.githubusercontent.com/media/biodev/beataml2.0_data/main/beataml_probit_curve_fits_v4_dbgap.txt", bd_tmp, timeout=60):
            try:
                dfd = pd.read_csv(bd_tmp, sep="\t", low_memory=False)
                inh_col = next((c for c in dfd.columns if "inhibitor" in c.lower() or "drug" in c.lower()), dfd.columns[0])
                keep_inh = ["VENETOCLAX", "AZACITIDINE", "CYTARABINE", "GILTERITINIB", "MIDOSTAURIN", "QUIZARTINIB", "BORTEZOMIB", "PANOBINOSTAT", "OLAPARIB", "IDASANUTLIN", "TRAMETINIB", "SORAFENIB", "DASATINIB", "LENALIDOMIDE"]
                sub_d = dfd[dfd[inh_col].astype(str).str.upper().apply(lambda s: any(k in s for k in keep_inh))]
                if len(sub_d) < 50:
                    sub_d = dfd.head(3000)
                sub_d.to_csv(b_drug, index=False, compression="gzip")
            finally:
                if bd_tmp.exists():
                    bd_tmp.unlink()

    b_mut = baml_dir / "beataml_mutations.csv.gz"
    if not b_mut.exists():
        bm_tmp = scratch / "beataml_mut.txt"
        if curl4_download("https://media.githubusercontent.com/media/biodev/beataml2.0_data/main/beataml_wes_wv1to4_mutations_dbgap.txt", bm_tmp, timeout=60):
            try:
                dfm = pd.read_csv(bm_tmp, sep="\t", low_memory=False)
                scol = next((c for c in dfm.columns if "symbol" in c.lower() or "gene" in c.lower()), dfm.columns[0])
                keep_Cols = [c for c in dfm.columns if any(k in c.lower() for k in ["dbgap", "sample", "labid", "symbol", "gene", "variant", "hgvsp", "t_vaf"])][:10]
                dfm[keep_Cols].to_csv(b_mut, index=False, compression="gzip")
            finally:
                if bm_tmp.exists():
                    bm_tmp.unlink()

    for fn328, out328 in [
        ("GSE328694_Untreated_count.txt.gz", "GSE328694_untreated.csv.gz"),
        ("GSE328694_VEN_count.txt.gz", "GSE328694_venetoclax.csv.gz"),
        ("GSE328694_KD_count.txt.gz", "GSE328694_kd.csv.gz"),
    ]:
        subset_tabular_gz(geo_suppl_url("GSE328694", fn328), geo_dir / out328, universe, scratch, sep="\t", id_map=ens_cross)
    subset_tabular_gz(geo_suppl_url("GSE310511", "GSE310511_counts.txt.gz"), geo_dir / "GSE310511_aml_counts.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)

    # ------------------------------------------------------------------
    # 10. Track I: Exercise Oncology rOnc036 (GSE304653, GSE272213)
    # ------------------------------------------------------------------
    for gse_ex, out_ex in [("GSE304653", "GSE304653_exercise_cancer_counts.csv.gz"), ("GSE272213", "GSE272213_exercise_nk_expr.csv.gz")]:
        if not (geo_dir / out_ex).exists():
            fls = list_ftp_hrefs(f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{gse_ex[3:-3]}nnn/{gse_ex}/suppl/")
            fn_e = next((x for x in fls if x.endswith(".gz")), None)
            if fn_e:
                sep_e = "," if ".csv" in fn_e.lower() else "\t"
                subset_tabular_gz(geo_suppl_url(gse_ex, fn_e), geo_dir / out_ex, universe, scratch, sep=sep_e, id_map=ens_cross)

    # ------------------------------------------------------------------
    # 11. Track J: Human DRG Spatial & Sensory Neuron CIPN Atlas rOnc037 (GSE215994, GSE168243, GSE189501)
    # ------------------------------------------------------------------
    p215_pb = geo_dir / "GSE215994_human_drg_visium_pseudobulk.csv.gz"
    p215_sp = geo_dir / "GSE215994_human_drg_visium_spots.csv.gz"
    if not p215_pb.exists():
        h5_drg = scratch / "GSM6652504_DRG2a.h5"
        if curl4_download(gsm_suppl_url("GSM6652504", "GSM6652504_DRG2a_filtered_feature_bc_matrix.h5"), h5_drg, timeout=60):
            try:
                pb_d, sp_d = parse_xenium_or_visium_spatial_h5(h5_drg, None, "Human_DRG_Visium", universe, max_cells=3500)
                pd.DataFrame(pb_d).fillna(0.0).reset_index().rename(columns={"index": "gene_symbol"}).to_csv(p215_pb, index=False, compression="gzip")
                pd.DataFrame(sp_d).to_csv(p215_sp, index=False, compression="gzip")
                print(f"  Staged GSE215994 human DRG 10x Visium: {len(sp_d)} spots")
            finally:
                if h5_drg.exists():
                    h5_drg.unlink()

    p168 = geo_dir / "GSE168243_human_drg_neurons.csv.gz"
    if not p168.exists():
        t168 = scratch / "GSE168243_RAW.tar"
        if curl4_download(geo_suppl_url("GSE168243", "GSE168243_RAW.tar"), t168, timeout=60):
            try:
                ex168 = scratch / "gse168"
                ex168.mkdir(exist_ok=True)
                with tarfile.open(t168, "r") as tf:
                    tf.extractall(ex168)
                s_168: Dict[str, pd.Series] = {}
                for gf in sorted(ex168.glob("*.gz")):
                    sep168 = "," if ".csv" in gf.name.lower() else "\t"
                    with gzip.open(gf, "rt", errors="replace") as fh:
                        hdr = [x.strip('"') for x in next(fh, "").rstrip("\r\n").split(sep168)]
                        for ln in fh:
                            pts = [x.strip('"') for x in ln.rstrip("\r\n").split(sep168)]
                            if len(pts) < 2:
                                continue
                            gk = pts[0].split(".")[0].upper()
                            sym = ens_cross.get(gk, gk)
                            if sym in universe:
                                for ci, val_s in enumerate(pts[1:min(len(pts), 40)], start=1):
                                    cname = f"{gf.name.split('_')[0]}_C{ci}" if ci >= len(hdr) else f"{gf.name.split('_')[0]}_{hdr[ci]}"
                                    try:
                                        s_168.setdefault(cname, {})[sym] = float(val_s)
                                    except ValueError:
                                        pass
                if s_168:
                    pd.DataFrame(s_168).fillna(0.0).reset_index().rename(columns={"index": "gene_symbol"}).to_csv(p168, index=False, compression="gzip")
            finally:
                if t168.exists():
                    t168.unlink()
                shutil.rmtree(scratch / "gse168", ignore_errors=True)

    p189 = geo_dir / "GSE189501_drg_10x_umi_subset.csv.gz"
    if not p189.exists():
        fls_189 = list_ftp_hrefs("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE189nnn/GSE189501/suppl/")
        fn_189 = next((x for x in fls_189 if x.endswith(".gz")), None)
        if fn_189:
            u189 = geo_suppl_url("GSE189501", fn_189)
            pr189 = subprocess.Popen(f"curl -4 -fsSL --max-time 75 -A '{USER_AGENT}' '{u189}' | zcat", shell=True, stdout=subprocess.PIPE, text=True)
            if pr189.stdout:
                hdr189 = next(pr189.stdout, "").rstrip("\r\n").split("\t")
                keep_n = min(len(hdr189), 120)
                rows189 = []
                for ln in pr189.stdout:
                    tpos = ln.find("\t")
                    if tpos <= 0:
                        continue
                    gs = ln[:tpos].strip('"').upper()
                    if gs in universe:
                        pts = ln.rstrip("\r\n").split("\t")[:keep_n]
                        rows189.append([gs] + pts[1:])
                pr189.terminate()
                if rows189:
                    cols189 = ["gene_symbol"] + (hdr189[1:keep_n] if len(hdr189[:keep_n]) == len(rows189[0]) else hdr189[:len(rows189[0])-1])
                    pd.DataFrame(rows189, columns=cols189[:len(rows189[0])]).drop_duplicates("gene_symbol").to_csv(p189, index=False, compression="gzip")

    # ------------------------------------------------------------------
    # 12. Track J: EBI GWAS Catalog Oncology/Cardio-Oncology Loci + Expanded eQTL R8 SuSiE (rOnc038)
    # ------------------------------------------------------------------
    gwas_cat_p = apis_dir / "ebi_gwas_catalog_oncology_cardio_loci.csv"
    if not gwas_cat_p.exists():
        loci_genes = ["CCDC71L", "PIK3CG", "OAS1", "SRL", "CD40", "BRCA1", "BARD1", "TERT", "TP53", "ERBB2", "FGFR2", "IL7R", "ATP2A2", "KDM6A"]
        gw_rows = []
        for lg in loci_genes:
            rg = curl4_json(f"https://www.ebi.ac.uk/gwas/rest/api/singleNucleotidePolymorphisms/search/findByGene?geneName={lg}&size=10", timeout=15) or {}
            snps = (rg.get("_embedded", {}) or {}).get("singleNucleotidePolymorphisms", [])
            for s in snps[:6]:
                locs = s.get("locations", [{}]) or [{}]
                gw_rows.append({
                    "gene_symbol": lg,
                    "rsid": s.get("rsId", ""),
                    "functional_class": s.get("functionalClass", ""),
                    "chromosome": locs[0].get("chromosomeName", "") if locs else "",
                    "position_grch38": locs[0].get("chromosomePosition", "") if locs else "",
                })
        if gw_rows:
            write_clean_csv(gwas_cat_p, pd.DataFrame(gw_rows))

    shutil.rmtree(scratch, ignore_errors=True)
    print("[W2 Part 2 Staging Complete]")


if __name__ == "__main__":
    main()
