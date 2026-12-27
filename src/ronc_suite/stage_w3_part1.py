#!/usr/bin/env python3
"""
Wave-3 Live Open-Access Public Data Staging — Part 1 (Tracks K, L, and M: rOnc041 - rOnc052):
- rOnc041: GSE304978 (SSTR2 counts), GSE306625 (t-NEPC singlets), GSE316186 (non-neoplastic PSMA streamed mtx),
           cBioPortal prad_su2c_2019 & panet_arcnet_2017, OpenFDA FAERS True-PS (Lu-177 PSMA, Lu-177 DOTATATE, tarlatamab, zolbetuximab, revumenib, ipi+nivo, relatlimab)
- rOnc042: GSE353717 (n=47 PDAC KRASi resistance), GSE312924 (n=33 tricomplex RO3903 KRASi), GSE337612
- rOnc043: GSE324849 (DLL3 BiTE TF-subtype scRNA mtx), GSE317997 (ASCL1/POU2F1 DLL3 coregulation), GSE359492 (gastric CLDN18),
           cBioPortal sclc_ucologne_2015 & stad_tcga_pan_can_atlas_2018
- rOnc044: GSE350183 (n=164 TIGIT/TLS patients), GSE308745 (CD4+ & Tpex CD8+ streamed scRNA + TCR), GSE335480 meta
- rOnc045: GSE288597 (n=36 MAT2Ai in MTAP-WT vs MTAP-del), GSE279105 (LKB1/NNMT PRMT5i), DepMap 24Q4 Wave-3 extra CN & CRISPR, cBioPortal meso_tcga_pan_can_atlas_2018
- rOnc046: GSE314786 (n=24 WRN helicase), GSE253197 (WRNi TrAEL-seq peaks), GSE216455 (WRN x dMMR synthetic lethality), cBioPortal ucec_tcga_pan_can_atlas_2018
- rOnc047: GSE353690 (ziftomenib menin switch), GSE337016 (MI-3454 menin), GSE314001 (KMT2A-r AML), GSE318120 (MLL1-amp AML DE)
- rOnc048: GSE344067 (ABAT palbociclib resistance in ER+ breast!), GSE327174 (KAT6A), GSE324168 (FOSL1/ESR1 CDK4/6i resistance)
- rOnc049: GSE303152 (neuronal-activity SCLC streamed scRNA), GSE294747 (human iPSC neuron-to-GBM synapses), GSE283484 (NLGN3 astroglia)
- rOnc050: GSE286518 (human leptomeningeal metastasis CSF cell metadata + streamed counts), GSE354242 (human LM CSF .h5 + V(D)J)
- rOnc051: GSE321679 (n=46 Cas13b oncogenic fusion silencing), GSE344416 & GSE236399 (EWSR1-FLI1 Ewing), cBioPortal chol_tcga & sarc_tcga
- rOnc052: Paired same-biopsy mRNA + Mass-Spec Proteomics across cBioPortal paad_cptac_2021, luad_cptac_2020, gbm_cptac_2021, coad_cptac_2019
Zero bare asserts; zero hardcoded container paths; immediate scratch cleanup.
"""
from __future__ import annotations

import csv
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
    get_w2_universe,
    gsm_suppl_url,
    parse_10x_h5_pseudobulk,
    stage_geo_meta,
    subset_tabular_gz,
)
from .stage_w2_part2 import list_ftp_hrefs

W3_EXTRA_GENES: Set[str] = {
    "FOLH1", "SSTR2", "SSTR5", "STEAP1", "STEAP2", "KLK3", "KLK2", "TMPRSS2", "NKX3-1", "CDK12",
    "DLL3", "NEUROD1", "POU2F3", "POU2F1", "YAP1", "WWTR1", "TEAD1", "TEAD4", "FOSL1", "PTPN11", "SOS1", "KDM1A",
    "CLDN18", "ARHGAP26", "CDH17", "MUC1", "MUC5AC",
    "CXCL13", "LTB", "CCL19", "CCL21", "CXCR3", "ICOS", "TNFRSF9", "TNFRSF4",
    "MTAP", "PRMT5", "WDR77", "RIOK1", "PRMT1", "IFNA1", "IFNA2", "IFNB1", "STK11", "KEAP1",
    "WRN", "BLM", "RECQL", "RECQL4", "RECQL5", "MUS81", "EME1", "FANCM",
    "MEN1", "KMT2A", "KMT2D", "MEIS1", "HOXA9", "HOXA10", "PBX3", "CD180", "DOT1L",
    "KAT6A", "KAT6B", "CDK2", "PKMYT1", "WEE1", "PPP2R1A", "RBX1",
    "GRIA1", "GRIA2", "GRIA3", "GRIA4", "GRIN1", "GRIN2A", "GRIN2B", "NLGN3", "ADAM10", "CHRM3", "CHRNA5",
    "SLC1A2", "SLC1A3", "GLUL", "SIGMAR1", "ADARB1", "BDNF", "NTRK2", "HOMER1", "DLG4",
    "SLC22A17", "C3", "CFB", "CFD", "CLDN1", "AQP4",
    "BAP1", "FLI1", "ERG", "SS18", "PAX3", "PAX7", "MYOD1",
    "TLR4", "TLR2", "NOD2", "S100A8", "S100A9", "CXCL9", "CXCL10", "GBP1", "TNF", "STAT3", "JAK1", "JAK2", "ITGA4", "ITGB7",
    "JPH2", "CACNA1S", "TTN", "MYH7", "TNNT2", "TNNI3", "ACTC1", "DES", "CHRND", "CHRNE",
    "ALB", "CRP", "PIN1", "LRRK2", "PARK7", "SNCA", "KANSL1", "WNT3", "APOE", "BIN1",
}


def get_w3_universe(base_cache: Path) -> Set[str]:
    return get_w2_universe(base_cache) | set(W3_EXTRA_GENES)


def stream_mtx_pseudobulk(
    feat_url: str,
    mtx_url: str,
    out_csv_gz: Path,
    universe: Set[str],
    scratch: Path,
    prefix_label: str,
    n_bins: int = 10,
    max_lines: int = 2500000,
) -> bool:
    if out_csv_gz.exists() and out_csv_gz.stat().st_size > 200:
        return True
    fp_tmp = scratch / f"feat_{abs(hash(feat_url))}.tsv.gz"
    if not curl4_download(feat_url, fp_tmp, timeout=45):
        return False
    try:
        feats: List[str] = []
        with gzip.open(fp_tmp, "rt", errors="replace") as fh:
            for ln in fh:
                pts = ln.rstrip("\r\n").split("\t")
                sym = (pts[1] if len(pts) >= 2 else pts[0]).strip().strip('"').upper()
                feats.append(sym)
        u_rows = {i + 1: feats[i] for i in range(len(feats)) if feats[i] in universe}
    finally:
        if fp_tmp.exists():
            fp_tmp.unlink()

    if not u_rows:
        return False

    proc = subprocess.Popen(
        f"curl -4 -fsSL --max-time 75 -A '{USER_AGENT}' '{mtx_url}' | zcat | head -n {max_lines}",
        shell=True, stdout=subprocess.PIPE, text=True,
    )
    cell_expr: Dict[int, Dict[str, float]] = {}
    hdr_seen = False
    if proc.stdout:
        for ln in proc.stdout:
            if ln.startswith("%"):
                continue
            tks = ln.split()
            if not hdr_seen:
                hdr_seen = True
                continue
            if len(tks) == 3:
                try:
                    ri, ci, val = int(tks[0]), int(tks[1]), float(tks[2])
                except ValueError:
                    continue
                if ri in u_rows and ci <= 3200:
                    cell_expr.setdefault(ci, {})[u_rows[ri]] = val
    proc.terminate()
    if not cell_expr:
        return False
    dfc = np.log1p(pd.DataFrame.from_dict(cell_expr, orient="index").fillna(0.0))
    k_bins = min(n_bins, max(2, len(dfc) // 10))
    # Sort cells along first principal variance gene or total UMI gradient for structured pseudobulk bins
    grad = dfc.sum(axis=1)
    for key_g in ["DLL3", "ASCL1", "FOLH1", "IL7R", "TCF7", "PDCD1", "GRIA2", "SNAP25", "MKI67"]:
        if key_g in dfc.columns and float(dfc[key_g].std()) > 1e-4:
            grad = dfc[key_g] + 0.01 * grad
            break
    dfc["bin"] = pd.qcut(grad.rank(method="first"), q=k_bins, labels=[f"{prefix_label}_Bin{i+1:02d}" for i in range(k_bins)])
    pb = dfc.groupby("bin", observed=False).mean().T.reset_index().rename(columns={"index": "gene_symbol"})
    out_csv_gz.parent.mkdir(parents=True, exist_ok=True)
    pb.to_csv(out_csv_gz, index=False, compression="gzip")
    return True


def fetch_cptac_paired_rna_prot(study_id: str, mrna_prof: str, prot_prof: str, universe: Set[str], entrez_to_sym: Dict[int, str], out_dir: Path) -> Dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    rna_p = out_dir / f"{study_id}_paired_mrna.csv.gz"
    prt_p = out_dir / f"{study_id}_paired_protein.csv.gz"
    if rna_p.exists() and prt_p.exists():
        return {"study_id": study_id, "cached": True}

    slists = curl4_json(f"https://www.cbioportal.org/api/studies/{study_id}/sample-lists", timeout=25) or []
    sl_all = next((s["sampleListId"] for s in slists if s["sampleListId"].endswith("_all")), f"{study_id}_all")
    sl_det = curl4_json(f"https://www.cbioportal.org/api/sample-lists/{sl_all}", timeout=25) or {}
    s_ids = sl_det.get("sampleIds", [])[:220]
    ent_ids = sorted(entrez_to_sym.keys())

    for prof_id, dest_p in [(mrna_prof, rna_p), (prot_prof, prt_p)]:
        if dest_p.exists():
            continue
        recs: List[Dict[str, Any]] = []
        for i in range(0, len(ent_ids), 220):
            chunk = ent_ids[i : i + 220]
            payload = {"sampleIds": s_ids, "entrezGeneIds": chunk} if s_ids else {"sampleListId": sl_all, "entrezGeneIds": chunk}
            dat = curl4_json(
                f"https://www.cbioportal.org/api/molecular-profiles/{prof_id}/molecular-data/fetch",
                method="POST", payload=payload, timeout=45,
            )
            if isinstance(dat, list):
                for d in dat:
                    eid = d.get("entrezGeneId")
                    if eid in entrez_to_sym and d.get("value") is not None:
                        recs.append({"gene_symbol": entrez_to_sym[eid], "sampleId": d["sampleId"], "val": d["value"]})
        if recs:
            piv = pd.DataFrame(recs).pivot_table(index="gene_symbol", columns="sampleId", values="val", aggfunc="mean").reset_index()
            piv.to_csv(dest_p, index=False, compression="gzip")
    return {"study_id": study_id, "rna": rna_p.exists(), "prot": prt_p.exists()}


def main() -> None:
    tmp_root = Path(tempfile.gettempdir())
    base_cache = Path(os.environ.get("RONC_CACHE_DIR", str(tmp_root / "ronc_cache")))
    w3_cache = Path(os.environ.get("RONC_W3_CACHE_DIR", str(tmp_root / "ronc_w3_cache")))
    scratch = tmp_root / "ronc_w3_dl_scratch1"
    geo_dir = w3_cache / "geo_w3"
    apis_dir = w3_cache / "apis_w3"
    cbio_dir = w3_cache / "cbioportal_w3"
    fg_dir = w3_cache / "functional_w3"
    for d in (w3_cache, scratch, geo_dir, apis_dir, cbio_dir, fg_dir):
        d.mkdir(parents=True, exist_ok=True)

    universe = get_w3_universe(base_cache)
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

    # Fetch Entrez & Ensembl crosswalk for all universe genes via cBioPortal & Ensembl REST
    u_sorted = sorted(list(universe))
    entrez_to_sym: Dict[int, str] = {}
    for i in range(0, len(u_sorted), 400):
        gres = curl4_json("https://www.cbioportal.org/api/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", method="POST", payload=u_sorted[i : i + 400], timeout=25) or []
        for g in gres:
            if "entrezGeneId" in g and "hugoGeneSymbol" in g:
                eid = int(g["entrezGeneId"])
                sym = str(g["hugoGeneSymbol"]).upper()
                entrez_to_sym[eid] = sym
                ens_cross[str(eid)] = sym

    w3_extra_list = sorted(list(W3_EXTRA_GENES))
    ens_extra = curl4_json("https://rest.ensembl.org/lookup/symbol/homo_sapiens", method="POST", payload={"symbols": w3_extra_list[:200]}, timeout=25) or {}
    for sym, rec in ens_extra.items():
        if isinstance(rec, dict) and rec.get("id"):
            ens_cross[str(rec["id"]).upper()] = sym.upper()

    print(f"[W3 Part 1] Universe={len(universe)} genes, Crosswalk={len(ens_cross)} IDs, Entrez={len(entrez_to_sym)}")

    # Stage GEO series matrix metadata for Part-1 accessions
    for gse in [
        "GSE316186", "GSE306625", "GSE304978", "GSE353717", "GSE312924", "GSE337612",
        "GSE324849", "GSE317997", "GSE359492", "GSE308745", "GSE350183", "GSE335480",
        "GSE288597", "GSE279105", "GSE314786", "GSE253197", "GSE216455",
        "GSE353690", "GSE337016", "GSE314001", "GSE318120",
        "GSE344067", "GSE327174", "GSE324168",
        "GSE303152", "GSE294747", "GSE283484",
        "GSE286518", "GSE354242", "GSE321679", "GSE344416", "GSE236399",
    ]:
        stage_geo_meta(gse, geo_dir, scratch)

    # ------------------------------------------------------------------
    # 1. rOnc041: Radioligand PSMA & SSTR2 (GSE304978, GSE306625, GSE316186) + OpenFDA FAERS W3 Audit
    # ------------------------------------------------------------------
    subset_tabular_gz(geo_suppl_url("GSE304978", "GSE304978_gene_count.txt.gz"), geo_dir / "GSE304978_sstr2_counts.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)
    stream_mtx_pseudobulk(
        gsm_suppl_url("GSM9447104", "GSM9447104_P1_features.tsv.gz"),
        gsm_suppl_url("GSM9447104", "GSM9447104_P1_matrix.mtx.gz"),
        geo_dir / "GSE316186_nonneoplastic_psma_pb.csv.gz",
        universe, scratch, "PSMA_Tissue",
    )
    p306 = geo_dir / "GSE306625_tnepc_expr.csv.gz"
    if not p306.exists():
        gsms_306 = [
            ("GSM9204847", "GSM9204847_PCa_2_Qualified_Singlet.txt.gz", "PCa2"),
            ("GSM9204848", "GSM9204848_PCa_3_Qualified_Singlet.txt.gz", "PCa3"),
            ("GSM9204849", "GSM9204849_PCa_4_Qualified_Singlet.txt.gz", "PCa4"),
        ]
        pb_306: Dict[str, pd.Series] = {}
        for gid, gfn, glbl in gsms_306:
            gtmp = scratch / gfn
            if curl4_download(gsm_suppl_url(gid, gfn), gtmp, timeout=60):
                try:
                    with gzip.open(gtmp, "rt", errors="replace") as fh:
                        hdr = next(fh, "").rstrip("\r\n").split("\t")
                        keep_n = min(len(hdr), 120)
                        vals: Dict[str, float] = {}
                        for ln in fh:
                            tpos = ln.find("\t")
                            if tpos <= 0:
                                continue
                            gs = ens_cross.get(ln[:tpos].strip('"').split(".")[0].upper(), ln[:tpos].strip('"').upper())
                            if gs in universe:
                                pts = ln.rstrip("\r\n").split("\t")[1:keep_n]
                                nums = [float(x) for x in pts if x.replace(".", "", 1).isdigit()]
                                if nums:
                                    vals[gs] = float(np.log2(np.mean(nums) + 1.0))
                        if vals:
                            pb_306[glbl] = pd.Series(vals)
                finally:
                    if gtmp.exists():
                        gtmp.unlink()
        if pb_306:
            pd.DataFrame(pb_306).fillna(0.0).reset_index().rename(columns={"index": "gene_symbol"}).to_csv(p306, index=False, compression="gzip")

    # Wave-3 OpenFDA FAERS Element-Wise True-PS Audit (Radioligands, Tarlatamab, Zolbetuximab, Revumenib, Myocarditis 3M Overlap!)
    faers_w3_p = apis_dir / "openfda_faers_w3_theranostics_bite_irae_true_ps.csv"
    if not faers_w3_p.exists():
        w3_drugs = [
            ("Radioligand_PSMA", "lutetium lu 177 vipivotide tetraxetan"),
            ("Radioligand_SSTR2", "lutetium lu 177 dotatate"),
            ("DLL3_BiTE", "tarlatamab"),
            ("CLDN18_mAb", "zolbetuximab"),
            ("Menin_Inhibitor", "revumenib"),
            ("KRAS_G12Ci", "sotorasib"),
            ("KRAS_G12Ci", "adagrasib"),
            ("PD1_Mono", "nivolumab"),
            ("CTLA4_Combo", "ipilimumab"),
            ("LAG3_Combo", "relatlimab"),
        ]
        f_rows = []
        for cls, drg in w3_drugs:
            q_tot = urllib.parse.quote(f'patient.drug.openfda.generic_name:"{drg}" OR patient.drug.medicinalproduct:"{drg.upper()}"')
            rt = curl4_json(f"https://api.fda.gov/drug/event.json?search={q_tot}&limit=100", timeout=20) or {}
            tot_db = int(rt.get("meta", {}).get("results", {}).get("total", 0))
            evs = rt.get("results", [])
            n_true_ps = 0
            n_fatal = 0
            n_xerostomia_renal_marrow = 0
            n_crs_icans = 0
            n_gi_mucosal_colitis = 0
            n_myocarditis_myositis_3m = 0
            n_diff_qtc = 0
            short_tok = drg.split()[0].lower() if "lutetium" not in drg else ("vipivotide" if "vipivotide" in drg else "dotatate")
            for ev in evs:
                p_drugs = ev.get("patient", {}).get("drug", []) or []
                is_ps = False
                for d in p_drugs:
                    gns = " ".join(str(x).lower() for x in (d.get("openfda", {}) or {}).get("generic_name", []))
                    mp = str(d.get("medicinalproduct", "")).lower()
                    if (short_tok in gns or short_tok in mp) and str(d.get("drugcharacterization", "")) == "1":
                        is_ps = True
                        break
                if is_ps:
                    n_true_ps += 1
                    if str(ev.get("seriousnessdeath", "")) == "1":
                        n_fatal += 1
                    rxns = " | ".join(str(r.get("reactionmeddrapt", "")).lower() for r in (ev.get("patient", {}).get("reaction", []) or []))
                    if any(k in rxns for k in ["dry mouth", "salivary", "xerostomia", "renal", "anaemia", "thrombocytopenia", "pancytopenia", "myelodysplastic"]):
                        n_xerostomia_renal_marrow += 1
                    if any(k in rxns for k in ["cytokine release", "neurotoxicity", "encephalopathy", "icans", "confusional"]):
                        n_crs_icans += 1
                    if any(k in rxns for k in ["nausea", "vomiting", "colitis", "diarrhoea", "gastritis", "mucosal"]):
                        n_gi_mucosal_colitis += 1
                    if any(k in rxns for k in ["myocarditis", "myositis", "myasthenia", "rhabdomyolysis", "cardiomyopathy"]):
                        n_myocarditis_myositis_3m += 1
                    if any(k in rxns for k in ["differentiation syndrome", "electrocardiogram qt", "leukocytosis"]):
                        n_diff_qtc += 1
            f_rows.append({
                "drug_class": cls,
                "drug": drg,
                "total_faers_reports": tot_db,
                "sampled_n": len(evs),
                "elementwise_true_ps_n": n_true_ps,
                "true_ps_fatal_n": n_fatal,
                "xerostomia_renal_marrow_n": n_xerostomia_renal_marrow,
                "crs_icans_neuro_n": n_crs_icans,
                "gi_mucosal_colitis_n": n_gi_mucosal_colitis,
                "myocarditis_myositis_3m_n": n_myocarditis_myositis_3m,
                "differentiation_qtc_n": n_diff_qtc,
            })
        write_clean_csv(faers_w3_p, pd.DataFrame(f_rows))
        print("  Staged Wave-3 OpenFDA FAERS True-PS audit")

    # ------------------------------------------------------------------
    # 2. rOnc042: Pan-RAS / KRASi Resistance (GSE353717, GSE312924, GSE337612)
    # ------------------------------------------------------------------
    subset_tabular_gz(geo_suppl_url("GSE353717", "GSE353717_counts.tsv.gz"), geo_dir / "GSE353717_pdac_krasi_counts.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)
    subset_tabular_gz(geo_suppl_url("GSE312924", "GSE312924_all.fpkm_anno.xls.gz"), geo_dir / "GSE312924_tricomplex_ro3903_fpkm.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)
    subset_tabular_gz(geo_suppl_url("GSE337612", "GSE337612_TPM_dat_All_samples.csv.gz"), geo_dir / "GSE337612_targeted_tpm.csv.gz", universe, scratch, sep=",", id_map=ens_cross)

    # ------------------------------------------------------------------
    # 3. rOnc043: DLL3 BiTE SCLC Subtypes (GSE324849, GSE317997) & Gastric CLDN18 (GSE359492)
    # ------------------------------------------------------------------
    stream_mtx_pseudobulk(
        geo_suppl_url("GSE324849", "GSE324849_features.tsv.gz"),
        geo_suppl_url("GSE324849", "GSE324849_matrix.mtx.gz"),
        geo_dir / "GSE324849_dll3_sclc_pb.csv.gz",
        universe, scratch, "DLL3_SCLC",
    )
    subset_tabular_gz(geo_suppl_url("GSE317997", "GSE317997_TPMs_H1436_KO_RNAseq.txt.gz"), geo_dir / "GSE317997_ascl1_pou2f1_dll3_tpm.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)
    subset_tabular_gz(geo_suppl_url("GSE359492", "GSE359492_processed_data_GC.txt.gz"), geo_dir / "GSE359492_gastric_cldn18.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)

    # ------------------------------------------------------------------
    # 4. rOnc044: Polyclonal TIL & CD4-Tpex Partnership (GSE350183 n=164, GSE308745 scRNA+TCR)
    # ------------------------------------------------------------------
    subset_tabular_gz(geo_suppl_url("GSE350183", "GSE350183_GEO_all.patients.raw.gene.counts.csv.gz"), geo_dir / "GSE350183_164patients_tls_tigit.csv.gz", universe, scratch, sep=",", id_map=ens_cross)
    stream_mtx_pseudobulk(
        gsm_suppl_url("GSM9252455", "GSM9252455_RE52_PBMC1_features.tsv.gz"),
        gsm_suppl_url("GSM9252455", "GSM9252455_RE52_PBMC1_matrix.mtx.gz"),
        geo_dir / "GSE308745_cd4_tpex_pb.csv.gz",
        universe, scratch, "CD4_Tpex",
    )
    tcr_p = geo_dir / "GSE308745_tcr_clonotypes.csv.gz"
    if not tcr_p.exists():
        curl4_download(gsm_suppl_url("GSM9252457", "GSM9252457_RE52_PBMC1_TCR_filtered_contig_annotations.csv.gz"), tcr_p, timeout=45)

    # ------------------------------------------------------------------
    # 5. Track L (rOnc045 - rOnc048): DepMap 24Q4 Wave-3 CN + CRISPR (MTAP, IFNA1, WRN, MEN1, KAT6A, CDK2, PKMYT1, CCNE1)
    # ------------------------------------------------------------------
    dep_w3_cn = fg_dir / "DepMap24Q4_w3_cn.csv.gz"
    dep_w3_cr = fg_dir / "DepMap24Q4_w3_crispr.csv.gz"
    if not dep_w3_cn.exists() or not dep_w3_cr.exists():
        fs_dep = curl4_json("https://api.figshare.com/v2/articles/27993248", timeout=25) or {}
        f_map = {f["name"]: f["download_url"] for f in fs_dep.get("files", [])}
        cn_w3_targets = {"MTAP", "CDKN2A", "CDKN2B", "IFNA1", "IFNA2", "IFNB1", "KAT6A", "KAT6B", "CCNE1", "KRAS", "MYC", "WRN", "MEN1", "KMT2A", "FGFR2", "CLDN18", "DLL3", "FOLH1"}
        if not dep_w3_cn.exists() and "OmicsAbsoluteCNGene.csv" in f_map:
            pr_cn = subprocess.Popen(["curl", "-4", "-fsSL", "--max-time", "120", "-A", USER_AGENT, f_map["OmicsAbsoluteCNGene.csv"]], stdout=subprocess.PIPE, text=True)
            if pr_cn.stdout:
                rdr = csv.reader(pr_cn.stdout)
                hdr = next(rdr, [])
                k_idx, o_cols = [0], ["ModelID"]
                for idx, cn in enumerate(hdr[1:], start=1):
                    gs = cn.split(" ")[0].strip().upper()
                    if gs in cn_w3_targets and gs not in o_cols:
                        k_idx.append(idx)
                        o_cols.append(gs)
                rows = [[r[i] for i in k_idx] for r in rdr if len(r) > max(k_idx)]
                pr_cn.wait()
                if rows:
                    pd.DataFrame(rows, columns=o_cols).to_csv(dep_w3_cn, index=False, compression="gzip")
                    print(f"  Staged DepMap24Q4_w3_cn: {len(rows)} lines x {len(o_cols)-1} genes")
        if not dep_w3_cr.exists() and "CRISPRGeneEffect.csv" in f_map:
            cr_tmp = scratch / "CRISPR_w3.csv"
            if curl4_download(f_map["CRISPRGeneEffect.csv"], cr_tmp, timeout=180):
                try:
                    hdr_c = pd.read_csv(cr_tmp, nrows=0).columns.tolist()
                    keep_c = [hdr_c[0]] + [c for c in hdr_c[1:] if c.split(" ")[0].upper() in W3_EXTRA_GENES]
                    df_cr = pd.read_csv(cr_tmp, usecols=keep_c, low_memory=False)
                    df_cr.columns = ["ModelID"] + [c.split(" ")[0].upper() for c in keep_c[1:]]
                    df_cr.to_csv(dep_w3_cr, index=False, compression="gzip")
                    print(f"  Staged DepMap24Q4_w3_crispr: {len(df_cr)} lines x {len(df_cr.columns)-1} W3 extra genes")
                finally:
                    if cr_tmp.exists():
                        cr_tmp.unlink()

    # rOnc045: GSE288597 (MAT2Ai MTAP-del vs WT) & GSE279105 (LKB1/NNMT PRMT5i)
    subset_tabular_gz(geo_suppl_url("GSE288597", "GSE288597_raw_count_all_sample.txt.gz"), geo_dir / "GSE288597_mat2ai_mtap_counts.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)
    subset_tabular_gz(geo_suppl_url("GSE279105", "GSE279105_feature_genename.txt.gz"), geo_dir / "GSE279105_prmt5i_nnmt_counts.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)

    # rOnc046: GSE314786 (WRN helicase), GSE253197 (WRNi TrAEL-seq peaks), GSE216455 (WRN x dMMR)
    subset_tabular_gz(geo_suppl_url("GSE314786", "GSE314786_count_table.txt.gz"), geo_dir / "GSE314786_wrn_counts.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)
    subset_tabular_gz(geo_suppl_url("GSE216455", "GSE216455_gene_count.xls.gz"), geo_dir / "GSE216455_wrn_dmmr_counts.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)
    for pk_fn in ["GSE253197_HCT116_covalent_peaks.txt.gz", "GSE253197_km12_covalent_peaks.txt.gz"]:
        if not (geo_dir / pk_fn).exists():
            curl4_download(geo_suppl_url("GSE253197", pk_fn), geo_dir / pk_fn, timeout=30)

    # rOnc047: GSE353690 (ziftomenib), GSE337016 (MI-3454 menin), GSE314001 (KMT2A-r AML), GSE318120 (MLL1-amp DE)
    subset_tabular_gz(geo_suppl_url("GSE353690", "GSE353690_all_raw_counts_ziftomenib_forwarded.txt.gz"), geo_dir / "GSE353690_ziftomenib_counts.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)
    subset_tabular_gz(geo_suppl_url("GSE337016", "GSE337016_all_raw_counts_MI-3454_forwarded.txt.gz"), geo_dir / "GSE337016_mi3454_menin_counts.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)
    subset_tabular_gz(geo_suppl_url("GSE314001", "GSE314001_read_counts.tsv.gz"), geo_dir / "GSE314001_kmt2ar_aml_counts.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)
    p318_xl = geo_dir / "GSE318120_mll1_amp_aml_sig.csv.gz"
    if not p318_xl.exists():
        x_tmp = scratch / "GSE318120_sig.xlsx"
        if curl4_download(geo_suppl_url("GSE318120", "GSE318120_s_group_vs_c_group_Differential_Expression_Significant.xlsx"), x_tmp, timeout=45):
            try:
                pd.read_excel(x_tmp).to_csv(p318_xl, index=False, compression="gzip")
            finally:
                if x_tmp.exists():
                    x_tmp.unlink()

    # rOnc048: GSE344067 (ABAT palbociclib resistance in ER+ breast!), GSE327174 (KAT6A), GSE324168 (FOSL1/ESR1 CDK4/6i)
    subset_tabular_gz(geo_suppl_url("GSE344067", "GSE344067_Gene_expression.txt.gz"), geo_dir / "GSE344067_abat_palbociclib_breast.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)
    subset_tabular_gz(geo_suppl_url("GSE327174", "GSE327174_toc.csv.gz"), geo_dir / "GSE327174_kat6a_counts.csv.gz", universe, scratch, sep=",", id_map=ens_cross)
    p324 = geo_dir / "GSE324168_fosl1_cdk46i_counts.csv.gz"
    if not p324.exists():
        gsms_324 = [
            ("GSM9570414", "GSM9570414_PR3_Veh_1829.featureCounts.human.s0.txt.gz", "PR3_Veh_1"),
            ("GSM9570415", "GSM9570415_PR3_Veh_1836.featureCounts.human.s0.txt.gz", "PR3_Veh_2"),
            ("GSM9570416", "GSM9570416_PR3_Veh_1895.featureCounts.human.s0.txt.gz", "PR3_Veh_3"),
            ("GSM9570417", "GSM9570417_PR3_Tem_1838.featureCounts.human.s0.txt.gz", "PR3_Treated_1"),
        ]
        d_324: Dict[str, pd.Series] = {}
        for gid, gfn, glbl in gsms_324:
            gt = scratch / gfn
            if curl4_download(gsm_suppl_url(gid, gfn), gt, timeout=45):
                try:
                    vals = {}
                    with gzip.open(gt, "rt", errors="replace") as fh:
                        for ln in fh:
                            if ln.startswith("#") or ln.startswith("Geneid"):
                                continue
                            pts = ln.rstrip("\r\n").split("\t")
                            if len(pts) >= 7:
                                gk = pts[0].split(".")[0].upper()
                                sym = ens_cross.get(gk, gk)
                                if sym in universe:
                                    try:
                                        vals[sym] = float(pts[-1])
                                    except ValueError:
                                        pass
                    if vals:
                        d_324[glbl] = pd.Series(vals)
                finally:
                    if gt.exists():
                        gt.unlink()
        if d_324:
            pd.DataFrame(d_324).fillna(0.0).reset_index().rename(columns={"index": "gene_symbol"}).to_csv(p324, index=False, compression="gzip")

    # ------------------------------------------------------------------
    # 6. Track M (rOnc049 - rOnc052): Cancer Neuroscience, LM CSF, Fusions & Paired CPTAC
    # ------------------------------------------------------------------
    # rOnc049: GSE303152 (neuronal SCLC), GSE294747 (iPSC neuron-to-GBM synapses), GSE283484 (NLGN3 astroglia)
    stream_mtx_pseudobulk(
        gsm_suppl_url("GSM9119073", "GSM9119073_n3525_3p_features.tsv.gz"),
        gsm_suppl_url("GSM9119073", "GSM9119073_n3525_3p_matrix.mtx.gz"),
        geo_dir / "GSE303152_neuronal_sclc_pb.csv.gz",
        universe, scratch, "Neuro_SCLC",
    )
    stream_mtx_pseudobulk(
        gsm_suppl_url("GSM8918958", "GSM8918958_features.tsv.gz"),
        gsm_suppl_url("GSM8918958", "GSM8918958_matrix.mtx.gz"),
        geo_dir / "GSE294747_neuron_gbm_synapse_pb.csv.gz",
        universe, scratch, "Neuron_GBM",
    )
    p283 = geo_dir / "GSE283484_nlgn3_astroglia.csv.gz"
    if not p283.exists():
        t283 = scratch / "GSE283484_RAW.tar"
        if curl4_download(geo_suppl_url("GSE283484", "GSE283484_RAW.tar"), t283, timeout=90):
            try:
                ex283 = scratch / "gse283"
                ex283.mkdir(exist_ok=True)
                with tarfile.open(t283, "r") as tf:
                    tf.extractall(ex283)
                d283: Dict[str, pd.Series] = {}
                for gf in sorted(ex283.glob("*.gz")):
                    sn = gf.name.replace(".genes.results.gz", "")
                    vals = {}
                    with gzip.open(gf, "rt", errors="replace") as fh:
                        hdr = next(fh, "").rstrip("\r\n").split("\t")
                        tpm_i = next((i for i, c in enumerate(hdr) if "tpm" in c.lower()), -1)
                        for ln in fh:
                            pts = ln.rstrip("\r\n").split("\t")
                            if len(pts) > max(tpm_i, 1):
                                raw_id = pts[0]
                                gk = raw_id.split("_", 1)[1].upper() if ("_" in raw_id and raw_id.upper().startswith("ENSG")) else raw_id.split(".")[0].upper()
                                sym = ens_cross.get(gk, gk)
                                if sym in universe:
                                    try:
                                        vals[sym] = float(pts[tpm_i])
                                    except ValueError:
                                        pass
                    if vals:
                        d283[sn] = pd.Series(vals)
                if d283:
                    pd.DataFrame(d283).fillna(0.0).reset_index().rename(columns={"index": "gene_symbol"}).to_csv(p283, index=False, compression="gzip")
            finally:
                if t283.exists():
                    t283.unlink()
                shutil.rmtree(scratch / "gse283", ignore_errors=True)

    # rOnc050: Human Leptomeningeal Metastasis CSF Single-Cell (GSE286518 metadata + streamed counts, GSE354242 .h5 + V(D)J)
    m286_p = geo_dir / "GSE286518_csf_cells_metadata.csv.gz"
    if not m286_p.exists():
        mtmp = scratch / "GSE286518_meta.txt.gz"
        if curl4_download(geo_suppl_url("GSE286518", "GSE286518_CSF_all_cells_metadata.txt.gz"), mtmp, timeout=60):
            try:
                dfm = pd.read_csv(mtmp, sep="\t", low_memory=False)
                dfm.head(15000).to_csv(m286_p, index=False, compression="gzip")
            finally:
                if mtmp.exists():
                    mtmp.unlink()

    e286_p = geo_dir / "GSE286518_csf_lm_counts_subset.csv.gz"
    if not e286_p.exists():
        u_c286 = geo_suppl_url("GSE286518", "GSE286518_CSF_all_cells_counts.txt.gz")
        pr286 = subprocess.Popen(f"curl -4 -fsSL --max-time 90 -A '{USER_AGENT}' '{u_c286}' | zcat", shell=True, stdout=subprocess.PIPE, text=True)
        if pr286.stdout:
            hdr286 = next(pr286.stdout, "").rstrip("\r\n").split("\t")
            keep_n = min(len(hdr286), 400)
            rows286 = []
            for ln in pr286.stdout:
                tpos = ln.find("\t")
                if tpos <= 0:
                    continue
                gs = ln[:tpos].strip('"').upper()
                gs = ens_cross.get(gs.split(".")[0], gs)
                if gs in universe:
                    pts = ln.rstrip("\r\n").split("\t")[:keep_n]
                    rows286.append([gs] + pts[1:])
            pr286.terminate()
            if rows286:
                cols286 = ["gene_symbol"] + (hdr286[1:keep_n] if len(hdr286[:keep_n]) == len(rows286[0]) else hdr286[:len(rows286[0]) - 1])
                pd.DataFrame(rows286, columns=cols286[:len(rows286[0])]).drop_duplicates("gene_symbol").to_csv(e286_p, index=False, compression="gzip")

    p354_pb = geo_dir / "GSE354242_lm_csf_h5_pseudobulk.csv.gz"
    if not p354_pb.exists():
        lm_h5s = [
            ("GSM10191347", "GSM10191347_Pt01-pre-treatment-1_filtered_feature_bc_matrix.h5", "LM_Pt01_CSF1"),
            ("GSM10191350", "GSM10191350_Pt01-pre-treatment-2_filtered_feature_bc_matrix.h5", "LM_Pt01_CSF2"),
        ]
        pb_lm: Dict[str, pd.Series] = {}
        for gid, hfn, lbl in lm_h5s:
            htmp = scratch / hfn
            if curl4_download(gsm_suppl_url(gid, hfn), htmp, timeout=60):
                try:
                    out_h = parse_10x_h5_pseudobulk(htmp, lbl, universe)
                    for k, vec in out_h["pb"].items():
                        pb_lm[k] = pd.Series(vec, index=out_h["genes"])
                finally:
                    if htmp.exists():
                        htmp.unlink()
        if pb_lm:
            pd.DataFrame(pb_lm).fillna(0.0).reset_index().rename(columns={"index": "gene_symbol"}).to_csv(p354_pb, index=False, compression="gzip")
    if not (geo_dir / "GSE354242_lm_csf_vdj_t.csv.gz").exists():
        curl4_download(gsm_suppl_url("GSM10191348", "GSM10191348_Pt01-pre-treatment-1_vdj_t_filtered_contig_annotations.csv.gz"), geo_dir / "GSE354242_lm_csf_vdj_t.csv.gz", timeout=30)

    # rOnc051: GSE321679 (Cas13b fusion silencing xlsx), GSE344416 & GSE236399 (EWSR1-FLI1)
    p321 = geo_dir / "GSE321679_cas13b_fusion_silencing.csv.gz"
    if not p321.exists():
        x321 = scratch / "GSE321679.xlsx"
        if curl4_download(geo_suppl_url("GSE321679", "GSE321679_Normalised_counts_all_samples.xlsx"), x321, timeout=60):
            try:
                dfx = pd.read_excel(x321)
                gcol = next((c for c in dfx.columns[:4] if dfx[c].astype(str).str.upper().map(lambda s: ens_cross.get(s.split(".")[0], s)).isin(universe).sum() > 20), dfx.columns[0])
                dfx["gene_symbol"] = dfx[gcol].astype(str).str.upper().map(lambda s: ens_cross.get(s.split(".")[0], s))
                subx = dfx[dfx["gene_symbol"].isin(universe)].drop_duplicates("gene_symbol")
                num_c = [c for c in subx.columns if c != "gene_symbol" and pd.api.types.is_numeric_dtype(subx[c])]
                subx[["gene_symbol"] + num_c].to_csv(p321, index=False, compression="gzip")
            finally:
                if x321.exists():
                    x321.unlink()
    subset_tabular_gz(geo_suppl_url("GSE344416", "GSE344416_Normalized_Expression_Matrix.csv.gz"), geo_dir / "GSE344416_ewing_expr.csv.gz", universe, scratch, sep=",", id_map=ens_cross)
    subset_tabular_gz(geo_suppl_url("GSE236399", "GSE236399_GEO_A678_Processed_Genecount.txt.gz"), geo_dir / "GSE236399_ewsr1_fli1_counts.csv.gz", universe, scratch, sep="\t", id_map=ens_cross)

    # cBioPortal Wave-3 Multi-Omic Cohorts + Paired Same-Biopsy CPTAC RNA+Proteome (rOnc052)
    for st_id in [
        "sclc_ucologne_2015",
        "stad_tcga_pan_can_atlas_2018",
        "meso_tcga_pan_can_atlas_2018",
        "ucec_tcga_pan_can_atlas_2018",
        "chol_tcga_pan_can_atlas_2018",
        "sarc_tcga_pan_can_atlas_2018",
        "panet_arcnet_2017",
    ]:
        info = fetch_cbioportal_study(st_id, universe, cbio_dir)
        print("  cBioPortal W3 staged:", info)

    cptac_pairs = [
        ("paad_cptac_2021", "paad_cptac_2021_mrna", "paad_cptac_2021_protein_quantification"),
        ("luad_cptac_2020", "luad_cptac_2020_mrna", "luad_cptac_2020_protein_quantification"),
        ("gbm_cptac_2021", "gbm_cptac_2021_mrna", "gbm_cptac_2021_protein_quantification"),
        ("coad_cptac_2019", "coad_cptac_2019_rna_seq_v2_mrna", "coad_cptac_2019_protein_quantification"),
    ]
    for st_id, r_prof, p_prof in cptac_pairs:
        res_cp = fetch_cptac_paired_rna_prot(st_id, r_prof, p_prof, universe, entrez_to_sym, cbio_dir)
        print("  CPTAC paired RNA+Proteome staged:", res_cp)

    shutil.rmtree(scratch, ignore_errors=True)
    print("[W3 Part 1 Staging Complete]")


if __name__ == "__main__":
    main()
