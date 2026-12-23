#!/usr/bin/env python3
"""
Parallel public dataset acquisition for Programme 084E v1.0.0.
Fetches verified open-access GEO Series Matrices, supplementary files,
GPL annotations, METABRIC (cBioPortal DataHub), and CGR v2 backbone gene sets.
"""
from __future__ import annotations

import concurrent.futures
import gzip
import json
import re
import tarfile
import urllib.request
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

from enter_conjectures.suite_084e.core_084e import DATA_DIR, REF_DIR, USER_AGENT, download_url, write_json_strict


def list_ftp_dir(url: str) -> List[str]:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(req, timeout=30) as r:
            html = r.read().decode("utf-8", errors="replace")
        return sorted(set(re.findall(r'href="([^"/][^"]*)"', html)))
    except Exception as e:
        print(f"[WARN] list_ftp_dir failed {url}: {e}")
        return []


def geo_series_prefix(gse: str) -> str:
    return gse[:-3] + "nnn" if len(gse) > 3 else "GSEnnn"


def fetch_geo_matrix(tag: str, gse: str) -> Tuple[str, bool]:
    dest = DATA_DIR / f"{tag}_{gse}.txt.gz"
    if dest.exists() and dest.stat().st_size > 1000:
        return (tag, True)
    pref = geo_series_prefix(gse)
    base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{pref}/{gse}/matrix/"
    files = [f for f in list_ftp_dir(base) if f.endswith("_series_matrix.txt.gz")]
    if not files:
        return (tag, False)
    if len(files) == 1:
        ok = download_url(base + files[0], dest, timeout=120)
        return (tag, ok)
    ok_all = True
    for f in files:
        sub_dest = DATA_DIR / f"{tag}_{f}"
        ok_all = download_url(base + f, sub_dest, timeout=120) and ok_all
    return (tag, ok_all)


def fetch_geo_suppl_matching(tag: str, gse: str, pattern: str, out_name: str) -> Tuple[str, bool]:
    dest = DATA_DIR / out_name
    if dest.exists() and dest.stat().st_size > 500:
        return (tag, True)
    pref = geo_series_prefix(gse)
    base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{pref}/{gse}/suppl/"
    files = list_ftp_dir(base)
    matches = [f for f in files if re.search(pattern, f, re.I)]
    if not matches:
        print(f"[WARN] No suppl match for {gse} ({pattern}) in {files}")
        return (tag, False)
    ok = download_url(base + matches[0], dest, timeout=180)
    return (tag, ok)


def fetch_gpl(gpl: str) -> Tuple[str, bool]:
    dest = DATA_DIR / f"{gpl}.soft.gz"
    if dest.exists() and dest.stat().st_size > 1000:
        return (gpl, True)
    pref = gpl[:-3] + "nnn" if len(gpl) > 3 else "GPLnnn"
    # Try annot.gz first (much smaller & cleaner), then soft.gz
    annot_url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{pref}/{gpl}/annot/{gpl}.annot.gz"
    if download_url(annot_url, DATA_DIR / f"{gpl}.annot.gz", timeout=120):
        return (gpl, True)
    soft_url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{pref}/{gpl}/soft/{gpl}_family.soft.gz"
    ok = download_url(soft_url, dest, timeout=180)
    return (gpl, ok)


def fetch_metabric() -> Tuple[str, bool]:
    npz_path = DATA_DIR / "metabric_mrna.npz"
    if npz_path.exists() and (DATA_DIR / "metabric/data_cna.txt").exists():
        return ("METABRIC", True)
    tar_path = DATA_DIR / "brca_metabric.tar.gz"
    url = "https://cbioportal-datahub.s3.amazonaws.com/brca_metabric.tar.gz"
    if not download_url(url, tar_path, timeout=240):
        return ("METABRIC", False)
    mdir = DATA_DIR / "metabric"
    mdir.mkdir(parents=True, exist_ok=True)
    needed = {
        "data_mrna_illumina_microarray.txt",
        "data_cna.txt",
        "data_clinical_patient.txt",
        "data_clinical_sample.txt",
    }
    with tarfile.open(tar_path, "r:gz") as tf:
        for m in tf.getmembers():
            bn = Path(m.name).name
            if bn in needed:
                f = tf.extractfile(m)
                if f is not None:
                    (mdir / bn).write_bytes(f.read())
    tar_path.unlink(missing_ok=True)
    # Build compact float32 npz
    mrna_p = mdir / "data_mrna_illumina_microarray.txt"
    df = pd.read_csv(mrna_p, sep="\t", low_memory=False)
    gene_col = df.columns[0]
    drop_cols = [c for c in ["Hugo_Symbol", "Entrez_Gene_Id"] if c in df.columns]
    genes = df[gene_col].astype(str).str.upper().values
    mat = df.drop(columns=drop_cols).apply(pd.to_numeric, errors="coerce")
    valid = ~pd.Index(genes).duplicated(keep="first")
    genes = genes[valid]
    mat = mat.loc[valid]
    np.savez_compressed(
        npz_path,
        X=mat.values.astype(np.float32),
        genes=genes,
        samples=mat.columns.values,
    )
    mrna_p.unlink(missing_ok=True)
    print(f"[OK] METABRIC compressed: {mat.shape}")
    return ("METABRIC", True)


def fetch_cgr_v2_sets() -> Tuple[str, bool]:
    out_p = REF_DIR / "cgr_v2_full_24sets.json"
    if out_p.exists() and out_p.stat().st_size > 2000:
        return ("CGR_v2", True)
    # Query KEGG pathways + EBI QuickGO / cgr-v2 backbone definitions
    kegg_map = {
        "CGR01_OXPHOS": "hsa00190",
        "CGR02_Glutathione_Redox": "hsa00480",
        "CGR03_Alanine_Aspartate_Glutamate": "hsa00250",
        "CGR04_Synaptic_Vesicle_Cycle": "hsa04721",
        "CGR05_Glutamatergic_Synapse": "hsa04724",
        "CGR06_GABAergic_Synapse": "hsa04727",
        "CGR07_Calcium_Signaling": "hsa04020",
        "CGR08_Proteasome_Proteostasis": "hsa03050",
        "CGR09_Autophagy": "hsa04140",
        "CGR10_Mitophagy": "hsa04137",
        "CGR11_Nicotinate_Nicotinamide": "hsa00760",
        "CGR12_Sphingolipid_Signaling": "hsa04071",
        "CGR13_Neurotrophin_Signaling": "hsa04722",
        "CGR14_Long_Term_Potentiation": "hsa04720",
        "CGR15_Circadian_Entrainment": "hsa04713",
        "CGR16_Cellular_Senescence": "hsa04218",
        "CGR17_Cell_Cycle": "hsa04110",
        "CGR18_DNA_Replication": "hsa03030",
        "CGR19_Homologous_Recombination": "hsa03440",
        "CGR20_Cytokine_Receptor": "hsa04060",
        "CGR21_Complement_Coagulation": "hsa04610",
        "CGR22_Phagosome_Microglia": "hsa04145",
        "CGR23_Protein_Processing_ER": "hsa04141",
        "CGR24_Estrogen_Signaling": "hsa04915",
    }
    sets: Dict[str, List[str]] = {}
    for name, pid in kegg_map.items():
        url = f"https://rest.kegg.jp/get/{pid}"
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        genes = []
        try:
            with urllib.request.urlopen(req, timeout=20) as r:
                in_gene = False
                for raw in r.read().decode("utf-8", errors="replace").splitlines():
                    if raw.startswith("GENE"):
                        in_gene = True
                        line = raw[12:].strip()
                    elif in_gene and raw.startswith(" "):
                        line = raw.strip()
                    elif in_gene:
                        break
                    else:
                        continue
                    m = re.match(r"^\d+\s+([A-Za-z0-9\-]+);", line)
                    if m:
                        genes.append(m.group(1).upper())
        except Exception as e:
            print(f"[WARN] KEGG {pid}: {e}")
        sets[name] = sorted(set(genes))
    # Also fetch live CGR v2 site anchors if reachable
    cgr_anchors: List[str] = []
    try:
        req = urllib.request.Request("https://cgr-v2.grok.me/", headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=20) as r:
            html = r.read().decode("utf-8", errors="replace")
        js_paths = re.findall(r'src="(/assets/[^"]+\.js)"', html)
        for jp in js_paths[:4]:
            req2 = urllib.request.Request("https://cgr-v2.grok.me" + jp, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req2, timeout=20) as r2:
                js = r2.read().decode("utf-8", errors="replace")
            cgr_anchors.extend(re.findall(r'"([A-Z][A-Z0-9]{1,8})"', js))
    except Exception:
        pass
    # Keep documented HGNC-like anchors intersecting KEGG or known neuroimmune/glutamate/ENTER
    all_kegg = {g for gl in sets.values() for g in gl}
    doc_anchors = sorted(
        (set(cgr_anchors) & all_kegg)
        | {"CD40", "TREM2", "CX3CR1", "AIF1", "TYROBP", "CSF1R", "GLS", "GLUL", "SLC1A2", "SLC1A3", "SLC38A3", "SLC25A3", "NAMPT", "SIRT5"}
    )
    payload = {
        "source": "KEGG REST API (rest.kegg.jp) + cgr-v2.grok.me",
        "n_sets": len(sets),
        "n_unique_genes": len(all_kegg),
        "n_anchors": len(doc_anchors),
        "gene_sets": sets,
        "anchors": doc_anchors,
    }
    write_json_strict(out_p, payload)
    print(f"[OK] CGR v2 backbone: {len(sets)} sets, {len(all_kegg)} unique genes, {len(doc_anchors)} anchors")
    return ("CGR_v2", True)


def main() -> None:
    matrix_jobs = [
        ("D01", "GSE43973"),
        ("D02", "GSE102088"),
        ("D03", "GSE37485"),
        ("D06", "GSE9574"),
        ("D07", "GSE72644"),
        ("D12", "GSE20181"),
        ("D13", "GSE59515"),
        ("D14", "GSE20194"),
        ("D16", "GSE125989"),
        ("D17", "GSE209998"),
        ("D18", "GSE52604"),
        ("D19", "GSE43837"),
        ("D24", "GSE25066"),
        ("D25", "GSE194040"),
        ("D27", "GSE93204"),
        ("D37", "GSE53987"),
        ("D38", "GSE80655"),
    ]
    suppl_jobs = [
        ("D15_expr", "GSE173661", r"\.xlsx$", "D15_GSE173661.xlsx"),
        ("D17_uqn", "GSE209998", r"UQN.*\.txt\.gz$", "D17_GSE209998_UQN.txt.gz"),
        ("D21_expr", "GSE322943", r"\.xlsx$|\.csv\.gz$|\.txt\.gz$", "D21_GSE322943.xlsx"),
        ("D22_fib", "GSE113957", r"fpkm|counts|expr", "D22_GSE113957_counts.txt.gz"),
        ("D25_expr", "GSE194040", r"ISPY2.*mRNA.*\.txt\.gz$", "D25_GSE194040_expr.txt.gz"),
        ("D26_rppa1", "GSE196093", r"RPPA.*1|RPPA_all|RPPA", "D26_GSE196093_RPPA1.csv.gz"),
        ("D38_expr", "GSE80655", r"counts|fpkm|expr|tpm|matrix", "D38_GSE80655_expr.txt.gz"),
    ]
    gpl_jobs = [
        "GPL96", "GPL570", "GPL571", "GPL6244", "GPL10558",
        "GPL6480", "GPL1352", "GPL17586", "GPL16686", "GPL13534",
    ]

    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        futs = []
        for tag, gse in matrix_jobs:
            futs.append(ex.submit(fetch_geo_matrix, tag, gse))
        for tag, gse, pat, outn in suppl_jobs:
            futs.append(ex.submit(fetch_geo_suppl_matching, tag, gse, pat, outn))
        for gpl in gpl_jobs:
            futs.append(ex.submit(fetch_gpl, gpl))
        futs.append(ex.submit(fetch_metabric))
        futs.append(ex.submit(fetch_cgr_v2_sets))
        for f in concurrent.futures.as_completed(futs):
            k, ok = f.result()
            results[k] = ok

    ok_cnt = sum(1 for v in results.values() if v)
    print(f"=== FETCH SUMMARY: {ok_cnt}/{len(results)} succeeded ===")
    for k, v in sorted(results.items()):
        if not v:
            print(f"  [MISS] {k}")


if __name__ == "__main__":
    main()
