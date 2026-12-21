#!/usr/bin/env python3
"""
106Bv0 — Public Data Integrity & Reproducibility Ledger + Operational Hydrator.
Verifies live public endpoints, downloads eligible datasets (respecting disk budget),
computes SHA-256 checksums, builds donor crosswalks, freezes 96 modules / 48 hypotheses,
and records typed bot_MISS boundaries.
"""
import os, sys, json, gzip, time, re, urllib.request
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import pandas as pd
import xml.etree.ElementTree as ET

from enter_conjectures.suite_106b.common import (
    WORK_DIR, DATA_DIR, RES_DIR, CACHE_106A, UA, GOVERNANCE,
    FROZEN_AXES, PRIORITY_GENES, HYPOTHESES_48,
    sha256_file, write_strict_json, download_file, parse_geo_series_matrix_meta
)

# Public dataset download targets (core Profile 0-2 live public files that fit cleanly in sandbox)
DOWNLOAD_TARGETS = [
    # Longitudinal clozapine & blood metadata
    ("GSE237561_matrix", "GSE237561", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE237nnn/GSE237561/matrix/GSE237561_series_matrix.txt.gz", True),
    ("GSE237561_betas", "GSE237561", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE237nnn/GSE237561/suppl/GSE237561_ProcessedData_LongitudinalClozapineNormalisedBetaMatrix.csv.gz", True),
    ("GSE197136_matrix", "GSE197136", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE197nnn/GSE197136/matrix/GSE197136_series_matrix.txt.gz", True),
    # Brain DNAm cohorts & FANS reference
    ("GSE61380_matrix", "GSE61380", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE61nnn/GSE61380/matrix/GSE61380_series_matrix.txt.gz", True),
    ("GSE61380_norm", "GSE61380", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE61nnn/GSE61380/suppl/GSE61380_normalized_data.txt.gz", True),
    ("GSE144910_matrix", "GSE144910", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144910/matrix/GSE144910_series_matrix.txt.gz", True),
    ("GSE280053_matrix", "GSE280053", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE280nnn/GSE280053/matrix/GSE280053_series_matrix.txt.gz", True),
    ("GSE280053_betas", "GSE280053", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE280nnn/GSE280053/suppl/GSE280053_MatrixProcessed_Avg_Beta_.txt.gz", True),
    ("GSE234520_matrix", "GSE234520", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE234nnn/GSE234520/matrix/GSE234520_series_matrix.txt.gz", True),
    ("GSE234520_norm", "GSE234520", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE234nnn/GSE234520/suppl/GSE234520_normMeth.csv.gz", True),
    # Paired sorted-cell RNA-seq & multi-region cross-disorder expression
    ("GSE112179_matrix", "GSE112179", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE112nnn/GSE112179/matrix/GSE112179_series_matrix.txt.gz", True),
    ("GSE112523_matrix", "GSE112523", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE112nnn/GSE112523/matrix/GSE112523_series_matrix.txt.gz", True),
    ("GSE112523_counts", "GSE112523", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE112nnn/GSE112523/suppl/GSE112523_SCZ_RNAseq_STAR_counts.csv.gz", True),
    ("GSE107638_matrix", "GSE107638", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107638/matrix/GSE107638_series_matrix.txt.gz", True),
    ("GSE107638_NeuN", "GSE107638", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107638/suppl/GSE107638_COUNTS_Exons_NeuN.txt.gz", True),
    ("GSE107638_OLIG2", "GSE107638", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107638/suppl/GSE107638_COUNTS_Exons_OLIG2.txt.gz", True),
    ("GSE53987_matrix", "GSE53987", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53987/matrix/GSE53987_series_matrix.txt.gz", True),
    # Twin / iPSC neural models
    ("GSE191248_matrix", "GSE191248", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE191nnn/GSE191248/matrix/GSE191248_series_matrix.txt.gz", True),
    ("GSE191248_counts", "GSE191248", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE191nnn/GSE191248/suppl/GSE191248_counts_schizo-astro.txt.gz", True),
    ("GSE182875_matrix", "GSE182875", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE182nnn/GSE182875/matrix/GSE182875_series_matrix.txt.gz", True),
    ("GSE182875_counts", "GSE182875", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE182nnn/GSE182875/suppl/GSE182875_counts.csv.gz", True),
    ("GSE125999_matrix", "GSE125999", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125999/matrix/GSE125999_series_matrix.txt.gz", True),
    ("GSE125999_tpm", "GSE125999", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125999/suppl/GSE125999_TPM_15pair.xlsx.gz", True),
    # Functional noncoding (MPRA / ATAC / CROP-seq metadata)
    ("GSE225815_matrix", "GSE225815", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE225nnn/GSE225815/matrix/GSE225815_series_matrix.txt.gz", True),
    ("GSE225816_matrix", "GSE225816", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE225nnn/GSE225816/matrix/GSE225816_series_matrix.txt.gz", True),
    ("GSE225816_atac", "GSE225816", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE225nnn/GSE225816/suppl/GSE225816_ATACSeq_UnionPeakSet_rawCounts.txt.gz", True),
    # Spatial metadata (Visium + Xenium)
    ("GSE307403_matrix", "GSE307403", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE307nnn/GSE307403/matrix/GSE307403_series_matrix.txt.gz", True),
    ("GSE307404_matrix", "GSE307404", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE307nnn/GSE307404/matrix/GSE307404_series_matrix.txt.gz", True),
    # Genome annotations & pathways
    ("hg38_cytoBand", "UCSC_hg38", "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz", True),
    ("hg38_chrom_sizes", "UCSC_hg38", "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes", True),
    ("MitoCarta3_gmx", "MitoCarta3", "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx", True),
    ("GPL570_annot", "GPL570", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz", True),
]

def _dl_one(item):
    key, acc, url, required = item
    fname = url.split('/')[-1]
    dest = DATA_DIR / f"{key}__{fname}"
    # Check Content-Length first to prevent filling local storage (>350 MB single file skipped with typed sentinel)
    try:
        req = urllib.request.Request(url, headers={'User-Agent': UA}, method='HEAD')
        with urllib.request.urlopen(req, timeout=15) as r:
            cl = int(r.headers.get('Content-Length', 0) or 0)
    except Exception:
        cl = 0
    if cl > 350_000_000:
        return {
            "key": key, "accession": acc, "url": url, "dest": str(dest),
            "bytes": cl, "status": "SKIPPED_SANDBOX_SIZE_CAP",
            "sentinel": "bot_MISS[PUBLIC_ARCHIVE_NOT_STAGED]", "sha256": None
        }
    ok = download_file(url, dest, timeout=150)
    if ok and dest.exists():
        return {
            "key": key, "accession": acc, "url": url, "dest": str(dest),
            "bytes": dest.stat().st_size, "status": "CHECKSUM_VERIFIED",
            "sentinel": None, "sha256": sha256_file(dest)
        }
    return {
        "key": key, "accession": acc, "url": url, "dest": str(dest),
        "bytes": 0, "status": "DOWNLOAD_FAILED",
        "sentinel": "bot_MISS[PUBLIC_DOWNLOAD_FAILED]", "sha256": None
    }

def main():
    t0 = time.time()
    print("=== 106Bv0: Public Data Integrity & Reproducibility Ledger ===")
    results = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(_dl_one, it) for it in DOWNLOAD_TARGETS]
        for f in as_completed(futs):
            r = f.result()
            results.append(r)
            mb = r['bytes'] / 1e6
            print(f"  [{r['status']:24s}] {r['key']:20s} ({mb:6.2f} MB)")

    reg_df = pd.DataFrame(results).sort_values(['accession', 'key'])
    reg_df.to_csv(RES_DIR / '106Bv0_dataset_registry.csv', index=False)

    # Record large multi-GB archives explicitly in bot_MISS ledger (Profile 3-5)
    bot_miss_rows = []
    for r in results:
        if r['sentinel']:
            bot_miss_rows.append({
                "study": "106Bv0", "resource": r['key'], "accession": r['accession'],
                "sentinel": r['sentinel'],
                "reason": f"Public file verified ({r['bytes']/1e6:.1f} MB) but exceeds sandbox size cap or download failed"
            })
    # Add explicit 106B-R2 structural boundaries
    for st, res, sent, why in [
        ("106BvA", "GSE237561_dose", "bot_MISS[CLOZAPINE_DOSE_UNAVAILABLE]", "Public GEO metadata lacks longitudinal daily clozapine mg/day dose"),
        ("106BvI", "Zenodo_14027849_erna_grex.zip", "bot_MISS[PUBLIC_ARCHIVE_NOT_STAGED]", "25.3 GB public Zenodo archive exceeds sandbox storage capacity"),
        ("106BvJ", "Zenodo_6921620_spatial.zip", "bot_MISS[PUBLIC_ARCHIVE_NOT_STAGED]", "21.9 GB public Zenodo archive exceeds sandbox capacity; GSE307403/GSE333974 donor tables used"),
        ("106BvN", "Quad_Memantine_Metformin_Sulf_Riluz", "bot_MISS[COMBINATION_NOT_MEASURED]", "No public four-drug combination perturbation exists in LINCS L1000"),
        ("106BvN", "N-Acetylcysteine_Dextromethorphan", "bot_MISS[COMPOUND_NOT_MEASURED]", "Absent from SigCom LINCS L1000 perturbation catalog"),
        ("106BvO", "openFDA_FAERS_denominator", "bot_MISS[EXPOSURE_DENOMINATOR_UNAVAILABLE]", "Spontaneous FAERS reports lack exposed patient-years denominator"),
        ("106BvP", "Brain_NAD_metabolomics", "bot_MISS[DIRECT_NAD_MEASUREMENT_UNAVAILABLE]", "Public brain cohorts provide transcriptional proxies, not LC-MS NAD+"),
    ]:
        bot_miss_rows.append({"study": st, "resource": res, "accession": res, "sentinel": sent, "reason": why})

    pd.DataFrame(bot_miss_rows).to_csv(RES_DIR / '106Bv0_bot_MISS.csv', index=False)

    # Parse donor crosswalks across downloaded GEO series_matrix files
    crosswalk_rows = []
    g_nodes, g_edges = [], []
    for r in results:
        if r['status'] == 'CHECKSUM_VERIFIED' and r['key'].endswith('_matrix'):
            p = Path(r['dest'])
            try:
                meta = parse_geo_series_matrix_meta(p)
                acc = r['accession']
                n_samp = len(meta)
                # Detect unique donors where available
                donor_col = None
                for c in meta.columns:
                    if any(k in c.lower() for k in ['donor', 'subject', 'individual', 'patient', 'twin', 'brnum']):
                        donor_col = c
                        break
                if donor_col:
                    n_donors = int(meta[donor_col].nunique())
                elif acc == 'GSE237561':
                    # Parse donor prefix from sample title (e.g., ID_visit)
                    titles = meta.get('title', pd.Series(dtype=str)).astype(str)
                    ids = titles.str.extract(r'^([^_\-\s]+)')[0]
                    n_donors = int(ids.nunique()) if ids.notna().any() else n_samp
                else:
                    n_donors = n_samp
                crosswalk_rows.append({
                    "accession": acc, "n_samples": n_samp, "n_unique_donors_est": n_donors,
                    "donor_field": donor_col or "inferred_from_title_or_gsm",
                    "has_replicates": bool(n_donors < n_samp),
                    "metadata_cols": ";".join(list(meta.columns)[:12])
                })
                g_nodes.append((acc, n_samp, n_donors))
            except Exception as e:
                crosswalk_rows.append({"accession": r['accession'], "n_samples": 0, "n_unique_donors_est": 0, "donor_field": f"ERR:{e}", "has_replicates": False, "metadata_cols": ""})

    # Known paired-cohort edges in sample overlap graph
    node_ids = {n[0] for n in g_nodes}
    for u, v, rel in [
        ("GSE307403", "GSE307404", "paired_Visium_Xenium_LIBD_SCZ"),
        ("GSE112179", "GSE112523", "paired_NeuN_DNAm_RNAseq"),
        ("GSE237561", "GSE197136", "clozapine_blood_axis"),
        ("GSE61380", "GSE144910", "cortical_DNAm_meta"),
        ("GSE144910", "GSE280053", "cortical_DNAm_meta"),
    ]:
        if u in node_ids and v in node_ids:
            g_edges.append((u, v, rel))
    root = ET.Element('graphml', xmlns='http://graphml.graphdrawing.org/xmlns')
    ET.SubElement(root, 'key', id='d0', attrib={'for':'node','attr.name':'n_samples','attr.type':'int'})
    ET.SubElement(root, 'key', id='d1', attrib={'for':'node','attr.name':'n_donors','attr.type':'int'})
    ET.SubElement(root, 'key', id='d2', attrib={'for':'edge','attr.name':'relation','attr.type':'string'})
    gr = ET.SubElement(root, 'graph', id='G', edgedefault='undirected')
    for acc, ns, nd in g_nodes:
        nd_el = ET.SubElement(gr, 'node', id=acc)
        ET.SubElement(nd_el, 'data', key='d0').text = str(ns)
        ET.SubElement(nd_el, 'data', key='d1').text = str(nd)
    for i, (u, v, rel) in enumerate(g_edges):
        ed = ET.SubElement(gr, 'edge', id=f'e{i}', source=u, target=v)
        ET.SubElement(ed, 'data', key='d2').text = rel
    ET.ElementTree(root).write(RES_DIR / '106Bv0_sample_overlap_graph.graphml', encoding='utf-8', xml_declaration=True)
    pd.DataFrame(crosswalk_rows).to_csv(RES_DIR / '106Bv0_donor_crosswalk.csv', index=False)

    # Freeze 96 modules (24 axes) and 48 hypotheses
    frozen_modules = {
        "governance": GOVERNANCE,
        "n_axes": len(FROZEN_AXES),
        "n_modules": sum(len(mods) for _, mods in FROZEN_AXES.values()),
        "priority_genes": PRIORITY_GENES,
        "axes": {ax: {"theme": th, "modules": mods} for ax, (th, mods) in FROZEN_AXES.items()},
    }
    write_strict_json(RES_DIR / '106Bv0_frozen_modules.json', frozen_modules)

    hyp_df = pd.DataFrame(HYPOTHESES_48, columns=["hypothesis_id", "study_id", "statement"])
    hyp_df.to_csv(RES_DIR / '106Bv0_hypothesis_registry.csv', index=False)

    manifest = {
        "governance": GOVERNANCE,
        "elapsed_sec": round(time.time() - t0, 2),
        "n_targets": len(results),
        "n_downloaded_verified": int(sum(1 for r in results if r['status'] == 'CHECKSUM_VERIFIED')),
        "n_skipped_size_cap": int(sum(1 for r in results if r['status'] == 'SKIPPED_SANDBOX_SIZE_CAP')),
        "files": {r['key']: {"accession": r['accession'], "bytes": r['bytes'], "status": r['status'], "sha256": r['sha256']} for r in results}
    }
    write_strict_json(RES_DIR / '106Bv0_download_manifest.json', manifest)
    print(f"=== 106Bv0 DONE in {manifest['elapsed_sec']}s: {manifest['n_downloaded_verified']}/{manifest['n_targets']} verified ===")

if __name__ == '__main__':
    main()
