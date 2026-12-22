"""Programme EC-2026 — Suite 110E-R2 Live Public Dataset Downloader."""
from __future__ import annotations

import pandas as pd

from enter_110e_common import CACHE_DIR, curl_fetch

PUBLIC_CORE_FILES = [
    # Track II: C9orf72 motor, cortical, sensory & maturation
    ("geo/GSE143743_bfx1299.genecounts.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE143nnn/GSE143743/suppl/GSE143743_bfx1299.genecounts.csv.gz"),
    ("geo/GSE143743_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE143nnn/GSE143743/matrix/GSE143743_series_matrix.txt.gz"),
    ("geo/GSE168831_fpkm_genename.xls.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE168nnn/GSE168831/suppl/GSE168831_fpkm_genename.xls.gz"),
    ("geo/GSE168831_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE168nnn/GSE168831/matrix/GSE168831_series_matrix.txt.gz"),
    ("geo/GSE262929_Counts_Data.tsv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262929/suppl/GSE262929_Counts_Data.tsv.gz"),
    ("geo/GSE262929_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262929/matrix/GSE262929_series_matrix.txt.gz"),
    ("geo/GSE268090_gene_tpm.tsv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268090/suppl/GSE268090_gene_tpm.tsv.gz"),
    ("geo/GSE268090_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268090/matrix/GSE268090_series_matrix.txt.gz"),
    ("geo/GSE201407_gene_fpkm.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE201nnn/GSE201407/suppl/GSE201407_gene_fpkm.txt.gz"),
    ("geo/GSE201407_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE201nnn/GSE201407/matrix/GSE201407_series_matrix.txt.gz"),
    ("geo/GSE299997_CountfileMND.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE299nnn/GSE299997/suppl/GSE299997_CountfileMND.txt.gz"),
    ("geo/GSE299997_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE299nnn/GSE299997/matrix/GSE299997_series_matrix.txt.gz"),
    ("geo/GSE303931_RAW.tar", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE303nnn/GSE303931/suppl/GSE303931_RAW.tar"),
    ("geo/GSE303931_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE303nnn/GSE303931/matrix/GSE303931_series_matrix.txt.gz"),
    # Track I, III, V, VI: Spatial, snRNA metadata, Subtypes, Iso-Seq, FTD, Junctions, 450K ref
    ("geo/GSE308462_260_samples_for_geo_gex_tpm.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE308nnn/GSE308462/suppl/GSE308462_260_samples_for_geo_gex_tpm.csv.gz"),
    ("geo/GSE308462_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE308nnn/GSE308462/matrix/GSE308462_series_matrix.txt.gz"),
    ("geo/GSE315972_NYGC_isoseq_counts_gene.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE315nnn/GSE315972/suppl/GSE315972_NYGC_isoseq_counts_gene.txt.gz"),
    ("geo/GSE315972_NYGC_isoseq_counts_transcript.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE315nnn/GSE315972/suppl/GSE315972_NYGC_isoseq_counts_transcript.txt.gz"),
    ("geo/GSE315972_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE315nnn/GSE315972/matrix/GSE315972_series_matrix.txt.gz"),
    ("geo/GSE344875_iPSC_countTable.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE344nnn/GSE344875/suppl/GSE344875_iPSC_countTable.txt.gz"),
    ("geo/GSE344875_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE344nnn/GSE344875/matrix/GSE344875_series_matrix.txt.gz"),
    ("geo/GSE116622_sig.junctions.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116622/suppl/GSE116622_sig.junctions.padj01.sorted_by_max_deltapsi_Conlon_et_al_2018.txt.gz"),
    ("geo/GSE67196_rawcount.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67196/suppl/GSE67196_Petrucelli2015_ALS_genes.rawcount.txt.gz"),
    ("geo/GSE67196_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67196/matrix/GSE67196_series_matrix.txt.gz"),
    ("geo/GSE330130_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330130/matrix/GSE330130_series_matrix.txt.gz"),
    ("geo/GSE330224_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330224/matrix/GSE330224_series_matrix.txt.gz"),
    ("geo/GSE287257_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE287nnn/GSE287257/matrix/GSE287257_series_matrix.txt.gz"),
    ("geo/GSE288365_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE288nnn/GSE288365/matrix/GSE288365_series_matrix.txt.gz"),
    ("geo/GSE219280_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE219nnn/GSE219280/matrix/GSE219280_series_matrix.txt.gz"),
    ("geo/GSE268995_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268995/matrix/GSE268995_series_matrix.txt.gz"),
    ("geo/GSE244263_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE244nnn/GSE244263/matrix/GSE244263_series_matrix.txt.gz"),
    ("geo/GSE35069_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE35nnn/GSE35069/matrix/GSE35069_series_matrix.txt.gz"),
    ("eqtl/dataset_metadata_r8.tsv", "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata_r8.tsv"),
    ("ext/Human.MitoPathways3.0.gmx", "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx"),
]

EQTL_TARGET_QTDS = [
    "QTD000201", "QTD000202", "QTD000204", "QTD000205",
    "QTD000171", "QTD000175", "QTD000166", "QTD000170",
    "QTD000356", "QTD000360", "QTD000559", "QTD000562",
    "QTD000051", "QTD000055", "QTD000075", "QTD000079",
    "QTD000434", "QTD000438", "QTD000610", "QTD000617",
    "QTD000620", "QTD000625",
]


def fetch_all() -> dict:
    ok_core = 0
    for rel, url in PUBLIC_CORE_FILES:
        if curl_fetch(url, CACHE_DIR / rel, timeout=45):
            ok_core += 1
    meta = pd.read_csv(CACHE_DIR / "eqtl" / "dataset_metadata_r8.tsv", sep="\t")
    sub = meta[meta["dataset_id"].isin(EQTL_TARGET_QTDS)]
    ok_eqtl = 0
    for _, r in sub.iterrows():
        qts, qtd = r["study_id"], r["dataset_id"]
        dst = CACHE_DIR / "eqtl" / f"{qtd}.credible_sets.tsv.gz"
        url1 = f"https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/{qts}/{qtd}/{qtd}.credible_sets.tsv.gz"
        url2 = f"https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/susie/{qts}/{qtd}/{qtd}.credible_sets.tsv.gz"
        if curl_fetch(url1, dst, timeout=25) or curl_fetch(url2, dst, timeout=25):
            ok_eqtl += 1
    print(f"[fetch_110e_public] Core={ok_core}/{len(PUBLIC_CORE_FILES)}, eQTL_R8_SuSiE={ok_eqtl}/{len(EQTL_TARGET_QTDS)}")
    return {"core_ok": ok_core, "eqtl_ok": ok_eqtl}


if __name__ == "__main__":
    fetch_all()
