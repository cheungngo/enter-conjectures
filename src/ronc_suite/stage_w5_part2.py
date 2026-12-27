#!/usr/bin/env python3
"""
Wave-5 Live Open-Access Public Data Staging — Part 2 (Tracks W, X, & Y: rOnc089 - rOnc099).
Includes pure-Python rdata parsing of 2,351 human Tumor-Educated Platelet transcriptomes (GSE183635),
3D CTCF/RAD21 HiChIP chromatin loops (.bedpe.gz, GSE310379), and paired mRNA + mass-spec CPTAC proteomics.
Zero bare assert statements; zero hardcoded container paths; <=4 concurrent requests; immediate scratch cleanup.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import os
import shutil
import tempfile
from pathlib import Path
from typing import Any, Dict, Optional, Set, Tuple

import pandas as pd
import rdata

from .core_io import curl4_download
from .stage_w2_part1 import geo_suppl_url, stage_geo_meta
from .stage_w5_part1 import (
    build_or_load_w5_id_maps,
    fetch_cbioportal_w5_study,
    get_cbio_entrez_map,
    get_w5_universe,
    list_geo_suppl_files,
    map_gene_token,
    stage_geo_matrix_auto,
)


def stage_gse183635_tep_rdata(geo_dir: Path, universe: Set[str], id_maps: Dict[str, Dict[str, str]], scratch: Path) -> bool:
    out_p = geo_dir / "GSE183635_tep_2351.csv.gz"
    if out_p.exists() and out_p.stat().st_size > 1000:
        return True
    files = list_geo_suppl_files("GSE183635", scratch)
    rdata_fn = next((f for f in files if "rdata" in f.lower()), "GSE183635_TEP_Count_Matrix.RData.gz")
    tmp_r = scratch / rdata_fn
    if not curl4_download(geo_suppl_url("GSE183635", rdata_fn), tmp_r, timeout=180, min_bytes=1000):
        return False
    try:
        raw_bytes = gzip.decompress(tmp_r.read_bytes()) if rdata_fn.endswith(".gz") else tmp_r.read_bytes()
        parsed = rdata.parser.parse_data(raw_bytes)
        conv = rdata.conversion.convert(parsed)
        obj = next(iter(conv.values())) if isinstance(conv, dict) else conv
        if hasattr(obj, "to_pandas"):
            df_t = obj.to_pandas()
        elif isinstance(obj, pd.DataFrame):
            df_t = obj
        else:
            df_t = pd.DataFrame(obj)
        mapped = pd.Series([map_gene_token(x, id_maps) for x in df_t.index], index=df_t.index)
        mask = mapped.isin(universe)
        sub = df_t.loc[mask].copy()
        sub.insert(0, "gene_symbol", mapped.loc[mask].values)
        sub = sub.drop_duplicates("gene_symbol").reset_index(drop=True)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        sub.to_csv(out_p, index=False, compression="gzip")
        return True
    finally:
        if tmp_r.exists():
            tmp_r.unlink()


def run_stage_w5_part2() -> None:
    tmp_root = Path(tempfile.gettempdir())
    base_cache = Path(os.environ.get("RONC_CACHE_DIR", str(tmp_root / "ronc_cache")))
    w5_cache = Path(os.environ.get("RONC_W5_CACHE_DIR", str(tmp_root / "ronc_w5_cache")))
    geo_dir = w5_cache / "geo_w5"
    cbio_dir = w5_cache / "cbioportal_w5"
    geo_dir.mkdir(parents=True, exist_ok=True)
    cbio_dir.mkdir(parents=True, exist_ok=True)

    scratch = Path(tempfile.mkdtemp(prefix="ronc_w5_p2_"))
    try:
        universe = get_w5_universe(base_cache)
        id_maps = build_or_load_w5_id_maps(w5_cache, base_cache, universe, scratch)

        ok_tep = stage_gse183635_tep_rdata(geo_dir, universe, id_maps, scratch)
        stage_geo_meta("GSE183635", geo_dir, scratch)
        print(f"[W5-P2] GSE183635 TEP 2,351-sample RData staged: ok={ok_tep}", flush=True)

        geo_specs_p2 = [
            ("GSE147322", "GSE147322_prostate_bone_visceral_166.csv.gz", "UQN", True),
            ("GSE339157", "GSE339157_pca_met_48.csv.gz", "processed", False),
            ("GSE336681", "GSE336681_tgfb_bmp_breast_bone.csv.gz", None, True),
            ("GSE303707", "GSE303707_schwann_pdac_pni.csv.gz", "gene_count", True),
            ("GSE346894", "GSE346894_pdac_neural_reprog.csv.gz", None, False),
            ("GSE319175", "GSE319175_acc_organoid_fpkm.csv.gz", None, True),
            ("GSE275078", "GSE275078_mapk_autophagy_136.csv.gz", "Inhibitors", True),
            ("GSE343109", "GSE343109_autac_tp53_pdac.csv.gz", None, False),
            ("GSE292751", "GSE292751_stiffness_ldha_autophagy.csv.gz", None, False),
            ("GSE68086", "GSE68086_tep_discovery_285.csv.gz", "TEP_data_matrix", True),
            ("GSE317323", "GSE317323_cxcr4_ctc.csv.gz", None, True),
            ("GSE342244", "GSE342244_hypoxic_nets.csv.gz", None, True),
            ("GSE308066", "GSE308066_nets_ccrcc.csv.gz", None, False),
            ("GSE311661", "GSE311661_pnet_bulk_rpkm.csv.gz", None, True),
            ("GSE344889", "GSE344889_h295r_acc_iron_fdx1.csv.gz", None, True),
            ("GSE308223", "GSE308223_pnet_nr4a1.csv.gz", None, False),
            ("GSE282434", "GSE282434_gist_shp2i.csv.gz", None, True),
            ("GSE289088", "GSE289088_gist_il6_resist.csv.gz", None, False),
            ("GSE240411", "GSE240411_gist_fto_24.csv.gz", None, False),
            ("GSE309804", "GSE309804_meso_trop2_adc_41.csv.gz", None, True),
            ("GSE295651", "GSE295651_meso_nf2_pyrimidine.csv.gz", None, True),
            ("GSE246578", "GSE246578_meso_teadi_mapk.csv.gz", None, True),
            ("GSE282041", "GSE282041_blu222_cdk2i_ccne1_108.csv.gz", "gene_counts", True),
            ("GSE249587", "GSE249587_prexasertib_chk1i_15.csv.gz", "processed", True),
            ("GSE227393", "GSE227393_wee1_lethality.csv.gz", "count", False),
            ("GSE308782", "GSE308782_dtp_telomerase_36.csv.gz", "processed", True),
            ("GSE303413", "GSE303413_krt17_dtp_18.csv.gz", "rsem.count", True),
            ("GSE335846", "GSE335846_osimertinib_pc9_dtp.csv.gz", "RNA-seq", True),
            ("GSE333379", "GSE333379_axl_fak1_yap1_29.csv.gz", "RNAseq", False),
            ("GSE310379", "GSE310379_ev_vs_rad21_fpkm.csv.gz", None, False),
            ("GSE328993", "GSE328993_stag2_chromatin_counts.csv.gz", "RawCounts", True),
            ("GSE327191", "GSE327191_stag2_ewing_hdac8.csv.gz", None, True),
            ("GSE301086", "GSE301086_hoxa9_chromatin.csv.gz", None, False),
        ]

        def _do_geo2(spec: Tuple[str, str, Optional[str], bool]) -> str:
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
            futs = [pool.submit(_do_geo2, sp) for sp in geo_specs_p2]
            for f in as_completed(futs):
                print("[W5-P2-GEO]", f.result(), flush=True)

        hichip_files = list_geo_suppl_files("GSE310379", scratch)
        for bf in [f for f in hichip_files if f.endswith(".bedpe.gz")]:
            dest_b = geo_dir / bf
            if not dest_b.exists():
                curl4_download(geo_suppl_url("GSE310379", bf), dest_b, timeout=120)
                print(f"[W5-P2] Staged 3D HiChIP loop file: {bf}", flush=True)

        entrez_to_hugo = get_cbio_entrez_map(universe, w5_cache)
        cbio_specs = [
            ("brca_mbcproject_2022", False),
            ("acc_2019", False),
            ("paad_tcga_pan_can_atlas_2018", False),
            ("paad_cptac_2021", True),
            ("acc_tcga_pan_can_atlas_2018", False),
            ("pcpg_tcga_pan_can_atlas_2018", False),
            ("panet_arcnet_2017", False),
            ("panet_msk_2018", False),
            ("gist_msk_2022", False),
            ("gist_msk_2023", False),
            ("gist_msk_2025", False),
            ("meso_tcga_pan_can_atlas_2018", False),
            ("plmeso_nyu_2015", False),
            ("ucec_ancestry_cds_msk_2023", False),
            ("ucec_tcga_pan_can_atlas_2018", False),
            ("ucs_tcga_pan_can_atlas_2018", False),
            ("ucec_cptac_2020", True),
            ("blca_tcga_pan_can_atlas_2018", False),
            ("mds_iwg_2022", False),
        ]
        with ThreadPoolExecutor(max_workers=4) as pool:
            cfuts = [pool.submit(fetch_cbioportal_w5_study, sid, entrez_to_hugo, cbio_dir, wp) for sid, wp in cbio_specs]
            for cf in as_completed(cfuts):
                print("[W5-P2-CBIO]", cf.result(), flush=True)
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


if __name__ == "__main__":
    run_stage_w5_part2()
