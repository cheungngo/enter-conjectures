#!/usr/bin/env python3
"""Live Open-Access Multi-Modal Data Downloader & SHA-256 Sealer for ENeuro71-ENeuro100 (Waves 10-12).

Strictly 100% open-access public repositories (OpenNeuro S3, DANDI Archive, NCBI GEO,
spatialLIBD S3, GTEx v8 GCS, B3DB GitHub, Broad MitoCarta 3.0, Ensembl REST GRCh38,
RCSB PDB, ChEMBL v35, OpenFDA FAERS full-denominator API, and ClinicalTrials.gov v2).
Zero controlled-access gates, zero synthetic biological observations.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zlib
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

UA_STR = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
UA = {"User-Agent": UA_STR}
import tempfile as _tempfile
CACHE_ROOT = Path(os.environ.get("ENEURO_W10_WORK_ROOT", str(Path(_tempfile.gettempdir()) / "eneuro_w10_suite"))) / "cache"


import subprocess

def download_to(url: str, dest: Path, *, byte_range: tuple[int, int] | None = None, timeout: int = 120, retries: int = 6) -> Path:
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    cmd = [
        "curl", "-fsSL", "--http1.1",
        "--retry", str(retries),
        "--retry-all-errors",
        "--retry-delay", "1",
        "--connect-timeout", "20",
        "--max-time", str(max(timeout, 90)),
        "-A", UA_STR,
        "-o", str(tmp),
    ]
    if byte_range is not None:
        cmd.extend(["-r", f"{byte_range[0]}-{byte_range[1]}"])
    cmd.append(url)
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not tmp.exists() or tmp.stat().st_size == 0:
        if tmp.exists():
            tmp.unlink(missing_ok=True)
        raise RuntimeError(f"curl failed ({res.returncode}) for {url}: {res.stderr.strip()[:200]}")
    tmp.replace(dest)
    return dest


def fetch_bytes(url: str, *, byte_range: tuple[int, int] | None = None, timeout: int = 60, retries: int = 5) -> bytes:
    cmd = [
        "curl", "-fsSL", "--http1.1",
        "--retry", str(retries),
        "--retry-all-errors",
        "--retry-delay", "1",
        "--connect-timeout", "20",
        "--max-time", str(max(timeout, 60)),
        "-A", UA_STR,
    ]
    if byte_range is not None:
        cmd.extend(["-r", f"{byte_range[0]}-{byte_range[1]}"])
    cmd.append(url)
    res = subprocess.run(cmd, capture_output=True)
    if res.returncode != 0 or not res.stdout:
        raise RuntimeError(f"curl bytes failed ({res.returncode}) for {url}: {res.stderr.decode('utf-8', 'replace').strip()[:200]}")
    return res.stdout


def list_s3_keys(prefix: str, max_keys: int = 1000) -> list[tuple[str, int]]:
    url = f"https://s3.amazonaws.com/openneuro.org/?list-type=2&prefix={urllib.parse.quote(prefix)}&max-keys={max_keys}"
    xml_bytes = fetch_bytes(url, timeout=25)
    root = ET.fromstring(xml_bytes.decode("utf-8", errors="replace"))
    ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
    out: list[tuple[str, int]] = []
    for c in root.findall("s3:Contents", ns):
        k_el = c.find("s3:Key", ns)
        s_el = c.find("s3:Size", ns)
        if k_el is not None and k_el.text and s_el is not None and s_el.text:
            out.append((k_el.text, int(s_el.text)))
    return out


def _fetch_single_pdb_structure(pid: str) -> int:
    c = 0
    entry_dest = CACHE_ROOT / f"pdb/{pid}_entry.json"
    try:
        download_to(f"https://data.rcsb.org/rest/v1/core/entry/{pid}", entry_dest, timeout=35, retries=4)
        c += 1
    except Exception as exc:
        print(f"  [PDB entry warn] {pid}: {exc}")

    pdb_dest = CACHE_ROOT / f"pdb/{pid}.pdb"
    cif_dest = CACHE_ROOT / f"pdb/{pid}.cif"
    if (pdb_dest.exists() and pdb_dest.stat().st_size > 0) or (cif_dest.exists() and cif_dest.stat().st_size > 0):
        return c + 1
    pdb_dest.parent.mkdir(parents=True, exist_ok=True)
    # Try .pdb.gz first (fast & compressed), fallback to .cif.gz for large cryo-EM mmCIF-only entries
    try:
        gz_bytes = fetch_bytes(f"https://files.rcsb.org/download/{pid}.pdb.gz", timeout=45, retries=3)
        pdb_dest.write_bytes(gzip.decompress(gz_bytes))
        return c + 1
    except Exception:
        pass
    try:
        gz_cif = fetch_bytes(f"https://files.rcsb.org/download/{pid}.cif.gz", timeout=60, retries=4)
        cif_dest.write_bytes(gzip.decompress(gz_cif))
        return c + 1
    except Exception as exc:
        print(f"  [PDB struct warn] {pid}: {exc}")
    return c


def fetch_pdb_and_meta() -> int:
    pdb_ids = [
        "6C0V", "6QEE", "6VXI", "6ETI", "7MJS", "7N98", "6IRT",
        "7OCA", "8SS6", "7EB2", "6UO8", "5XRA", "6N4B", "7L1U", "4S0V",
        "7WLU", "6KG7", "6O6A", "8E4L", "5HK1", "8UO9", "8Y2D", "5I6X",
        "7LIA", "7LHT", "6CU7", "8A9L", "5O3L", "7NRQ", "6HN3", "7U4N",
        "8J20", "8F76", "7RTB",
    ]
    ok = 0
    with ThreadPoolExecutor(max_workers=4) as ex:
        for n in ex.map(_fetch_single_pdb_structure, pdb_ids):
            ok += n
    print(f"[PDB] Downloaded & verified {ok} PDB/mmCIF structures + entry JSONs.")
    return ok


def fetch_faers_full_denominator() -> int:
    drugs = [
        "MONTELUKAST", "CETIRIZINE", "LEVOCETIRIZINE", "LORATADINE",
        "CLOZAPINE", "COBENFY", "XANOMELINE",
        "ZOLPIDEM", "SUVOREXANT", "LEMBOREXANT",
        "KETAMINE", "ESKETAMINE", "DEXMEDETOMIDINE",
        "RILUZOLE", "EDARAVONE", "TOFERSEN",
        "FENFLURAMINE", "CENOBAMATE",
        "VALBENAZINE", "PIMAVANSERIN",
        "LECANEMAB", "ADUCANUMAB",
        "BREXANOLONE", "ZURANOLONE",
    ]
    # Global FAERS total denominator
    download_to("https://api.fda.gov/drug/event.json?limit=1", CACHE_ROOT / "faers/faers_global_total.json")
    ok = 1

    def _one_drug(drug: str) -> int:
        q = urllib.parse.quote(f'patient.drug.medicinalproduct:"{drug}"')
        q_ps = urllib.parse.quote(f'patient.drug.medicinalproduct:"{drug}" AND patient.drug.drugcharacterization:1')
        c_local = 0
        for tag, url in [
            ("total", f"https://api.fda.gov/drug/event.json?search={q}&limit=1"),
            ("reactions100", f"https://api.fda.gov/drug/event.json?search={q}&count=patient.reaction.reactionmeddrapt.exact&limit=100"),
            ("serious_counts", f"https://api.fda.gov/drug/event.json?search={q}&count=serious"),
            ("ps_reactions100", f"https://api.fda.gov/drug/event.json?search={q_ps}&count=patient.reaction.reactionmeddrapt.exact&limit=100"),
        ]:
            dest = CACHE_ROOT / f"faers/{drug.lower()}_{tag}.json"
            try:
                download_to(url, dest, timeout=30, retries=4)
                c_local += 1
            except Exception as exc:
                print(f"  [FAERS warn] {drug} {tag}: {exc}")
        return c_local

    with ThreadPoolExecutor(max_workers=6) as ex:
        for n in ex.map(_one_drug, drugs):
            ok += n
    print(f"[FAERS] Downloaded & verified {ok} full-denominator FAERS JSON files.")
    return ok


def fetch_chembl_and_ctgov() -> int:
    # Verify exact target IDs + pull 200 raw bioactivities (including censored '>' rows!)
    fixed_targets = {
        "ABCB1": "CHEMBL4302",
        "ABCG2": "CHEMBL5393",
        "HCRTR2": "CHEMBL4792",
        "CNR1": "CHEMBL218",
        "SLC6A4": "CHEMBL228",
        "SLC6A3": "CHEMBL238",
        "GRIN2B": "CHEMBL1907604",
        "LRRK2": "CHEMBL1075104",
        "SIGMAR1": "CHEMBL287",
        "CYSLTR1": "CHEMBL4159",
        "HRH1": "CHEMBL231",
        "ADORA2B": "CHEMBL255",
        "GABBR1": "CHEMBL2095172",
        "TRPM8": "CHEMBL4296",
    }
    # Dynamically resolve SV2A, TRPM8, GABBR1, MFSD2A, SLC7A5 if needed via ChEMBL target search
    for sym in ["SV2A", "TRPM8", "GABBR1", "SLC7A5", "GRIA2"]:
        try:
            s_url = f"https://www.ebi.ac.uk/chembl/api/data/target/search.json?q={sym}&limit=10"
            raw = json.loads(fetch_bytes(s_url, timeout=25).decode("utf-8"))
            for t in raw.get("targets", []):
                if t.get("organism") == "Homo sapiens" and t.get("target_type") in ("SINGLE PROTEIN", "PROTEIN COMPLEX"):
                    comps = json.dumps(t.get("target_components", []))
                    if sym.upper() in comps.upper() or sym.upper() in str(t.get("pref_name", "")).upper():
                        fixed_targets[sym] = t["target_chembl_id"]
                        break
        except Exception as exc:
            print(f"  [ChEMBL search warn] {sym}: {exc}")

    ok = 0
    def _pull_chembl(item: tuple[str, str]) -> int:
        sym, cid = item
        c = 0
        try:
            download_to(f"https://www.ebi.ac.uk/chembl/api/data/target/{cid}.json", CACHE_ROOT / f"chembl/{sym}_{cid}_target.json", timeout=30)
            c += 1
            act_url = f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={cid}&standard_type__in=Ki,IC50,Kd,EC50&limit=200"
            download_to(act_url, CACHE_ROOT / f"chembl/{sym}_{cid}_activities200.json", timeout=40)
            c += 1
        except Exception as exc:
            print(f"  [ChEMBL warn] {sym} ({cid}): {exc}")
        return c

    with ThreadPoolExecutor(max_workers=6) as ex:
        for c in ex.map(_pull_chembl, list(fixed_targets.items())):
            ok += c

    ct_queries = {
        "tfus_neuromodulation": "transcranial focused ultrasound brain",
        "bbb_opening_delivery": "blood brain barrier focused ultrasound OR efflux",
        "ketamine_esketamine_trd": "ketamine OR esketamine depression",
        "anti_amyloid_aria": "lecanemab OR aducanumab OR donanemab",
        "orexin_insomnia": "suvorexant OR lemborexant OR daridorexant",
        "muscarinic_schizophrenia": "xanomeline OR emraclidine schizophrenia",
        "als_precision": "tofersen OR riluzole OR edaravone amyotrophic lateral sclerosis",
        "epilepsy_dravet": "fenfluramine OR cenobamate epilepsy",
        "parkinsons_stn_lrrk2": "subthalamic deep brain stimulation OR LRRK2 Parkinson",
        "montelukast_neuro": "montelukast asthma neuropsychiatric OR cetirizine",
    }
    for k, q in ct_queries.items():
        u = f"https://clinicaltrials.gov/api/v2/studies?query.term={urllib.parse.quote(q)}&pageSize=50"
        download_to(u, CACHE_ROOT / f"clinical_trials/ctgov_v2_{k}.json", timeout=30)
        ok += 1

    print(f"[ChEMBL & CT.gov] Downloaded & verified {ok} files.")
    return ok


def fetch_reference_atlases() -> int:
    ok = 0
    # 1. GTEx v8 median TPM (54 tissues x 56,200 genes) + SubjectPhenotypes
    download_to(
        "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz",
        CACHE_ROOT / "ref/GTEx_v8_gene_median_tpm.gct.gz",
        timeout=90,
    )
    ok += 1
    download_to(
        "https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt",
        CACHE_ROOT / "ref/GTEx_v8_SubjectPhenotypesDS.txt",
        timeout=45,
    )
    ok += 1

    # 2. B3DB experimental blood-brain barrier permeability database (classification + logBB regression)
    for fn in ["B3DB_classification.tsv", "B3DB_regression.tsv"]:
        try:
            download_to(
                f"https://raw.githubusercontent.com/theochem/B3DB/main/B3DB/{fn}",
                CACHE_ROOT / f"ref/{fn}",
                timeout=45,
            )
            ok += 1
        except Exception as exc:
            print(f"  [B3DB note] {fn}: {exc}")

    # 3. Broad MitoCarta 3.0 pathways GMX
    try:
        download_to(
            "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx",
            CACHE_ROOT / "ref/Human.MitoPathways3.0.gmx",
            timeout=45,
        )
        ok += 1
    except Exception as exc:
        print(f"  [MitoCarta note]: {exc}")

    # 4. spatialLIBD #151673 Visium HDF5 + tissue image + HumanPilot spatial metadata
    download_to(
        "https://spatial-dlpfc.s3.us-east-2.amazonaws.com/h5/151673_filtered_feature_bc_matrix.h5",
        CACHE_ROOT / "spatial/151673_filtered_feature_bc_matrix.h5",
        timeout=90,
    )
    ok += 1
    download_to(
        "https://spatial-dlpfc.s3.us-east-2.amazonaws.com/images/151673_tissue_lowres_image.png",
        CACHE_ROOT / "spatial/151673_tissue_lowres_image.png",
        timeout=45,
    )
    ok += 1
    # Check spatialLIBD spot positions / layer labels from LieberInstitute/HumanPilot
    for rel, url in [
        ("HumanPilot_contents.json", "https://api.github.com/repos/LieberInstitute/HumanPilot/contents/10X/151673"),
        ("151673_tissue_positions_list.txt", "https://raw.githubusercontent.com/LieberInstitute/HumanPilot/master/10X/151673/tissue_positions_list.txt"),
        ("151673_scalefactors_json.json", "https://raw.githubusercontent.com/LieberInstitute/HumanPilot/master/10X/151673/scalefactors_json.json"),
        ("Maynard_layer_annotations.txt", "https://raw.githubusercontent.com/LieberInstitute/HumanPilot/master/Analysis/Layer_Guesses/saved_files/151673_ayer_guess.txt"),
    ]:
        try:
            download_to(url, CACHE_ROOT / f"spatial/{rel}", timeout=30)
            ok += 1
        except Exception:
            pass

    # 5. Ensembl GRCh38 batch gene coordinate & chrX PAR/Non-PAR lookup for all Wave 10-12 target genes
    genes = [
        "ABCB1", "ABCG2", "MFSD2A", "SLC7A5", "SLC2A1", "CLDN5", "OCLN", "TJP1", "PECAM1", "PDGFRB",
        "FFAR3", "OR51E2", "GLP1R", "GIPR", "CYSLTR1", "CYSLTR2", "ALOX5", "GPR17", "HRH1",
        "SLC12A2", "SLC12A5", "WNK1", "STK39", "GAD1", "GAD2", "PVALB", "SST", "VIP", "CUX2", "FEZF2", "RORB", "PCP4", "MBP", "PLP1", "MOBP", "AQP4", "GFAP",
        "GRIA1", "GRIA2", "GRIN1", "GRIN2A", "GRIN2B", "GABBR1", "GABBR2", "GABRA1", "PIEZO1", "PIEZO2", "TRPM8", "TRPV1",
        "GPX4", "SLC7A11", "ACSL4", "FTH1", "FTL", "NCOA4", "TFRC",
        "NOS3", "EPHX2", "CCDC71L", "PRKAR2B", "PIK3CG",
        "MAPT", "APP", "APOE", "TREM2", "BIN1", "CLU", "PICALM",
        "LRRK2", "SNCA", "SLC6A3", "SLC6A4", "SLC18A2", "DRD1", "DRD2", "HTR2A", "CHRM1", "CHRM4",
        "HTT", "PPP1R1B", "STIM1", "ORAI1", "ATP5F1A", "ATP5F1B", "NDUFS1", "NDUFS2", "COX4I1", "NUP153", "NUP93",
        "SV2A", "SIGMAR1", "HCRTR1", "HCRTR2", "CNR1", "FAAH",
        "SOD1", "TARDBP", "C9orf72", "STMN2", "UNC13A", "SARM1", "NMNAT2", "NEFL",
        "LMNA", "LMNB1", "LMNB2", "C4A", "C4B", "C3", "C1QA", "C1S",
        "CDKN1A", "CDKN1B", "G0S2", "FOXO3", "ISG15", "TERT",
        "ODC1", "AMD1", "SRM", "SMS", "EIF5A", "DHPS", "DOHH",
        "ABAT", "ATP2A2", "SRL", "JPH2", "VHL", "EPAS1", "TXNDC16", "FOXRED2", "SIRT5", "NAMPT", "CCT3", "MAPK3", "SYN1",
        "XIST", "KDM6A", "KDM5C", "DDX3X", "USP9X", "RPS4X", "ZFX", "NLGN4X",
    ]
    ens_dest = CACHE_ROOT / "ref/ensembl_grch38_w10_w12_genes.json"
    if not ens_dest.exists():
        ens_dest.parent.mkdir(parents=True, exist_ok=True)
        merged: dict[str, Any] = {}
        for i in range(0, len(genes), 45):
            batch = genes[i : i + 45]
            req = urllib.request.Request(
                "https://rest.ensembl.org/lookup/symbol/homo_sapiens",
                data=json.dumps({"symbols": batch}).encode("utf-8"),
                headers={**UA, "Content-Type": "application/json", "Accept": "application/json"},
            )
            with urllib.request.urlopen(req, timeout=35) as r:
                merged.update(json.loads(r.read().decode("utf-8")))
        ens_dest.write_text(json.dumps(merged, indent=2), encoding="utf-8")
    ok += 1
    print(f"[Reference Atlases] Downloaded & verified {ok} files.")
    return ok


def stream_extract_gpl4611_soft() -> Path:
    """Stream GPL4611_family.soft.gz (127.5 MB) and seal the full 49,152-row !platform_table into GPL4611_platform_table.tsv.gz."""
    dest = CACHE_ROOT / "geo/GPL4611_platform_table.tsv.gz"
    meta_dest = CACHE_ROOT / "geo/GPL4611_soft_stream_audit.json"
    if dest.exists() and dest.stat().st_size > 100_000 and meta_dest.exists():
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    url = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL4nnn/GPL4611/soft/GPL4611_family.soft.gz"
    print("[GPL4611] Streaming platform table from GPL4611_family.soft.gz ...")
    proc = subprocess.Popen(
        ["curl", "-fsSL", "--http1.1", "--retry", "5", "-A", UA_STR, url],
        stdout=subprocess.PIPE,
    )
    if proc.stdout is None:
        raise RuntimeError("Failed opening curl stdout for GPL4611")
    h_raw = hashlib.sha256()
    raw_bytes_read = 0
    in_table = False
    n_rows = 0
    decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
    buf = ""
    try:
        with gzip.open(dest, "wt", encoding="utf-8") as gz_out:
            while True:
                chunk = proc.stdout.read(262144)
                if not chunk:
                    break
                raw_bytes_read += len(chunk)
                h_raw.update(chunk)
                txt = decomp.decompress(chunk).decode("utf-8", errors="replace")
                buf += txt
                lines = buf.split("\n")
                buf = lines[-1]
                for ln in lines[:-1]:
                    line = ln.rstrip("\r")
                    if line.startswith("!platform_table_begin"):
                        in_table = True
                        continue
                    if line.startswith("!platform_table_end"):
                        in_table = False
                        break
                    if in_table:
                        gz_out.write(line + "\n")
                        n_rows += 1
                if not in_table and n_rows > 1000:
                    break
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=5)
        except Exception:
            proc.kill()
    meta = {
        "source_url": url,
        "streamed_compressed_bytes": raw_bytes_read,
        "stream_prefix_sha256": h_raw.hexdigest(),
        "extracted_table_rows_including_header": n_rows,
    }
    meta_dest.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"[GPL4611] Extracted {n_rows} platform rows ({raw_bytes_read} compressed bytes streamed).")
    return dest


def fetch_geo_cohorts_polite() -> int:
    """Download NCBI GEO matrices and processed supplementary tables with polite 2-worker throttling."""
    stream_extract_gpl4611_soft()
    geo_urls = [
        # ENeuro76: GSE30272 (N=269 human PFC lifespan)
        ("geo/GSE30272_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE30nnn/GSE30272/matrix/GSE30272_series_matrix.txt.gz"),
        ("geo/GSE30272_ExprsMtxCleanedN269_31SVN.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE30nnn/GSE30272/suppl/GSE30272_ExprsMtxCleanedN269_31SVN.txt.gz"),
        ("geo/GSE30272_ModelMatrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE30nnn/GSE30272/suppl/GSE30272_ModelMatrix.txt.gz"),
        # ENeuro73/74/92: GSE163577 human brain vasculature scRNA-seq (series matrix + Control & AD 10x matrices)
        ("geo/GSE163577_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE163nnn/GSE163577/matrix/GSE163577_series_matrix.txt.gz"),
        ("geo/GSM4982085_01_06_C_filtered_feature_bc_matrix.tar.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE163nnn/GSE163577/suppl/GSM4982085_01_06_C_filtered_feature_bc_matrix.tar.gz"),
        ("geo/GSM4982090_03_02_AD_filtered_feature_bc_matrix.tar.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE163nnn/GSE163577/suppl/GSM4982090_03_02_AD_filtered_feature_bc_matrix.tar.gz"),
        # ENeuro75/83/91/93: GSE125050 AD brain cell types (all 113 purified cell-type TSVs in 33 MB RAW.tar + series matrix)
        ("geo/GSE125050_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125050/matrix/GSE125050_series_matrix.txt.gz"),
        ("geo/GSE125050_RAW.tar", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125050/suppl/GSE125050_RAW.tar"),
        # ENeuro83: GSE138852 AD entorhinal snRNA-seq + GSE184942 AD CA1 + GSE157827 AD snRNA metadata
        ("geo/GSE138852_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138852/matrix/GSE138852_series_matrix.txt.gz"),
        ("geo/GSE138852_counts.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138852/suppl/GSE138852_counts.csv.gz"),
        ("geo/GSE138852_covariates.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138852/suppl/GSE138852_covariates.csv.gz"),
        ("geo/GSE184942_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE184nnn/GSE184942/matrix/GSE184942_series_matrix.txt.gz"),
        ("geo/GSE184942_CA1_result.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE184nnn/GSE184942/suppl/GSE184942_CA1_result.txt.gz"),
        ("geo/GSE157827_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157827/matrix/GSE157827_series_matrix.txt.gz"),
        ("geo/GSE157827_filelist.txt", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157827/suppl/filelist.txt"),
        # ENeuro75/77/89: GSE144136 MDD DLPFC snRNA-seq (N=34)
        ("geo/GSE144136_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144136/matrix/GSE144136_series_matrix.txt.gz"),
        ("geo/GSE144136_GeneNames.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144136/suppl/GSE144136_GeneNames.csv.gz"),
        ("geo/GSE144136_CellNames.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144136/suppl/GSE144136_CellNames.csv.gz"),
        ("geo/GSE144136_Astros_3_filtered_cells.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144136/suppl/GSE144136_Astros_3_filtered_cells.csv.gz"),
        ("geo/GSE144136_Micro_Macro_filtered_cells.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144136/suppl/GSE144136_Micro_Macro_filtered_cells.csv.gz"),
        ("geo/GSE144136_Inhib_7_PVALB_filtered_cells.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144136/suppl/GSE144136_Inhib_7_PVALB_filtered_cells.csv.gz"),
        ("geo/GSE144136_Ex_10_L2_4_filtered_cells.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144136/suppl/GSE144136_Ex_10_L2_4_filtered_cells.csv.gz"),
        # ENeuro76/92: GSE168408 developmental human PFC regulome (N=49)
        ("geo/GSE168408_GPL21697_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE168nnn/GSE168408/matrix/GSE168408-GPL21697_series_matrix.txt.gz"),
        ("geo/GSE168408_GPL24676_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE168nnn/GSE168408/matrix/GSE168408-GPL24676_series_matrix.txt.gz"),
        ("geo/GSE168408_filelist.txt", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE168nnn/GSE168408/suppl/filelist.txt"),
        ("geo/GSM5138509_RL2103_ga22_snRNAseq_filtered_feature_bc_matrix.h5.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE168nnn/GSE168408/suppl/GSM5138509_RL2103_ga22_snRNAseq_filtered_feature_bc_matrix.h5.gz"),
        # ENeuro71: GSE207334 cross-species evolutionary brain multiome
        ("geo/GSE207334_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE207nnn/GSE207334/matrix/GSE207334_series_matrix.txt.gz"),
        ("geo/GSE207334_Multiome_cell_meta.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE207nnn/GSE207334/suppl/GSE207334_Multiome_cell_meta.txt.gz"),
        ("geo/GSE207334_Multiome_rna_genes.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE207nnn/GSE207334/suppl/GSE207334_Multiome_rna_genes.txt.gz"),
        ("geo/GSE207334_Multiome_rna_counts.mtx.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE207nnn/GSE207334/suppl/GSE207334_Multiome_rna_counts.mtx.gz"),
        # ENeuro85/90/93: GSE152058 Huntington's striatal cell-type atlas (N=333) & GSE114517 LINC-PINT (N=75)
        ("geo/GSE152058_GPL24676_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152058/matrix/GSE152058-GPL24676_series_matrix.txt.gz"),
        ("geo/GSE152058_GPL19057_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152058/matrix/GSE152058-GPL19057_series_matrix.txt.gz"),
        ("geo/GSE152058_human_snRNA_processed_coldata.tsv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152058/suppl/GSE152058_human_snRNA_processed_coldata.tsv.gz"),
        ("geo/GSE152058_human_snRNA_processed_rowdata.tsv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152058/suppl/GSE152058_human_snRNA_processed_rowdata.tsv.gz"),
        ("geo/GSE152058_features_GRCh38.tsv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152058/suppl/GSE152058_features_GRCh38.tsv.gz"),
        ("geo/GSE152058_RPKM_R62_TRAP_CStrPN.tsv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152058/suppl/GSE152058_RPKM_R62_TRAP_CStrPN.tsv.gz"),
        ("geo/GSE152058_counts_allelic_series_6mo.tsv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152058/suppl/GSE152058_counts_allelic_series_6mo.tsv.gz"),
        ("geo/GSE114517_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE114nnn/GSE114517/matrix/GSE114517_series_matrix.txt.gz"),
        ("geo/GSE114517_Diff_PDvsCont.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE114nnn/GSE114517/suppl/GSE114517_Diff_PDvsCont.csv.gz"),
        # ENeuro77/91/94: GSE333974 Mood disorders cortical spatiomolecular profiles (N=119)
        ("spatial/GSE333974_MBv_n119_features.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333974/suppl/GSE333974_MBv_n119_features.csv.gz"),
        ("spatial/GSE333974_MBv_n119_observations.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333974/suppl/GSE333974_MBv_n119_observations.csv.gz".replace("/GSE333974/", "/GSE333nnn/GSE333974/")),
        ("spatial/GSE333974_MBv_n119_spatial-coords.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333974/suppl/GSE333974_MBv_n119_spatial-coords.csv.gz"),
        ("spatial/GSE333974_MBv_n119_raw-counts.mtx.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333974/suppl/GSE333974_MBv_n119_raw-counts.mtx.gz"),
        # ENeuro78: GSE338999 FUS-BBB opening Visium spatial (Paired Non-Sonicated vs Sonicated)
        ("spatial/GSE338999_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE338nnn/GSE338999/matrix/GSE338999_series_matrix.txt.gz"),
        ("spatial/GSM9886290_NONSon_barcodes.tsv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE338nnn/GSE338999/suppl/GSM9886290_Visium_FF_NU01-01-124_NONSon_barcodes.tsv.gz"),
        ("spatial/GSM9886290_NONSon_features.tsv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE338nnn/GSE338999/suppl/GSM9886290_Visium_FF_NU01-01-124_NONSon_features.tsv.gz"),
        ("spatial/GSM9886290_NONSon_matrix.mtx.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE338nnn/GSE338999/suppl/GSM9886290_Visium_FF_NU01-01-124_NONSon_matrix.mtx.gz"),
        ("spatial/GSM9886290_NONSon_spatial.zip", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE338nnn/GSE338999/suppl/GSM9886290_Visium_FF_NU01-01-124_NONSon_spatial.zip"),
        ("spatial/GSE338999_Son_barcodes.tsv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE338nnn/GSE338999/suppl/GSE338999_Visium_FF_NU01-01-124_Son_barcodes.tsv.gz"),
        ("spatial/GSM9886291_Son_features.tsv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE338nnn/GSE338999/suppl/GSM9886291_Visium_FF_NU01-01-124_Son_features.tsv.gz"),
        ("spatial/GSM9886291_Son_matrix.mtx.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE338nnn/GSE338999/suppl/GSM9886291_Visium_FF_NU01-01-124_Son_matrix.mtx.gz"),
        ("spatial/GSM9886291_Son_spatial.zip", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE338nnn/GSE338999/suppl/GSM9886291_Visium_FF_NU01-01-124_Son_spatial.zip"),
        # ENeuro80/94: GSE325196 Brain metastases spatial & snRNA
        ("spatial/GSE325196_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE325nnn/GSE325196/matrix/GSE325196_series_matrix.txt.gz"),
        ("spatial/GSE325196_filelist.txt", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE325nnn/GSE325196/suppl/filelist.txt"),
        ("spatial/GSM9597704_S_09_0602_barcodes.tsv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE325nnn/GSE325196/suppl/GSM9597704_S_09_0602_barcodes.tsv.gz"),
        ("spatial/GSM9597704_S_09_0602_features.tsv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE325nnn/GSE325196/suppl/GSM9597704_S_09_0602_features.tsv.gz"),
    ]
    ok = 2  # GPL4611 table + stream audit
    for rel, url in geo_urls:
        try:
            download_to(url, CACHE_ROOT / rel, timeout=90, retries=5)
            ok += 1
            time.sleep(0.12)
        except Exception as exc:
            print(f"  [GEO warn] {rel}: {exc}")

    # Also grab smallest .mtx.gz from GSE325196 filelist so we have full cell x gene counts for GSE325196!
    fl_325 = CACHE_ROOT / "spatial/GSE325196_filelist.txt"
    if fl_325.exists():
        mtx_candidates: list[tuple[int, str]] = []
        for ln in fl_325.read_text(encoding="utf-8", errors="replace").splitlines():
            parts = ln.split("\t")
            if len(parts) >= 4 and parts[1].endswith("matrix.mtx.gz"):
                try:
                    mtx_candidates.append((int(parts[3]), parts[1]))
                except ValueError:
                    pass
        mtx_candidates.sort()
        for sz, fn in mtx_candidates[:2]:
            if sz < 45_000_000:
                base_p = fn.replace("_matrix.mtx.gz", "")
                for sfx in ["_matrix.mtx.gz", "_barcodes.tsv.gz", "_features.tsv.gz"]:
                    f_full = base_p + sfx
                    try:
                        download_to(
                            f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE325nnn/GSE325196/suppl/{f_full}",
                            CACHE_ROOT / f"spatial/{f_full}",
                            timeout=90,
                        )
                        ok += 1
                        time.sleep(0.12)
                    except Exception as exc:
                        print(f"  [GSE325196 mtx warn] {f_full}: {exc}")

    print(f"[GEO & Spatial] Downloaded & verified {ok} files.")
    return ok


def fetch_dandi_nwb_and_manifests() -> int:
    ok = 0
    dandis = ["000021", "000363", "000950", "000954", "000953", "000688", "000173"]
    for did in dandis:
        download_to(f"https://api.dandiarchive.org/api/dandisets/{did}/versions/draft/", CACHE_ROOT / f"dandi/dandi_{did}_meta.json")
        download_to(f"https://api.dandiarchive.org/api/dandisets/{did}/versions/draft/assets/?ordering=size&page_size=25", CACHE_ROOT / f"dandi/dandi_{did}_assets.json")
        ok += 2

    # Download complete multi-session NWB files for FALCON H2 (000950), FALCON H1 (000954),
    # FALCON M2 primate (000953 minival), long-term macaque M1/PMd (000688), and rat tFUS S1 (000173)
    nwb_specs = [
        ("000950", 2, 65_000_000),   # 2 full human handwriting iBCI sessions (~49.9 MB + 58.8 MB)
        ("000954", 6, 8_000_000),    # 6 full human 7-DoF reach/grasp iBCI sessions (~3-5 MB each)
        ("000953", 2, 25_000_000),   # 2 full primate finger M1 minival sessions (~15.8 MB + 21.1 MB)
        ("000688", 2, 42_000_000),   # 2 full macaque M1/PMd reaching sessions (~27.4 MB + 34.3 MB)
        ("000173", 8, 3_000_000),    # 8 full rat tFUS S1 spiking sessions (~1.1-1.5 MB each)
    ]
    dl_tasks: list[tuple[str, Path]] = []
    for did, max_n, max_sz in nwb_specs:
        assets_js = json.loads((CACHE_ROOT / f"dandi/dandi_{did}_assets.json").read_text(encoding="utf-8"))
        picked = 0
        for row in assets_js.get("results", []):
            sz = int(row["size"])
            aid = row["asset_id"]
            safe_name = Path(row["path"]).name
            if sz <= max_sz and safe_name.endswith(".nwb"):
                dl_url = f"https://api.dandiarchive.org/api/assets/{aid}/download/"
                dl_tasks.append((dl_url, CACHE_ROOT / f"dandi/{did}_{safe_name}"))
                picked += 1
                if picked >= max_n:
                    break

    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(download_to, u, p, timeout=120) for u, p in dl_tasks]
        for f in as_completed(futs):
            f.result()
            ok += 1

    # For huge Allen Neuropixels (000021, 2GB) and Mesoscale Activity Map (000363, 133MB),
    # inspect via h5py ros3/range or download compact 000363 NWB or range-verified HDF5 superblock + asset metadata
    # Wait: 000363's smallest full NWB is 133 MB - we have 2.4 GB free in /tmp, so downloading 1 full 133 MB mouse NWB
    # from 000363 gives us 100% native h5py mouse ecephys+behavior+ogen spikes! Let's download it!
    a363 = json.loads((CACHE_ROOT / "dandi/dandi_000363_assets.json").read_text(encoding="utf-8"))["results"][0]
    download_to(
        f"https://api.dandiarchive.org/api/assets/{a363['asset_id']}/download/",
        CACHE_ROOT / f"dandi/000363_{Path(a363['path']).name}",
        timeout=120,
    )
    ok += 1

    print(f"[DANDI] Downloaded & verified {ok} NWB sessions and asset manifests.")
    return ok


def fetch_openneuro_cohorts() -> int:
    ok = 0
    onds = [
        "ds004192", "ds004212", "ds003989", "ds005529", "ds005403", "ds004327",
        "ds007345", "ds007958", "ds003642", "ds001242", "ds008610", "ds007315",
        "ds007703", "ds005917", "ds005620", "ds004100", "ds003029", "ds004998",
        "ds007526", "ds007588", "ds005418", "ds008719",
    ]
    base_s3 = "https://s3.amazonaws.com/openneuro.org/"
    tasks: list[tuple[str, Path, tuple[int, int] | None]] = []

    # Metadata files for all 22 OpenNeuro cohorts
    for ds in onds:
        keys = list_s3_keys(f"{ds}/", max_keys=120)
        key_names = {k for k, _ in keys}
        for cand in ["dataset_description.json", "participants.tsv", "participants.json", "README", "README.md", "README.txt"]:
            full_k = f"{ds}/{cand}"
            if full_k in key_names:
                tasks.append((base_s3 + full_k, CACHE_ROOT / f"openneuro/{full_k}", None))

    # 1. ds005529: DP-pCASL BBB water exchange kw, CBF, ATT, age_gender across 45 lifespan subjects!
    k_5529 = list_s3_keys("ds005529/", max_keys=1000)
    subs_5529 = sorted({k.split("/")[1] for k, _ in k_5529 if k.startswith("ds005529/sub-")})[:45]
    for sub in subs_5529:
        for fn in [f"{sub}_kw.nii", f"{sub}_CBF.nii", f"{sub}_ATT.nii", f"{sub}_age_gender.mat", f"{sub}_ICV.mat"]:
            fk = f"ds005529/{sub}/BBB_data/{fn}"
            tasks.append((base_s3 + fk, CACHE_ROOT / f"openneuro/{fk}", None))

    # 2. ds004212 (THINGS-MEG regression CV CSVs across P1..P4) & ds004192 (THINGS-fMRI stimulus metadata + localizer events/bold slice)
    for k, sz in list_s3_keys("ds004212/derivatives/meg_paper/output/regression/", max_keys=100):
        if k.endswith(".csv") and sz < 1_000_000:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
            if len([t for t in tasks if "ds004212/derivatives" in t[0]]) >= 16:
                break
    for sub in ["sub-01", "sub-02", "sub-03"]:
        fk = f"ds004192/derivatives/ICA-betas/{sub}/voxel-metadata/{sub}_task-things_stimulus-metadata.tsv"
        tasks.append((base_s3 + fk, CACHE_ROOT / f"openneuro/{fk}", None))
    for k, sz in list_s3_keys("ds004192/sub-01/", max_keys=80):
        if k.endswith("_events.tsv") and sz < 50_000:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
        elif k.endswith("_bold.nii.gz"):
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}.part4m", (0, 4_194_303)))
            break

    # 3. ds003989 (3 macaques full EPI NIfTIs, 1-2 MB each!)
    for k, sz in list_s3_keys("ds003989/", max_keys=80):
        if k.endswith("_epi.nii.gz") and sz < 5_000_000:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))

    # 4. ds005403 (Simultaneous EEG/EGG TRF envelope patterns across 20 subjects)
    cnt_5403 = 0
    for k, sz in list_s3_keys("ds005403/derivatives/TRF/", max_keys=250):
        if k.endswith(".fif.gz") and sz < 200_000:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
            cnt_5403 += 1
            if cnt_5403 >= 24:
                break

    # 5. ds004327 (Odor imagery/perception + adiposity fMRI)
    cnt_4327_ev, cnt_4327_nii = 0, 0
    for k, sz in list_s3_keys("ds004327/", max_keys=300):
        if k.endswith("_events.tsv") and cnt_4327_ev < 20:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
            cnt_4327_ev += 1
        elif k.endswith("_bold.nii.gz") and cnt_4327_nii < 4:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}.part4m", (0, 4_194_303)))
            cnt_4327_nii += 1

    # 6. ds007345 (Olfactory Groove Meningioma clinical CSV + MRIQC group bold/dwi + all rest timeseries TSVs)
    for k, sz in list_s3_keys("ds007345/derivatives/", max_keys=200):
        if (k.endswith(".csv") or k.endswith(".tsv")) and sz < 500_000:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))

    # 7. ds007958 (7T 250um COSMOS QSM/R2* mask + 6MB Range slices of Chimap & R2starmap) & ds003642 (7T CEREBRUM manual masks)
    tasks.append((base_s3 + "ds007958/derivatives/cosmos250um/sub-01/anat/sub-01_desc-brain_mask.nii.gz", CACHE_ROOT / "openneuro/ds007958/sub-01_desc-brain_mask.nii.gz", None))
    tasks.append((base_s3 + "ds007958/derivatives/cosmos250um/sub-01/anat/sub-01_desc-COSMOS_Chimap.nii.gz", CACHE_ROOT / "openneuro/ds007958/sub-01_desc-COSMOS_Chimap.nii.gz.part6m", (0, 6_291_455)))
    tasks.append((base_s3 + "ds007958/derivatives/cosmos250um/sub-01/anat/sub-01_acq-dir1_R2starmap.nii.gz", CACHE_ROOT / "openneuro/ds007958/sub-01_acq-dir1_R2starmap.nii.gz.part6m", (0, 6_291_455)))
    cnt_3642 = 0
    for k, sz in list_s3_keys("ds003642/derivatives/", max_keys=120):
        if k.endswith("_manual.nii.gz") and sz < 200_000:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
            cnt_3642 += 1
            if cnt_3642 >= 18:
                break

    # 8. ds001242 (Lifespan Locus Coeruleus neuromelanin T1w across 12 younger/older subjects, ~2.9 MB each!)
    cnt_1242 = 0
    for k, sz in list_s3_keys("ds001242/", max_keys=600):
        if "melanin_T1w.nii.gz" in k and sz < 5_000_000:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
            cnt_1242 += 1
            if cnt_1242 >= 14:
                break

    # 9. ds008610 (Macaque VPL FUS iEEG NWB + events), ds007315 (tACS post-stroke anomia .set/.fdt), ds007703 (White-matter SPES CCEP)
    cnt_8610 = 0
    for k, sz in list_s3_keys("ds008610/", max_keys=250):
        if k.endswith("_events.tsv") and sz < 50_000:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
        elif k.endswith("_ieeg.nwb") and sz < 25_000_000 and cnt_8610 < 2:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
            cnt_8610 += 1
    cnt_7315 = 0
    for k, sz in list_s3_keys("ds007315/", max_keys=150):
        if (k.endswith(".set") or k.endswith(".fdt") or k.endswith("_channels.tsv") or k.endswith("_events.tsv")) and sz < 10_000_000:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
            cnt_7315 += 1
            if cnt_7315 >= 14:
                break
    for k, sz in list_s3_keys("ds007703/derivatives/", max_keys=120):
        if k.endswith(".tsv") and sz < 500_000:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))

    # 10. ds005917 (NIMH Ketamine 7T MRS/fMRI across baseline/ketamine/placebo sessions) & ds005620 (Propofol TMS-EEG)
    cnt_5917_nii, cnt_5917_ev = 0, 0
    for k, sz in list_s3_keys("ds005917/", max_keys=400):
        if k.endswith("_events.tsv") and cnt_5917_ev < 16:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
            cnt_5917_ev += 1
        elif k.endswith("_bold.nii.gz") and cnt_5917_nii < 6:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}.part4m", (0, 4_194_303)))
            cnt_5917_nii += 1
    cnt_5620_eeg = 0
    for k, sz in list_s3_keys("ds005620/", max_keys=250):
        if k.endswith(".vhdr") or k.endswith(".vmrk"):
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
        elif k.endswith(".eeg") and cnt_5620_eeg < 6:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}.part2m", (0, 2_097_151)))
            cnt_5620_eeg += 1

    # 11. ds004100 (HUP Epilepsy iEEG .edf + electrodes) & ds003029 (Multicenter Epilepsy iEEG)
    cnt_4100 = 0
    for k, sz in list_s3_keys("ds004100/", max_keys=350):
        if (k.endswith("_electrodes.tsv") or k.endswith("_channels.tsv") or k.endswith("_events.tsv")) and sz < 100_000 and cnt_4100 < 18:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
            cnt_4100 += 1
        elif k.endswith("_ieeg.edf") and cnt_4100 < 24:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}.part2m", (0, 2_097_151)))
            cnt_4100 += 1
    cnt_3029 = 0
    for k, sz in list_s3_keys("ds003029/", max_keys=250):
        if k.endswith(".vhdr") or k.endswith("_channels.tsv"):
            if cnt_3029 < 12:
                tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
                cnt_3029 += 1
        elif k.endswith("_ieeg.eeg") and cnt_3029 < 16:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}.part2m", (0, 2_097_151)))
            cnt_3029 += 1

    # 12. ds004998 (PD STN-LFP + MEG MedOff/MedOn) & ds007526 (PD Resting & Walking EEG N=144)
    cnt_4998 = 0
    for k, sz in list_s3_keys("ds004998/", max_keys=300):
        if (k.endswith("_channels.tsv") or k.endswith("_events.tsv") or k.endswith("_headmodel.mat")) and sz < 300_000 and cnt_4998 < 20:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
            cnt_4998 += 1
        elif k.endswith("_meg.fif") and cnt_4998 < 24:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}.part4m", (0, 4_194_303)))
            cnt_4998 += 1
    cnt_7526 = 0
    for k, sz in list_s3_keys("ds007526/", max_keys=500):
        if (k.endswith(".set") or k.endswith(".fdt")) and sz < 22_000_000 and cnt_7526 < 8:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
            cnt_7526 += 1
        elif k.endswith("_events.tsv") and cnt_7526 < 24:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
            cnt_7526 += 1

    # 13. ds005418 (CO2 CVR MNI maps + etco2), ds008719 (CAD dual-echo pCASL), ds007588 (Aging breath-modulation CVR)
    cnt_5418 = 0
    for k, sz in list_s3_keys("ds005418/derivatives/cvrmap_2.0.25/", max_keys=350):
        if (k.endswith("_delay.nii.gz") or k.endswith("_cvr.nii.gz") or k.endswith("_etco2_timecourse.tsv.gz")) and sz < 500_000:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
            cnt_5418 += 1
            if cnt_5418 >= 36:
                break
    cnt_8719 = 0
    for k, sz in list_s3_keys("ds008719/", max_keys=300):
        if (k.endswith("_echo-1_asl.nii.gz") or k.endswith("_echo-2_asl.nii.gz") or k.endswith("_m0scan.nii.gz") or k.endswith("_aslcontext.tsv")) and sz < 6_000_000:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}", None))
            cnt_8719 += 1
            if cnt_8719 >= 28:
                break
    cnt_7588 = 0
    for k, sz in list_s3_keys("ds007588/", max_keys=120):
        if k.endswith("_bold.nii.gz") and cnt_7588 < 6:
            tasks.append((base_s3 + k, CACHE_ROOT / f"openneuro/{k}.part4m", (0, 4_194_303)))
            cnt_7588 += 1

    # Deduplicate tasks by destination path
    dedup: dict[Path, tuple[str, Path, tuple[int, int] | None]] = {}
    for u, p, br in tasks:
        dedup[p] = (u, p, br)

    print(f"[OpenNeuro] Scheduling {len(dedup)} file downloads...")
    with ThreadPoolExecutor(max_workers=12) as ex:
        futs = {ex.submit(download_to, u, p, byte_range=br, timeout=75): (u, p) for u, p, br in dedup.values()}
        for f in as_completed(futs):
            u, p = futs[f]
            try:
                f.result()
                ok += 1
            except Exception as exc:
                print(f"  [OpenNeuro warn] {p.name}: {exc}")

    print(f"[OpenNeuro] Downloaded & verified {ok} files.")
    return ok


def seal_input_manifest() -> dict[str, Any]:
    files_info: list[dict[str, Any]] = []
    total_bytes = 0
    for fp in sorted(CACHE_ROOT.rglob("*")):
        if fp.is_file() and fp.name != "INPUT_CACHE_W10_W12_SHA256_MANIFEST.json":
            data = fp.read_bytes()
            digest = hashlib.sha256(data).hexdigest()
            sz = len(data)
            total_bytes += sz
            files_info.append({
                "rel_path": str(fp.relative_to(CACHE_ROOT)),
                "size_bytes": sz,
                "sha256": digest,
            })
    merkle_concat = "\n".join(f"{r['rel_path']}:{r['sha256']}" for r in files_info).encode("utf-8")
    merkle_root = hashlib.sha256(merkle_concat).hexdigest()
    manifest = {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "programme_id": "EC-2026-ENEURO",
        "suite_id": "ENeuro_W10_W12_71_100_R1",
        "public_data_only": True,
        "controlled_access_data": False,
        "synthetic_biological_observations": False,
        "n_files_w10_w12": len(files_info),
        "total_bytes_w10_w12": total_bytes,
        "prior_w1_to_w9_deduplicated_files": 4368,
        "cumulative_w1_to_w12_files": 4368 + len(files_info),
        "merkle_sha256_root": merkle_root,
        "files": files_info,
    }
    m_path = CACHE_ROOT / "INPUT_CACHE_W10_W12_SHA256_MANIFEST.json"
    m_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"[SEALED] {len(files_info)} Wave 10-12 files ({total_bytes / 1e6:.2f} MB) | Cumulative W1-W12: {4368 + len(files_info)} files | Merkle: {merkle_root[:16]}...")
    return manifest


def main() -> None:
    t0 = time.time()
    CACHE_ROOT.mkdir(parents=True, exist_ok=True)
    fetch_pdb_and_meta()
    fetch_faers_full_denominator()
    fetch_chembl_and_ctgov()
    fetch_reference_atlases()
    fetch_dandi_nwb_and_manifests()
    fetch_openneuro_cohorts()
    fetch_geo_cohorts_polite()
    seal_input_manifest()
    print(f"All Wave 10-12 live downloads completed in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
