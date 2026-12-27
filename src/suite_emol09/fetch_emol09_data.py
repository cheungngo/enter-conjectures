import os
#!/usr/bin/env python3
"""Live open-access public data ingestion & ENTER-SHA256-MANIFEST/2.0 sealer for Capstone Series EMOL09_R1."""
import hashlib
import io
import json
import re
import shutil
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
RAW_DIR = Path(os.environ.get("EMOL09_WORKDIR", "results/EMOL09"))
MANIFEST_PATH = Path(os.environ.get("EMOL09_WORKDIR", "results/EMOL09"))
EMOL08_RAW = Path(os.environ.get("EMOL09_WORKDIR", "results/EMOL09"))

records = []


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_url(url: str, rel_path: str, source: str, data: bytes | None = None,
              headers: dict | None = None, max_bytes: int | None = None, timeout: int = 25) -> Path | None:
    dest = RAW_DIR / rel_path
    dest.parent.mkdir(parents=True, exist_ok=True)
    hdrs = {"User-Agent": UA}
    if headers:
        hdrs.update(headers)
    try:
        req = urllib.request.Request(url, data=data, headers=hdrs)
        with urllib.request.urlopen(req, timeout=timeout) as r:
            if max_bytes is not None:
                chunks = []
                total = 0
                while total < max_bytes:
                    c = r.read(min(65536, max_bytes - total))
                    if not c:
                        break
                    chunks.append(c)
                    total += len(c)
                content = b"".join(chunks)
                if rel_path.endswith((".csv", ".tsv", ".txt")) and b"\n" in content:
                    content = content.rsplit(b"\n", 1)[0] + b"\n"
            else:
                content = r.read()
        if not content:
            print(f"  [SKIP EMPTY] {rel_path}")
            return None
        dest.write_bytes(content)
        records.append({
            "rel_path": rel_path, "source": source, "url": url,
            "bytes": len(content), "sha256": sha256_file(dest),
        })
        print(f"  [OK] {rel_path} ({len(content):,} bytes)")
        return dest
    except Exception as e:
        print(f"  [ERR] {rel_path}: {e}")
        return None


def copy_local(src: Path, rel_path: str, source: str, orig_url: str) -> Path | None:
    if not src.exists():
        return None
    dest = RAW_DIR / rel_path
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dest)
    size = dest.stat().st_size
    records.append({
        "rel_path": rel_path, "source": source, "url": orig_url,
        "bytes": size, "sha256": sha256_file(dest),
    })
    print(f"  [COPY] {rel_path} ({size:,} bytes)")
    return dest


def main():
    print("=== 1. UniProtKB & AlphaFold DB for 27 Protein-Coding Atlas v9 Targets ===")
    # Canonical human UniProt accessions for Atlas v9 protein targets
    atlas_uniprot = {
        "LMNA": "P02545", "CCDC71L": "Q8N9Z2", "GLP1R": "P43220", "NUP153": "P49790",
        "NUP93": "Q8N1F7", "ATP5F1A": "P25705", "ATP5F1B": "P06576", "LMNB1": "P20700",
        "NFKB1": "P19838", "ORAI1": "Q96D31", "NDUFS1": "P28331", "ATP2A2": "P16615",
        "CACNA1S": "Q13698", "JPH2": "Q9BR39", "STIM1": "Q13586", "ATP2A1": "O14983",
        "EIF5A": "P63241", "CD28": "P10747", "IL7R": "P16871", "LAG3": "P18627",
        "PDCD1": "Q15116", "TCF7": "P36402", "SRL": "Q86TD4", "DOHH": "Q9BU89",
        "ODC1": "P11926", "NAMPT": "P43490", "TCP1": "P17987",
    }
    for gene, acc in atlas_uniprot.items():
        fetch_url(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", f"alphafold_db/{gene}_{acc}.json", "AlphaFold_DB_API", timeout=15)

    print("\n=== 2. SPICE 2.0.1 (Zenodo 10975225) & OpenFF FEP Benchmarks ===")
    fetch_url("https://zenodo.org/api/records/10975225", "spice_2_0_1/zenodo_record_10975225.json", "SPICE_2.0.1_Zenodo")
    fetch_url("https://raw.githubusercontent.com/openforcefield/protein-ligand-benchmark/main/data/targets.yml",
              "openff_fep/protein_ligand_benchmark_targets.yml", "OpenFF_PLBenchmark")
    fetch_url("https://raw.githubusercontent.com/openforcefield/FE-Benchmarks-Best-Practices/master/README.md",
              "openff_fep/fe_best_practices_readme.md", "OpenFF_FE_BestPractices")

    print("\n=== 3. OpenADMET Consortium (HuggingFace Datasets API & Rows) ===")
    openadmet_sets = [
        ("cyp_challenge", "openadmet/cyp-challenge-train-test"),
        ("pxr_challenge", "openadmet/pxr-challenge-train-test"),
        ("ahr_induction", "openadmet/ahr-induction"),
        ("pka_modeling", "openadmet/pka-modeling-data"),
        ("openbind_blind1", "openadmet/openbind-blind-challenge-1"),
        ("alchemistry_2027", "openadmet/alchemistry-2027-antiviral-blind-challenge"),
        ("expansionrx", "openadmet/openadmet-expansionrx-challenge-data"),
    ]
    for short, repo_id in openadmet_sets:
        enc = urllib.parse.quote(repo_id, safe="")
        fetch_url(f"https://huggingface.co/api/datasets/{repo_id}", f"openadmet/{short}_meta.json", "OpenADMET_HuggingFace")
        fetch_url(f"https://datasets-server.huggingface.co/first-rows?dataset={enc}&config=default&split=train",
                  f"openadmet/{short}_rows100.json", "OpenADMET_HuggingFace_Rows", timeout=20)

    print("\n=== 4. FDA NCTR DILIrank 2.0 & TDC Harvard Dataverse ===")
    fetch_url("https://www.fda.gov/science-research/liver-toxicity-knowledge-base-ltkb/drug-induced-liver-injury-rank-dilirank-20-dataset",
              "dilirank_2_0/fda_dilirank_2_0_page.html", "FDA_NCTR_DILIrank_2.0")
    fetch_url("https://dataverse.harvard.edu/api/datasets/:persistentId/?persistentId=doi:10.7910/DVN/21LKWG",
              "tdc/harvard_dataverse_21LKWG.json", "TDC_Harvard_Dataverse", timeout=25)
    fetch_url("https://raw.githubusercontent.com/mims-harvard/TDC/master/README.md",
              "tdc/tdc_github_readme.md", "TDC_GitHub")

    print("\n=== 5. Wellcome Sanger GDSC (Cell Model Passports) ===")
    gdsc_html = fetch_url("https://cellmodelpassports.sanger.ac.uk/downloads/gdsc", "gdsc/sanger_gdsc_downloads.html", "Sanger_GDSC")
    # Fetch Sanger cancer driver genes CSV if linked or direct
    fetch_url("https://cog.sanger.ac.uk/cmp/download/driver_genes_20221018.csv", "gdsc/driver_genes_20221018.csv", "Sanger_CMP")

    print("\n=== 6. FDA Orange Book Open Data Files ===")
    ob_html = fetch_url("https://www.fda.gov/drugs/drug-approvals-and-databases/orange-book-data-files",
                        "orange_book/fda_orange_book_page.html", "FDA_Orange_Book")
    ob_zip = fetch_url("https://www.fda.gov/media/76860/download", "orange_book/EOBZIP.zip", "FDA_Orange_Book", timeout=30)
    if ob_zip and ob_zip.exists() and zipfile.is_zipfile(ob_zip):
        with zipfile.ZipFile(ob_zip, "r") as zf:
            for nm in zf.namelist():
                if nm.lower().endswith(".txt"):
                    out_p = RAW_DIR / "orange_book" / Path(nm).name
                    out_p.write_bytes(zf.read(nm))
                    records.append({
                        "rel_path": f"orange_book/{Path(nm).name}", "source": "FDA_Orange_Book_Extracted",
                        "url": "https://www.fda.gov/media/76860/download",
                        "bytes": out_p.stat().st_size, "sha256": sha256_file(out_p),
                    })
                    print(f"  [UNZIP] orange_book/{Path(nm).name} ({out_p.stat().st_size:,} bytes)")

    print("\n=== 7. OpenFDA FAERS True-PS: DILIrank Drugs, Clinical ADCs & Oligonucleotides ===")
    faers_drugs = {
        # DILIrank vMost vs vNo hepatic signals
        "dili_amiodarone": "AMIODARONE",
        "dili_diclofenac": "DICLOFENAC",
        "dili_imatinib": "IMATINIB",
        "dili_isoniazid": "ISONIAZID",
        "dili_metformin": "METFORMIN",
        "dili_diphenhydramine": "DIPHENHYDRAMINE",
        # Clinical ADCs (conjugate modality)
        "adc_trastuzumab_deruxtecan": "TRASTUZUMAB DERUXTECAN",
        "adc_enfortumab_vedotin": "ENFORTUMAB VEDOTIN",
        "adc_sacituzumab_govitecan": "SACITUZUMAB GOVITECAN",
        "adc_brentuximab_vedotin": "BRENTUXIMAB VEDOTIN",
        # Clinical Oligonucleotides (oligonucleotide modality)
        "oligo_nusinersen": "NUSINERSEN",
        "oligo_patisiran": "PATISIRAN",
        "oligo_inclisiran": "INCLISIRAN",
        "oligo_tofersen": "TOFERSEN",
    }
    for key, dname in faers_drugs.items():
        q = urllib.parse.quote(f'patient.drug.medicinalproduct:"{dname}" AND patient.drug.drugcharacterization:1')
        fetch_url(f"https://api.fda.gov/drug/event.json?search={q}&count=patient.reaction.reactionmeddrapt.exact&limit=25",
                  f"openfda_emol09/{key}_ps.json", "OpenFDA_FAERS_TruePS")

    print("\n=== 8. ClinicalTrials.gov v2 (ADCs & Oligonucleotides Portfolios) ===")
    ct_queries = [
        ("adc_enhertu", "trastuzumab deruxtecan"),
        ("adc_trodelvy", "sacituzumab govitecan"),
        ("oligo_nusinersen", "nusinersen"),
        ("oligo_inclisiran", "inclisiran"),
        ("oligo_tofersen", "tofersen"),
    ]
    for cname, term in ct_queries:
        enc = urllib.parse.quote(term)
        fetch_url(f"https://clinicaltrials.gov/api/v2/studies?query.intr={enc}&pageSize=50&fields=NCTId,BriefTitle,OverallStatus,Phase,StartDate",
                  f"clinicaltrials_emol09/{cname}.json", "ClinicalTrials_v2")

    print("\n=== 9. ChEMBL v37 Literature/Document Concentration Audit (6 Targets) ===")
    for gene, tid in [("EGFR", "CHEMBL203"), ("ESR1", "CHEMBL206"), ("GLP1R", "CHEMBL1784"),
                      ("PARP1", "CHEMBL3105"), ("BCL2", "CHEMBL4860"), ("NAMPT", "CHEMBL1744525")]:
        fetch_url(f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&limit=200",
                  f"chembl_lit/{gene}_{tid}_docs.json", "ChEMBL_v37_API")

    print("\n=== 10. R-BIND v1.2 & Sealed Cross-Series Programme Anchors ===")
    fetch_url("https://pmc.ncbi.nlm.nih.gov/articles/PMC6925312/", "rbind/pmc6925312_rbind_v1_2.html", "R-BIND_PMC")
    local_copies = [
        (EMOL08_RAW / "enter_conjectures/atlas_v9_target_grades_29.json", "anchors/atlas_v9_target_grades_29.json", "EnterConjectures_v128", "https://github.com/cheungngo/enter-conjectures"),
        (EMOL08_RAW / "enter_conjectures/conjecture_hypothesis_grades_342.json", "anchors/conjecture_hypothesis_grades_342.json", "EnterConjectures_v128", "https://github.com/cheungngo/enter-conjectures"),
        (Path(os.environ.get("EMOL09_WORKDIR", "results/EMOL09")), "anchors/EMOL07_master_manifest.json", "EMOL07_R1_Anchor", "https://drive.google.com/drive/folders/1WqYkd_rdhIvS8HT0rxKxKvKGgTbMQ0jQ"),
        (Path(os.environ.get("EMOL09_WORKDIR", "results/EMOL09")), "anchors/EMOL08_master_manifest.json", "EMOL08_R1_Anchor", "https://drive.google.com/drive/folders/1yMTB47hugLRjIoQndvAZHbeQ203fXhb7"),
        (Path(os.environ.get("EMOL09_WORKDIR", "results/EMOL09")), "anchors/EMOL08_trace_2_0_certificates.json", "EMOL08_R1_Anchor", "https://drive.google.com/drive/folders/1yMTB47hugLRjIoQndvAZHbeQ203fXhb7"),
        (EMOL08_RAW / "prism_24q2/Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv", "anchors/prism_24q2_compounds.csv", "PRISM_24Q2_Figshare", "https://figshare.com/articles/dataset/Repurposing_Public_24Q2/25917643"),
        (EMOL08_RAW / "prism_24q2/Repurposing_Public_24Q2_Cell_Line_Meta_Data.csv", "anchors/prism_24q2_cell_lines.csv", "PRISM_24Q2_Figshare", "https://figshare.com/articles/dataset/Repurposing_Public_24Q2/25917643"),
    ]
    for src, rel, source_tag, url in local_copies:
        copy_local(src, rel, source_tag, url)

    # Compute ENTER-SHA256-MANIFEST/2.0 Merkle root
    sorted_recs = sorted(records, key=lambda r: r["rel_path"])
    leaf_hashes = [hashlib.sha256(f"{r['rel_path']}:{r['sha256']}".encode("utf-8")).hexdigest() for r in sorted_recs]
    level = leaf_hashes[:]
    while len(level) > 1:
        if len(level) % 2 == 1:
            level.append(level[-1])
        level = [hashlib.sha256((level[i] + level[i + 1]).encode("utf-8")).hexdigest() for i in range(0, len(level), 2)]
    merkle_root = level[0] if level else hashlib.sha256(b"EMPTY").hexdigest()

    manifest = {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "suite": "EMOL09_R1",
        "public_data_only": True,
        "controlled_access_data": False,
        "synthetic_biological_observations": False,
        "file_count": len(sorted_recs),
        "total_bytes": sum(r["bytes"] for r in sorted_recs),
        "merkle_root": merkle_root,
        "files": sorted_recs,
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"\n=== SEALED {len(sorted_recs)} FILES ({manifest['total_bytes']/1e6:.2f} MB) | MERKLE={merkle_root} ===")


if __name__ == "__main__":
    main()
