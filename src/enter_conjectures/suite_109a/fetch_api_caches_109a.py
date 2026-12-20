"""Fetch and cache live public API datasets (cBioPortal TCGA, NCBI Datasets v2, Ensembl, PRIDE, RCSB PDB, Europe PMC) for Programme 109A."""

from __future__ import annotations

import json
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any, Dict, List

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
CACHE = Path("public_cache/api_cache")
CACHE.mkdir(parents=True, exist_ok=True)


def http_get_json(url: str, timeout: int = 30) -> Any:
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


def http_post_json(url: str, payload: Any, timeout: int = 45) -> Any:
    body = json.dumps(payload, allow_nan=False).encode("utf-8")
    req = urllib.request.Request(
        url,
        data=body,
        method="POST",
        headers={"User-Agent": UA, "Accept": "application/json", "Content-Type": "application/json"},
    )
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


def save_json(name: str, obj: Any) -> None:
    (CACHE / name).write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


# 1. cBioPortal TCGA PanCancer Atlas 2018 (7 studies, focused 45-gene panel)
PANEL_GENES = [
    "BRCA1", "BRCA2", "BARD1", "NBR1", "PALB2", "RAD51", "ATM", "ATR", "CHEK1", "CHEK2",
    "PARP1", "PARP2", "POLQ", "LIG3", "XRCC1", "TP53BP1", "MAD2L2",
    "POLE", "POLD1", "MLH1", "MSH2", "MSH6", "PMS2",
    "B2M", "HLA-A", "HLA-B", "HLA-C", "TAP1", "TAP2", "CD8A", "CD8B", "CD4",
    "PDCD1", "CD274", "PDCD1LG2", "CTLA4", "LAG3", "HAVCR2", "TIGIT",
    "IFNG", "GZMB", "PRF1", "LINC01278", "XIST", "RNASEL",
]

TCGA_STUDIES = [
    "ov_tcga_pan_can_atlas_2018",
    "brca_tcga_pan_can_atlas_2018",
    "ucec_tcga_pan_can_atlas_2018",
    "coadread_tcga_pan_can_atlas_2018",
    "skcm_tcga_pan_can_atlas_2018",
    "luad_tcga_pan_can_atlas_2018",
    "kirc_tcga_pan_can_atlas_2018",
]


def fetch_cbioportal() -> Dict[str, Any]:
    out_file = CACHE / "cbioportal_tcga_panel.json"
    if out_file.exists() and out_file.stat().st_size > 10_000:
        print("[cBioPortal] cached.")
        return json.loads(out_file.read_text())

    # Resolve Entrez IDs via cBioPortal /api/genes/fetch
    genes_resp = http_post_json(
        "https://www.cbioportal.org/api/genes/fetch?geneIdType=HUGO_GENE_SYMBOL",
        PANEL_GENES,
    )
    entrez_to_sym = {g["entrezGeneId"]: g["hugoGeneSymbol"] for g in genes_resp if "entrezGeneId" in g}
    entrez_ids = sorted(entrez_to_sym.keys())
    print(f"[cBioPortal] Resolved {len(entrez_ids)}/{len(PANEL_GENES)} genes.")

    clin_attrs_sample = [
        "MSI_SCORE_MANTIS", "MSI_SENSOR_SCORE", "TMB_NONSYNONYMOUS", "ANEUPLOIDY_SCORE",
        "FRACTION_GENOME_ALTERED", "MUTATION_COUNT", "TUMOR_TYPE", "CANCER_TYPE_DETAILED",
        "HYPOXIA_SCORE", "RAGNUM_HYPOXIA_SCORE",
    ]
    clin_attrs_patient = ["SEX", "AGE", "OS_STATUS", "OS_MONTHS", "PFS_STATUS", "PFS_MONTHS", "SUBTYPE"]

    bundle: Dict[str, Any] = {"entrez_to_sym": {str(k): v for k, v in entrez_to_sym.items()}, "studies": {}}
    for st in TCGA_STUDIES:
        t0 = time.time()
        try:
            profiles = http_get_json(f"https://www.cbioportal.org/api/studies/{st}/molecular-profiles")
            pid_map = {p["molecularProfileId"]: p["molecularAlterationType"] for p in profiles}
            mrna_id = next((p["molecularProfileId"] for p in profiles if p["molecularProfileId"].endswith("_rna_seq_v2_mrna")), None)
            mut_id = next((p["molecularProfileId"] for p in profiles if p["molecularAlterationType"] == "MUTATION_EXTENDED"), None)
            cna_id = next((p["molecularProfileId"] for p in profiles if p["molecularProfileId"].endswith("_gistic")), None)

            samples = http_get_json(f"https://www.cbioportal.org/api/studies/{st}/samples?pageSize=2000")
            sample_ids = [s["sampleId"] for s in samples]
            sample_to_patient = {s["sampleId"]: s["patientId"] for s in samples}

            # Sample clinical data
            s_clin = http_post_json(
                f"https://www.cbioportal.org/api/studies/{st}/clinical-data/fetch?clinicalDataType=SAMPLE",
                {"attributeIds": clin_attrs_sample, "ids": sample_ids},
            )
            p_ids = sorted(set(sample_to_patient.values()))
            p_clin = http_post_json(
                f"https://www.cbioportal.org/api/studies/{st}/clinical-data/fetch?clinicalDataType=PATIENT",
                {"attributeIds": clin_attrs_patient, "ids": p_ids},
            )

            # Mutations for panel genes
            muts = []
            if mut_id:
                muts = http_post_json(
                    f"https://www.cbioportal.org/api/molecular-profiles/{mut_id}/mutations/fetch",
                    {"entrezGeneIds": entrez_ids, "sampleIds": sample_ids},
                )
            # mRNA expression for panel genes
            mrna = []
            if mrna_id:
                mrna = http_post_json(
                    f"https://www.cbioportal.org/api/molecular-profiles/{mrna_id}/molecular-data/fetch",
                    {"entrezGeneIds": entrez_ids, "sampleIds": sample_ids},
                )
            # CNA for BRCA1, BARD1, B2M, LINC01278
            cna_genes = [eid for eid, sym in entrez_to_sym.items() if sym in {"BRCA1", "BARD1", "B2M", "LINC01278", "POLE", "CD274"}]
            cna = []
            if cna_id and cna_genes:
                cna = http_post_json(
                    f"https://www.cbioportal.org/api/molecular-profiles/{cna_id}/discrete-copy-number/fetch",
                    {"entrezGeneIds": cna_genes, "sampleIds": sample_ids},
                )

            bundle["studies"][st] = {
                "n_samples": len(sample_ids),
                "sample_to_patient": sample_to_patient,
                "sample_clinical": [
                    {"sampleId": r["sampleId"], "attr": r["clinicalAttributeId"], "val": r["value"]}
                    for r in s_clin
                ],
                "patient_clinical": [
                    {"patientId": r["patientId"], "attr": r["clinicalAttributeId"], "val": r["value"]}
                    for r in p_clin
                ],
                "mutations": [
                    {
                        "sampleId": m["sampleId"],
                        "gene": entrez_to_sym.get(m["entrezGeneId"], str(m["entrezGeneId"])),
                        "variantType": m.get("mutationType", ""),
                        "proteinChange": m.get("proteinChange", ""),
                    }
                    for m in muts
                ],
                "mrna": [
                    {
                        "sampleId": m["sampleId"],
                        "gene": entrez_to_sym.get(m["entrezGeneId"], str(m["entrezGeneId"])),
                        "val": m.get("value"),
                    }
                    for m in mrna
                    if m.get("value") is not None
                ],
                "cna": [
                    {
                        "sampleId": c["sampleId"],
                        "gene": entrez_to_sym.get(c["entrezGeneId"], str(c["entrezGeneId"])),
                        "val": c.get("alteration"),
                    }
                    for c in cna
                ],
            }
            print(f"[cBioPortal] {st}: n={len(sample_ids)}, mut={len(muts)}, mrna={len(mrna)}, cna={len(cna)} ({time.time()-t0:.1f}s)")
        except Exception as e:
            print(f"[cBioPortal] {st} ERR: {e}")

    save_json("cbioportal_tcga_panel.json", bundle)
    return bundle


# 2. NCBI Datasets v2 Genome Reports & Gene Annotation Presence
GENOME_ACCESSIONS = {
    "amphibians": [
        "GCF_036172605.1",  # Pelobates fuscus
        "GCA_933207985.1",  # Pelobates cultripes
        "GCA_054668525.1",  # Spea multiplicata hap1
        "GCA_054668515.1",  # Spea multiplicata hap2
        "GCA_009667805.1",  # Leptobrachium leishanense
        "GCF_000004195.4",  # Xenopus tropicalis
        "GCF_017654675.1",  # Xenopus laevis
    ],
    "mammals_pd1": [
        "GCF_040802235.1",  # Manis javanica (Sunda pangolin)
        "GCF_014570555.1",  # Manis pentadactyla
        "GCF_000001405.40", # Homo sapiens
        "GCF_000001635.27", # Mus musculus
        "GCF_011100685.1",  # Canis lupus familiaris
    ],
    "birds_mhc": [
        "GCF_003957555.1",  # Calypte anna (Anna's hummingbird)
        "GCF_000747805.1",  # Chaetura pelagica (chimney swift)
        "GCF_016699485.2",  # Gallus gallus
        "GCF_003957565.2",  # Taeniopygia guttata
    ],
    "hippo_ig": [
        "GCF_030028045.1",  # Hippopotamus amphibius ref
        "GCA_030028035.1",  # Hippopotamus amphibius alt
        "GCF_002263795.3",  # Bos taurus outgroup
        "GCF_000803125.2",  # Camelus dromedarius (VHH comparator)
    ],
}

TAXON_GENE_CHECKS = {
    "amphibians": {
        "taxa": {"Pelobates_fuscus": "191476", "Xenopus_tropicalis": "8364", "Xenopus_laevis": "8355", "Bufo_bufo": "8384"},
        "genes": ["BRCA1", "BARD1", "NBR1", "BRCA2", "PALB2", "RAD51", "ATM"],
    },
    "mammals_pd1": {
        "taxa": {"Manis_javanica": "9974", "Manis_pentadactyla": "143292", "Homo_sapiens": "9606", "Mus_musculus": "10090", "Canis_lupus": "9615"},
        "genes": ["PDCD1", "CD274", "PDCD1LG2", "CTLA4", "LAG3", "HAVCR2", "TIGIT"],
    },
    "birds_mhc": {
        "taxa": {"Calypte_anna": "9244", "Chaetura_pelagica": "8897", "Gallus_gallus": "9031", "Taeniopygia_guttata": "59729"},
        "genes": ["B2M", "CD8A", "CD8B", "TAP1", "TAP2", "CD4"],
    },
    "hippo_ig": {
        "taxa": {"Hippopotamus_amphibius": "9833", "Bos_taurus": "9913", "Camelus_dromedarius": "9838"},
        "genes": ["IGHM", "IGHG1", "IGHA", "IGKC", "IGLC1", "JCHAIN"],
    },
}


def fetch_ncbi_comparative() -> Dict[str, Any]:
    out_file = CACHE / "ncbi_comparative_genomics.json"
    if out_file.exists() and out_file.stat().st_size > 2_000:
        print("[NCBI Comparative] cached.")
        return json.loads(out_file.read_text())

    result: Dict[str, Any] = {"assemblies": {}, "gene_presence": {}}
    all_accs = [a for lst in GENOME_ACCESSIONS.values() for a in lst]
    for acc in all_accs:
        try:
            url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/dataset_report"
            data = http_get_json(url, timeout=20)
            rep = (data.get("reports") or [{}])[0]
            stats = rep.get("assembly_stats", {})
            info = rep.get("assembly_info", {})
            org = rep.get("organism", {})
            ann = rep.get("annotation_info", {})
            result["assemblies"][acc] = {
                "organism": org.get("organism_name", ""),
                "tax_id": org.get("tax_id"),
                "assembly_level": info.get("assembly_level", ""),
                "refseq_category": info.get("refseq_category", ""),
                "total_sequence_length": int(stats.get("total_sequence_length", 0) or 0),
                "contig_n50": int(stats.get("contig_n50", 0) or 0),
                "scaffold_n50": int(stats.get("scaffold_n50", 0) or 0),
                "number_of_contigs": int(stats.get("number_of_contigs", 0) or 0),
                "has_ncbi_annotation": bool(ann.get("name")),
                "protein_coding_genes": int(((ann.get("stats") or {}).get("gene_counts") or {}).get("protein_coding", 0) or 0),
            }
        except Exception as e:
            result["assemblies"][acc] = {"error": str(e)}

    for group, cfg in TAXON_GENE_CHECKS.items():
        result["gene_presence"][group] = {}
        symbols_csv = ",".join(cfg["genes"])
        for sp_name, taxid in cfg["taxa"].items():
            try:
                url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/gene/symbol/{symbols_csv}/taxon/{taxid}"
                data = http_get_json(url, timeout=20)
                found = {}
                for rep in data.get("reports", []):
                    g = rep.get("gene", {})
                    sym = str(g.get("symbol", "")).upper()
                    found[sym] = {
                        "gene_id": g.get("gene_id"),
                        "type": g.get("type"),
                        "description": g.get("description", ""),
                        "chromosomes": g.get("chromosomes", []),
                    }
                result["gene_presence"][group][sp_name] = {
                    g: (found.get(g.upper()) is not None) for g in cfg["genes"]
                }
                result["gene_presence"][group][sp_name + "_details"] = found
            except Exception as e:
                result["gene_presence"][group][sp_name] = {"error": str(e)}

    save_json("ncbi_comparative_genomics.json", result)
    print(f"[NCBI Comparative] Saved {len(result['assemblies'])} assemblies & {len(result['gene_presence'])} gene groups.")
    return result


# 3. PRIDE, Ensembl (LINC01278), RCSB PDB (VHH/IgNAR), Europe PMC (109AvW)
def fetch_auxiliary_apis() -> Dict[str, Any]:
    out_file = CACHE / "auxiliary_apis_109a.json"
    if out_file.exists() and out_file.stat().st_size > 2_000:
        print("[Aux APIs] cached.")
        return json.loads(out_file.read_text())

    aux: Dict[str, Any] = {"pride": {}, "ensembl_linc01278": {}, "rcsb_pdb": {}, "europe_pmc": {}}
    for pxd in ["PXD019643", "PXD020186", "PXD024837"]:
        try:
            d = http_get_json(f"https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{pxd}", timeout=20)
            aux["pride"][pxd] = {
                "title": d.get("title", ""),
                "publicationDate": d.get("publicationDate", ""),
                "organisms": [o.get("name") for o in d.get("organisms", [])],
                "diseases": [o.get("name") for o in d.get("diseases", [])],
                "instruments": [o.get("name") for o in d.get("instruments", [])],
                "n_keywords": len(d.get("keywords", [])),
            }
        except Exception as e:
            aux["pride"][pxd] = {"error": str(e)}

    try:
        ens = http_get_json("https://rest.ensembl.org/lookup/symbol/homo_sapiens/LINC01278?expand=1;content-type=application/json", timeout=20)
        aux["ensembl_linc01278"] = {
            "id": ens.get("id"),
            "seq_region_name": ens.get("seq_region_name"),
            "start": ens.get("start"),
            "end": ens.get("end"),
            "strand": ens.get("strand"),
            "biotype": ens.get("biotype"),
            "n_transcripts": len(ens.get("Transcript", [])),
            "version": ens.get("version"),
        }
    except Exception as e:
        aux["ensembl_linc01278"] = {"error": str(e)}

    # RCSB PDB search for camelid VHH and shark IgNAR structures
    for label, qtext in [("camelid_VHH_nanobody", "nanobody VHH"), ("shark_IgNAR", "IgNAR"), ("hippopotamus_Ig", "Hippopotamus immunoglobulin")]:
        try:
            q = {
                "query": {"type": "terminal", "service": "full_text", "parameters": {"value": qtext}},
                "return_type": "entry",
                "request_options": {"paginate": {"start": 0, "rows": 5}},
            }
            r = http_post_json("https://search.rcsb.org/rcsbsearch/v2/query", q, timeout=20)
            aux["rcsb_pdb"][label] = {"total_count": r.get("total_count", 0)}
        except Exception as e:
            aux["rcsb_pdb"][label] = {"total_count": 0, "note": str(e)}

    # Europe PMC literature counts for 109AvW evidence-gap registry
    epmc_queries = {
        "cXnorep39_LINC01278": '"LINC01278"',
        "RNaseL_noncanonical_cleavage": '"RNase L" AND ("ribosome profiling" OR "RNA cleavage")',
        "split_reverse_transcriptase": '"split reverse transcriptase" OR ("reverse transcriptase" AND "split" AND "retroelement")',
        "telomere_retroelement": '"telomere" AND ("retrotransposon" OR "retroelement") AND "reverse transcriptase"',
        "programmed_ribosomal_frameshifting": '"programmed ribosomal frameshifting" AND ("human" OR "retroelement")',
        "Wolbachia_gene_editor": '"Wolbachia" AND ("gene editor" OR "base editor" OR "recombinase" OR "transposase")',
        "FRIDGE_retroelement": '"FRIDGE" AND ("retroelement" OR "reverse transcriptase" OR "genome")',
        "hippo_heavy_chain_antibody": '"Hippopotamus" AND ("heavy-chain" OR "immunoglobulin")',
    }
    for key, q in epmc_queries.items():
        try:
            url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(
                {"query": q, "format": "json", "pageSize": 3, "resultType": "lite"}
            )
            d = http_get_json(url, timeout=20)
            aux["europe_pmc"][key] = {
                "hitCount": int(d.get("hitCount", 0)),
                "top_pmids": [x.get("pmid") for x in (d.get("resultList", {}).get("result") or []) if x.get("pmid")],
            }
        except Exception as e:
            aux["europe_pmc"][key] = {"error": str(e)}

    save_json("auxiliary_apis_109a.json", aux)
    print("[Aux APIs] Saved PRIDE, Ensembl LINC01278, RCSB PDB, and Europe PMC caches.")
    return aux


if __name__ == "__main__":
    fetch_cbioportal()
    fetch_ncbi_comparative()
    fetch_auxiliary_apis()
