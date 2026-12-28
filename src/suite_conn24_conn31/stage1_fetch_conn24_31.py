import json
import time
import urllib.request
import urllib.parse
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
import os
REPO_ROOT = Path(__file__).resolve().parents[2]
CACHE = Path(os.environ.get("ENTER_CONN24_31_CACHE_DIR", str(REPO_ROOT / "data" / "cache" / "conn24_31")))
CACHE.mkdir(parents=True, exist_ok=True)


def fetch_json(url, timeout=20, post_form=None):
    headers = {"User-Agent": UA, "Accept": "application/json"}
    data = None
    if post_form is not None:
        data = urllib.parse.urlencode(post_form).encode("utf-8")
        headers["Content-Type"] = "application/x-www-form-urlencoded"
    req = urllib.request.Request(url, data=data, headers=headers)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8", errors="ignore"))


CORE_48 = [
    "SLC7A11", "CD40", "NFKB1", "NDUFS1", "FOXRED2", "TXNDC16", "SLC12A5", "STIM1", "NUP153",
    "SIRT5", "EIF5A", "ODC1", "PDCD1", "CD274", "LMNA", "NAMPT", "ATP2A2", "BRCA1", "BARD1",
    "OGG1", "PARP1", "SRL", "OAS1", "RNASEL", "RTCB", "KLHL40", "TRIM63", "FBXO32", "CRBN", "VHL",
    "ORAI1", "PRKAR2B", "CCDC71L", "PIK3CG", "KDM6A", "KDM5C", "DDX3X", "ESR1", "ESR2", "LIMD1",
    "ATP5F1B", "ATP2A1", "CD28", "GLP1R", "GPR139", "HDAC1", "ABAT", "ISG15",
]

# 1. STRING v12.5 Typed Functional & Physical Interactome
print("=== 1. Fetching STRING v12.5 Functional & Physical Networks (48 genes) ===")
string_res = {}
for net_type in ("functional", "physical"):
    try:
        edges = fetch_json(
            "https://version-12-5.string-db.org/api/json/network",
            timeout=25,
            post_form={
                "identifiers": "\r".join(CORE_48),
                "species": "9606",
                "network_type": net_type,
                "required_score": "400",
                "caller_identity": "enter_conjectures_conn24",
            },
        )
        string_res[net_type] = edges if isinstance(edges, list) else []
    except Exception as e:
        string_res[net_type] = {"error": str(e)[:120]}
(CACHE / "string_v12_5.json").write_text(json.dumps(string_res, indent=2), encoding="utf-8")
print(f"  STRING functional edges: {len(string_res.get('functional', []))} | physical edges: {len(string_res.get('physical', []))}")

# 2. Reactome 2026 Content Service (Pathways per UniProt target)
UNIPROT_18 = {
    "SLC7A11": "Q9UPY5", "SRL": "Q86TD4", "ORAI1": "Q96D31", "STIM1": "Q13586",
    "NUP153": "P49790", "SLC12A5": "Q9H2X9", "SIRT5": "Q9NXA8", "FOXRED2": "Q8IWF2",
    "TXNDC16": "Q9P2K2", "ESR1": "P03372", "ESR2": "Q92731", "LIMD1": "Q9UGP4",
    "KLHL40": "Q2TBA0", "TRIM63": "Q969Q1", "FBXO32": "Q969P5", "ATP2A2": "P16615",
    "NAMPT": "P43490", "LMNA": "P02545",
}
print("=== 2. Fetching Reactome 2026 Pathways (18 targets) ===")
def fetch_reactome(gene, uni):
    try:
        d = fetch_json(f"https://reactome.org/ContentService/data/mapping/UniProt/{uni}/pathways?species=9606", timeout=15)
        if isinstance(d, list):
            return gene, [{"stId": x.get("stId"), "displayName": x.get("displayName"), "isInDisease": x.get("isInDisease")} for x in d]
        return gene, []
    except Exception as e:
        return gene, {"error": str(e)[:100]}

reactome_b = {}
with ThreadPoolExecutor(max_workers=6) as ex:
    for g, rec in [f.result() for f in [ex.submit(fetch_reactome, g, u) for g, u in UNIPROT_18.items()]]:
        reactome_b[g] = rec
(CACHE / "reactome_2026.json").write_text(json.dumps(reactome_b, indent=2), encoding="utf-8")
print(f"  Reactome 2026 targets mapped: {sum(1 for v in reactome_b.values() if isinstance(v, list) and len(v)>0)}/18")

# 3. NIH Metabolomics Workbench REST API (RefMet + Human Disease Studies)
METABOLITES = [
    "Spermidine", "Putrescine", "NAD", "Nicotinamide", "Cystine", "Glutamic acid",
    "Glutathione", "Tryptophan", "Kynurenine", "Succinic acid", "Lactic acid", "6-Bromotryptophan",
]
print("=== 3. Fetching NIH Metabolomics Workbench RefMet & Studies ===")
mw_refmet = {}
for met in METABOLITES:
    try:
        d = fetch_json(f"https://www.metabolomicsworkbench.org/rest/refmet/name/{urllib.parse.quote(met)}/all", timeout=15)
        mw_refmet[met] = d if isinstance(d, dict) and d else {"status": "not_found_in_refmet"}
    except Exception as e:
        mw_refmet[met] = {"error": str(e)[:100]}

mw_studies = {}
for term in ["Alzheimer", "Parkinson", "Sepsis", "Heart", "Aging", "Dermatitis", "Atherosclerosis"]:
    try:
        d = fetch_json(f"https://www.metabolomicsworkbench.org/rest/study/study_title/{urllib.parse.quote(term)}/summary", timeout=15)
        if isinstance(d, dict):
            mw_studies[term] = {"n_studies": len(d), "sample_ids": list(d.keys())[:5]}
        else:
            mw_studies[term] = {"n_studies": 0, "sample_ids": []}
    except Exception as e:
        mw_studies[term] = {"error": str(e)[:100]}
(CACHE / "metabolomics_workbench.json").write_text(json.dumps({"refmet": mw_refmet, "studies": mw_studies}, indent=2), encoding="utf-8")
print(f"  RefMet matched: {sum(1 for v in mw_refmet.values() if isinstance(v, dict) and 'refmet_name' in v)}/{len(METABOLITES)} | Disease terms: {len(mw_studies)}")

# 4. IMPC Mouse Knockout Phenotypes (Solr API) + NCBI ClinVar Summary (E-utilities esearch)
print("=== 4. Fetching IMPC Mouse KO Phenotypes & ClinVar P/LP Counts ===")
def fetch_impc(gene):
    sym = gene[0] + gene[1:].lower()  # Mouse symbol convention
    url = f"https://www.ebi.ac.uk/mi/impc/solr/genotype-phenotype/select?q=marker_symbol:{urllib.parse.quote(sym)}&rows=20&wt=json"
    try:
        d = fetch_json(url, timeout=15)
        resp = d.get("response", {})
        docs = resp.get("docs", [])
        systems = sorted({x.get("top_level_mp_term_name", [""])[0] for x in docs if x.get("top_level_mp_term_name")})
        return gene, {"mouse_symbol": sym, "n_sig_phenotypes": int(resp.get("numFound", 0)), "top_systems": systems[:6]}
    except Exception as e:
        return gene, {"mouse_symbol": sym, "error": str(e)[:80]}

impc_b = {}
with ThreadPoolExecutor(max_workers=6) as ex:
    for g, rec in [f.result() for f in [ex.submit(fetch_impc, g) for g in CORE_48[:24]]]:
        impc_b[g] = rec

clinvar_b = {}
for g in ["LMNA", "ATP2A2", "SLC12A5", "STIM1", "ORAI1", "NDUFS1", "KLHL40", "TRIM63", "FBXO32", "KDM6A", "KDM5C", "DDX3X", "BRCA1", "BARD1", "SLC7A11", "SRL", "OAS1", "SIRT5", "ESR1", "ESR2"]:
    try:
        q = urllib.parse.quote(f"{g}[gene] AND (pathogenic[clnsig] OR likely pathogenic[clnsig])")
        d = fetch_json(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term={q}&retmode=json", timeout=15)
        clinvar_b[g] = {"clinvar_plp_count": int(d.get("esearchresult", {}).get("count", 0))}
    except Exception as e:
        clinvar_b[g] = {"error": str(e)[:80]}
    time.sleep(0.35)
(CACHE / "impc_clinvar.json").write_text(json.dumps({"impc": impc_b, "clinvar": clinvar_b}, indent=2), encoding="utf-8")
print(f"  IMPC fetched: {sum(1 for v in impc_b.values() if 'n_sig_phenotypes' in v)}/24 | ClinVar fetched: {sum(1 for v in clinvar_b.values() if 'clinvar_plp_count' in v)}/20")

# 5. PGS Catalog REST API v1.8.6 + GWAS Catalog v2
print("=== 5. Fetching PGS Catalog v1.8.6 & GWAS Catalog v2 ===")
pgs_b = {}
for trait in ["Alzheimer", "Parkinson", "Schizophrenia", "Coronary artery disease", "Heart failure", "Atopic dermatitis", "Longevity"]:
    try:
        d = fetch_json(f"https://www.pgscatalog.org/rest/score/search?q={urllib.parse.quote(trait)}&limit=10", timeout=20)
        res = d.get("results", [])
        pgs_b[trait] = {
            "total_scores": int(d.get("count", len(res))),
            "sample_scores": [{"id": x.get("id"), "name": x.get("name"), "variants": x.get("variants_number"), "ancestry_dist": x.get("ancestry_distribution")} for x in res[:5]],
        }
    except Exception as e:
        pgs_b[trait] = {"error": str(e)[:100]}

gwas_b = {}
for g in ["SLC7A11", "CD40", "NFKB1", "NDUFS1", "SLC12A5", "STIM1", "SIRT5", "LMNA", "ATP2A2", "SRL", "OAS1", "ORAI1", "PRKAR2B", "ESR1", "ESR2", "LIMD1"]:
    try:
        d = fetch_json(f"https://www.ebi.ac.uk/gwas/rest/api/singleNucleotidePolymorphisms/search/findByGene?geneName={g}&size=20", timeout=15)
        snps = (d.get("_embedded") or {}).get("singleNucleotidePolymorphisms", [])
        total = (d.get("page") or {}).get("totalElements", len(snps))
        gwas_b[g] = {"gwas_catalog_snps": int(total)}
    except Exception as e:
        gwas_b[g] = {"error": str(e)[:80]}
(CACHE / "pgs_gwas.json").write_text(json.dumps({"pgs": pgs_b, "gwas": gwas_b}, indent=2), encoding="utf-8")
print(f"  PGS traits: {sum(1 for v in pgs_b.values() if 'total_scores' in v)}/7 | GWAS genes: {sum(1 for v in gwas_b.values() if 'gwas_catalog_snps' in v)}/16")

# 6. PRIDE Archive v2 Human Disease Proteomics Inventory
print("=== 6. Fetching PRIDE Archive v2 Proteomics Inventory ===")
pride_b = {}
for kw in ["Alzheimer", "Parkinson", "Heart failure", "Atherosclerosis", "Sepsis", "Atopic dermatitis"]:
    try:
        d = fetch_json(f"https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects?keyword={urllib.parse.quote(kw)}&pageSize=10", timeout=20)
        pride_b[kw] = {"sampled_projects": len(d) if isinstance(d, list) else 0, "accessions": [x.get("accession") for x in (d[:5] if isinstance(d, list) else [])]}
    except Exception as e:
        pride_b[kw] = {"error": str(e)[:100]}
(CACHE / "pride_v2.json").write_text(json.dumps(pride_b, indent=2), encoding="utf-8")
print(f"  PRIDE terms fetched: {sum(1 for v in pride_b.values() if 'sampled_projects' in v)}/6")

# 7. Europe PMC Open Literature Witnesses
print("=== 7. Fetching Europe PMC Literature Witnesses ===")
epmc_b = {}
for q_name, query in [
    ("SLC7A11_ferroptosis", "SLC7A11 AND ferroptosis AND human"),
    ("SLC12A5_KCC2_neuro", "SLC12A5 AND KCC2 AND brain"),
    ("SIRT5_mitochondria", "SIRT5 AND mitochondria AND human"),
    ("OAS1_rs10774671_splicing", "OAS1 AND rs10774671 AND splicing"),
    ("ORAI1_STIM1_SOCE", "ORAI1 AND STIM1 AND calcium"),
    ("GLP1R_Parkinson", "GLP1R AND Parkinson AND substantia nigra"),
    ("ESR2_neuroprotection", "ESR2 AND brain AND neuroprotection"),
    ("KLHL40_myopathy", "KLHL40 AND nemaline myopathy"),
]:
    try:
        d = fetch_json(f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={urllib.parse.quote(query)}&format=json&pageSize=5", timeout=15)
        res = (d.get("resultList") or {}).get("result", [])
        epmc_b[q_name] = {
            "hit_count": int(d.get("hitCount", 0)),
            "top_pmids": [x.get("pmid") for x in res if x.get("pmid")][:5],
            "top_years": [x.get("pubYear") for x in res if x.get("pubYear")][:5],
        }
    except Exception as e:
        epmc_b[q_name] = {"error": str(e)[:80]}
(CACHE / "europepmc_witnesses.json").write_text(json.dumps(epmc_b, indent=2), encoding="utf-8")
print(f"  Europe PMC witnesses fetched: {sum(1 for v in epmc_b.values() if 'hit_count' in v)}/8")
print("=== Stage 1 Complete ===")
