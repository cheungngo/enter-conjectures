#!/usr/bin/env python3
"""
Stage 1: Live Public Data Fetcher for Programme EC-2026 Suites CONN08-CONN15.
100% open-access public endpoints. Zero synthetic biological observations.
"""
import concurrent.futures
import gzip
import json
import os
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

CACHE_DIR = Path(os.environ.get("CONN08_15_WORKDIR", "results/CONN08_CONN15"))
CACHE_DIR.mkdir(parents=True, exist_ok=True)
UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

CORE_GENES = [
    # CONN08
    "SLC7A11", "CD40", "NDUFS1", "FOXRED2", "NFKB1", "TXNDC16",
    # CONN09 (CGR-v2 & NVU/ER-Ca2+)
    "STIM1", "NUP153", "SLC12A5", "MAPK3", "GRIN1", "GRIN2A", "GRIA1", "ADORA1", "ADORA2A", "ADK", "NT5E",
    # CONN10 (Polyamine-SIRT5-PDCD1)
    "SIRT5", "EIF5A", "ODC1", "DHPS", "DOHH", "PDCD1", "CD274",
    # CONN11 (Senescence-Quiescence-DNA Repair)
    "LMNA", "NAMPT", "ATP2A2", "BRCA1", "BARD1", "CDKN1B", "FOXO3", "PARP1", "OGG1", "MKI67", "TOP2A",
    # CONN12 (Splicing & OAS-RNaseL-RTCB)
    "SRL", "MAPT", "BIN1", "OAS1", "STMN2", "UNC13A", "C9orf72", "RNASEL", "RTCB", "ISG15", "IL7R",
    # CONN13 (Vascular-Endothelial 7q22.3)
    "ORAI1", "CCDC71L", "PRKAR2B", "PIK3CG", "PECAM1", "CLDN5", "MYH11", "C1QA",
    # CONN14 (Sex / XCI / ESR2 / LIMD1)
    "ESR1", "ESR2", "LIMD1", "KDM6A", "KDM5C", "DDX3X", "XIST",
    # CONN15 (KM_MISSING & Boundaries)
    "ATP5F1B", "ATP2A1", "CD28", "GLP1R", "GPR139", "LINC03112", "HDAC1", "ABAT", "PDE4C", "IL1RL1",
    # E3 Ligases for CONN12vD (EMOL06 x CONN07A)
    "CRBN", "VHL", "KLHL40", "TRIM63", "FBXO32",
]
CORE_GENES = list(dict.fromkeys(CORE_GENES))

def http_get_json(url, data=None, headers=None, timeout=20, retries=2):
    h = {"User-Agent": UA}
    if headers:
        h.update(headers)
    for attempt in range(retries + 1):
        try:
            req = urllib.request.Request(url, data=data, headers=h)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8", errors="replace"))
        except Exception as e:
            if attempt == retries:
                return {"_error": str(e), "_url": url}
            time.sleep(0.5 * (attempt + 1))

def http_download(url, dest: Path, timeout=45):
    if dest.exists() and dest.stat().st_size > 0:
        return {"status": "cached", "bytes": dest.stat().st_size, "path": str(dest)}
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            data = r.read()
        dest.write_bytes(data)
        return {"status": "downloaded", "bytes": len(data), "path": str(dest)}
    except Exception as e:
        return {"status": "error", "error": str(e), "url": url}

def fetch_enter_connections():
    kg_dir = CACHE_DIR / "enter_connections"
    kg_dir.mkdir(exist_ok=True)
    base = "https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/connections/knowledge/"
    files = [
        "provenance.json", "graph_summary.json", "connections_summary.json",
        "contradictions_summary.json", "hypotheses_summary.json", "insights_summary.json",
        "kis_validation_report.json", "hypotheses.jsonl", "insights.jsonl",
        "contradictions.jsonl", "connections.jsonl", "missingness.jsonl", "studies.jsonl",
    ]
    out = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(http_download, base + fn, kg_dir / fn): fn for fn in files}
        for fut in concurrent.futures.as_completed(futs):
            out[futs[fut]] = fut.result()
    return out

def fetch_mitocarta():
    dest = CACHE_DIR / "Human.MitoPathways3.0.gmx"
    return http_download(
        "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx",
        dest,
    )

def fetch_gtex_gene_bundle(symbol):
    # Handle legacy GENCODE v26 alias ATP5F1B -> ATP5B if needed
    query_sym = symbol
    ref = http_get_json(f"https://gtexportal.org/api/v2/reference/gene?geneId={urllib.parse.quote(query_sym)}")
    data = ref.get("data", []) if isinstance(ref, dict) else []
    if not data and symbol == "ATP5F1B":
        ref = http_get_json("https://gtexportal.org/api/v2/reference/gene?geneId=ATP5B")
        data = ref.get("data", []) if isinstance(ref, dict) else []
    if not data:
        return {"symbol": symbol, "bot_miss": "GTEX_GENE_NOT_FOUND"}
    # pick exact match if present
    rec = next((d for d in data if d.get("geneSymbolUpper") == symbol.upper()), data[0])
    gid = rec["gencodeId"]
    ensg = gid.split(".")[0]
    med = http_get_json(f"https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId={urllib.parse.quote(gid)}&datasetId=gtex_v8")
    eqtl = http_get_json(f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={urllib.parse.quote(gid)}&datasetId=gtex_v8&itemsPerPage=250")
    sqtl = http_get_json(f"https://gtexportal.org/api/v2/association/singleTissueSqtl?gencodeId={urllib.parse.quote(gid)}&datasetId=gtex_v8&itemsPerPage=250")
    return {
        "symbol": symbol,
        "gencodeId": gid,
        "ensemblId": ensg,
        "chromosome": rec.get("chromosome"),
        "start": rec.get("start"),
        "end": rec.get("end"),
        "geneType": rec.get("geneType"),
        "median_expr": med.get("data", []) if isinstance(med, dict) else [],
        "eqtls": eqtl.get("data", []) if isinstance(eqtl, dict) else [],
        "sqtls": sqtl.get("data", []) if isinstance(sqtl, dict) else [],
    }

def fetch_hpa_gene(symbol, ensg):
    if not ensg:
        return {"symbol": symbol, "bot_miss": "NO_ENSEMBL_ID"}
    res = http_get_json(f"https://www.proteinatlas.org/{ensg}.json", timeout=15)
    if "_error" in res:
        return {"symbol": symbol, "ensemblId": ensg, "bot_miss": res["_error"]}
    keep = {
        "symbol": symbol,
        "ensemblId": ensg,
        "Gene": res.get("Gene"),
        "Protein class": res.get("Protein class"),
        "Subcellular location": res.get("Subcellular location"),
        "RNA tissue specificity": res.get("RNA tissue specificity"),
        "RNA tissue distribution": res.get("RNA tissue distribution"),
        "RNA tissue specificity score": res.get("RNA tissue specificity score"),
        "RNA single cell type specificity": res.get("RNA single cell type specificity"),
        "RNA brain regional specificity": res.get("RNA brain regional specificity"),
        "RNA tissue specific nTPM": res.get("RNA tissue specific nTPM"),
        "RNA single cell type specific nTPM": res.get("RNA single cell type specific nTPM"),
        "RNA brain regional specific nTPM": res.get("RNA brain regional specific nTPM"),
        "RNA cancer specificity": res.get("RNA cancer specificity"),
        "Antibody": len(res.get("Antibody", [])) if isinstance(res.get("Antibody"), list) else 0,
    }
    return keep

def fetch_opentargets_gene(symbol, ensg):
    if not ensg:
        return {"symbol": symbol, "bot_miss": "NO_ENSEMBL_ID"}
    q = """
    query($id: String!) {
      target(ensemblId: $id) {
        id
        approvedSymbol
        biotype
        tractability { label modality value }
        safetyLiabilities { event biosamples { tissueLabel } effects { direction dosing } }
        associatedDiseases(page: {index: 0, size: 15}) {
          count
          rows {
            score
            disease { id name }
            datatypeScores { id score }
          }
        }
        knownDrugs(size: 15) {
          uniqueDrugs
          rows { drug { id name maximumClinicalTrialPhase } mechanismOfAction disease { name } phase }
        }
      }
    }
    """
    res = http_get_json(
        "https://api.platform.opentargets.org/api/v4/graphql",
        data=json.dumps({"query": q, "variables": {"id": ensg}}).encode(),
        headers={"Content-Type": "application/json"},
        timeout=20,
    )
    t = (res.get("data") or {}).get("target") if isinstance(res, dict) else None
    if not t:
        return {"symbol": symbol, "ensemblId": ensg, "bot_miss": res.get("_error", "OT_NOT_FOUND")}
    return {"symbol": symbol, "ensemblId": ensg, **t}

def fetch_faers_true_ps(drug_name, limit=100):
    # Fetch raw reports mentioning the drug, then perform STRICT element-wise True-PS attribution
    q = urllib.parse.quote(f'patient.drug.medicinalproduct:"{drug_name}"')
    url = f"https://api.fda.gov/drug/event.json?search={q}&limit={limit}"
    res = http_get_json(url, timeout=20)
    if "_error" in res:
        return {"drug": drug_name, "bot_miss": res["_error"]}
    total_reported = (res.get("meta") or {}).get("results", {}).get("total", 0)
    rows = res.get("results", [])
    true_ps = 0
    bystander = 0
    serious_true_ps = 0
    female_true_ps = 0
    male_true_ps = 0
    reactions_true_ps = {}
    reactions_naive = {}
    co_drugs_true_ps = {}
    dn_upper = drug_name.upper()
    for r in rows:
        drugs = (r.get("patient") or {}).get("drug") or []
        is_ps = False
        for d in drugs:
            mp = str(d.get("medicinalproduct", "")).upper()
            if dn_upper in mp and str(d.get("drugcharacterization", "")) == "1":
                is_ps = True
                break
        rxns = [str(x.get("reactionmeddrapt", "")).upper() for x in ((r.get("patient") or {}).get("reaction") or [])]
        for rx in rxns:
            reactions_naive[rx] = reactions_naive.get(rx, 0) + 1
        if is_ps:
            true_ps += 1
            if str(r.get("serious", "")) == "1":
                serious_true_ps += 1
            sex = str((r.get("patient") or {}).get("patientsex", ""))
            if sex == "2":
                female_true_ps += 1
            elif sex == "1":
                male_true_ps += 1
            for rx in rxns:
                reactions_true_ps[rx] = reactions_true_ps.get(rx, 0) + 1
            for d in drugs:
                mp = str(d.get("medicinalproduct", "")).upper()
                if mp and dn_upper not in mp:
                    co_drugs_true_ps[mp] = co_drugs_true_ps.get(mp, 0) + 1
        else:
            bystander += 1
    top_rxn = sorted(reactions_true_ps.items(), key=lambda x: -x[1])[:12]
    top_co = sorted(co_drugs_true_ps.items(), key=lambda x: -x[1])[:10]
    return {
        "drug": drug_name,
        "total_faers_mentions": total_reported,
        "sampled_reports": len(rows),
        "true_ps_count": true_ps,
        "bystander_count": bystander,
        "true_ps_rate": round(true_ps / len(rows), 4) if rows else None,
        "bystander_inflation_ratio": round(len(rows) / true_ps, 3) if true_ps > 0 else None,
        "serious_true_ps": serious_true_ps,
        "female_true_ps": female_true_ps,
        "male_true_ps": male_true_ps,
        "top_reactions_true_ps": top_rxn,
        "top_codrugs_true_ps": top_co,
    }

def fetch_ensembl_ld(rsid):
    out = {"rsid": rsid, "pops": {}}
    for pop in ["EUR", "EAS", "AFR"]:
        url = f"https://rest.ensembl.org/ld/human/{rsid}/1000GENOMES:phase_3:{pop}?r2=0.6"
        res = http_get_json(url, headers={"Accept": "application/json"}, timeout=15)
        if isinstance(res, list):
            r2s = [float(x["r2"]) for x in res if "r2" in x]
            out["pops"][pop] = {
                "n_proxies_r2_06": len(r2s),
                "n_proxies_r2_08": sum(1 for v in r2s if v >= 0.8),
                "max_r2": max(r2s) if r2s else 0.0,
                "mean_r2": round(sum(r2s) / len(r2s), 4) if r2s else 0.0,
            }
        else:
            out["pops"][pop] = {"bot_miss": res.get("_error", "LD_UNAVAILABLE") if isinstance(res, dict) else "ERR"}
    return out

def fetch_chembl_target(symbol):
    url = f"https://www.ebi.ac.uk/chembl/api/data/target.json?target_synonym__iexact={urllib.parse.quote(symbol)}&organism__iexact=Homo%20sapiens&limit=5"
    res = http_get_json(url, timeout=15)
    targets = res.get("targets", []) if isinstance(res, dict) else []
    if not targets:
        url2 = f"https://www.ebi.ac.uk/chembl/api/data/target/search.json?q={urllib.parse.quote(symbol)}&limit=5"
        res2 = http_get_json(url2, timeout=15)
        targets = [t for t in (res2.get("targets", []) if isinstance(res2, dict) else []) if t.get("organism") == "Homo sapiens"]
    if not targets:
        return {"symbol": symbol, "bot_miss": "CHEMBL_TARGET_NOT_FOUND"}
    tid = targets[0]["target_chembl_id"]
    act = http_get_json(f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&pchembl_value__gte=6&limit=50", timeout=15)
    acts = act.get("activities", []) if isinstance(act, dict) else []
    pvals = [float(a["pchembl_value"]) for a in acts if a.get("pchembl_value") is not None]
    mols = {}
    for a in acts:
        mc = a.get("molecule_chembl_id")
        if mc and mc not in mols:
            mols[mc] = {
                "pref_name": a.get("molecule_pref_name"),
                "pchembl": float(a["pchembl_value"]) if a.get("pchembl_value") else None,
                "smiles": a.get("canonical_smiles"),
                "standard_type": a.get("standard_type"),
            }
    return {
        "symbol": symbol,
        "target_chembl_id": tid,
        "pref_name": targets[0].get("pref_name"),
        "n_potent_activities_pchembl_ge_6": len(pvals),
        "max_pchembl": max(pvals) if pvals else None,
        "median_pchembl": round(sorted(pvals)[len(pvals)//2], 3) if pvals else None,
        "unique_potent_molecules": len(mols),
        "sample_molecules": list(mols.items())[:12],
    }

def list_geo_suppl_files(gse):
    prefix = gse[:-3] + "nnn"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/suppl/"
    try:
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        html = urllib.request.urlopen(req, timeout=12).read().decode("utf-8", errors="replace")
        files = sorted(set(re.findall(r'href="([^"/][^"]+)"', html)))
        return [f for f in files if not f.startswith("?") and f != "filelist.txt"]
    except Exception as e:
        return [f"ERR:{e}"]

def main():
    t0 = time.time()
    print("[1/8] Fetching enter-connections KG files...")
    ec_res = fetch_enter_connections()
    print("  enter-connections:", sum(1 for v in ec_res.values() if v.get("status") in ("cached", "downloaded")), "/", len(ec_res))

    print("[2/8] Fetching Broad MitoCarta 3.0...")
    mc_res = fetch_mitocarta()
    print("  MitoCarta 3.0:", mc_res)

    print(f"[3/8] Fetching GTEx v8/v2 API bundles for {len(CORE_GENES)} core genes...")
    gtex_path = CACHE_DIR / "gtex_bundles.json"
    if gtex_path.exists():
        gtex_bundles = json.loads(gtex_path.read_text())
    else:
        gtex_bundles = {}
        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
            futs = {ex.submit(fetch_gtex_gene_bundle, g): g for g in CORE_GENES}
            for fut in concurrent.futures.as_completed(futs):
                g = futs[fut]
                gtex_bundles[g] = fut.result()
        gtex_path.write_text(json.dumps(gtex_bundles))
    n_gtex_ok = sum(1 for v in gtex_bundles.values() if "ensemblId" in v)
    print(f"  GTEx resolved: {n_gtex_ok}/{len(CORE_GENES)} genes")

    print(f"[4/8] Fetching HPA v26.0 JSONs for {n_gtex_ok} genes...")
    hpa_path = CACHE_DIR / "hpa_bundles.json"
    if hpa_path.exists():
        hpa_bundles = json.loads(hpa_path.read_text())
    else:
        hpa_bundles = {}
        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
            futs = {ex.submit(fetch_hpa_gene, g, gtex_bundles[g].get("ensemblId")): g for g in CORE_GENES}
            for fut in concurrent.futures.as_completed(futs):
                hpa_bundles[futs[fut]] = fut.result()
        hpa_path.write_text(json.dumps(hpa_bundles))
    print("  HPA v26.0 OK:", sum(1 for v in hpa_bundles.values() if "Gene" in v and v["Gene"]))

    print(f"[5/8] Fetching Open Targets v4 GraphQL for {n_gtex_ok} genes...")
    ot_path = CACHE_DIR / "opentargets_bundles.json"
    if ot_path.exists():
        ot_bundles = json.loads(ot_path.read_text())
    else:
        ot_bundles = {}
        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
            futs = {ex.submit(fetch_opentargets_gene, g, gtex_bundles[g].get("ensemblId")): g for g in CORE_GENES}
            for fut in concurrent.futures.as_completed(futs):
                ot_bundles[futs[fut]] = fut.result()
        ot_path.write_text(json.dumps(ot_bundles))
    print("  Open Targets v4 OK:", sum(1 for v in ot_bundles.values() if "approvedSymbol" in v))

    print("[6/8] Fetching ChEMBL 37 bioactivity for key druggable targets...")
    chembl_targets = [
        "SLC7A11", "CD40", "NFKB1", "SIRT5", "ODC1", "PDCD1", "NAMPT", "ATP2A2",
        "ORAI1", "PRKAR2B", "ESR1", "ESR2", "GLP1R", "GPR139", "HDAC1", "ABAT",
        "PDE4C", "CRBN", "VHL", "GRIN1", "GRIN2A", "ADORA2A", "MAPK3", "PARP1",
    ]
    chembl_path = CACHE_DIR / "chembl_bundles.json"
    if chembl_path.exists():
        chembl_bundles = json.loads(chembl_path.read_text())
    else:
        chembl_bundles = {}
        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
            futs = {ex.submit(fetch_chembl_target, g): g for g in chembl_targets}
            for fut in concurrent.futures.as_completed(futs):
                chembl_bundles[futs[fut]] = fut.result()
        chembl_path.write_text(json.dumps(chembl_bundles))
    print("  ChEMBL 37 OK:", sum(1 for v in chembl_bundles.values() if "target_chembl_id" in v))

    print("[7/8] Fetching openFDA FAERS raw reports for element-wise True-PS audit...")
    faers_drugs = [
        # Negative control
        "LEVOTHYROXINE",
        # ICIs (CONN10)
        "PEMBROLIZUMAB", "NIVOLUMAB", "ATEZOLIZUMAB", "IPILIMUMAB",
        # Mitotoxins (EMOL06vX x CONN10)
        "DOXORUBICIN", "AMIODARONE", "VALPROIC ACID", "LINEZOLID",
        # Vascular/Botanical/Anti-inflammatory (CONN13)
        "QUERCETIN", "BERBERINE", "CURCUMIN", "COLCHICINE", "CANAKINUMAB",
        # Sex/Estrogen axis (CONN14)
        "TAMOXIFEN", "RALOXIFENE", "ANASTROZOLE",
        # CGR-v2 Pharmacological Anchors (CONN09)
        "MEMANTINE", "LITHIUM", "LAMOTRIGINE", "RILUZOLE", "ACETYLCYSTEINE",
    ]
    faers_path = CACHE_DIR / "faers_true_ps.json"
    if faers_path.exists():
        faers_bundles = json.loads(faers_path.read_text())
    else:
        faers_bundles = {}
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            futs = {ex.submit(fetch_faers_true_ps, d): d for d in faers_drugs}
            for fut in concurrent.futures.as_completed(futs):
                faers_bundles[futs[fut]] = fut.result()
        faers_path.write_text(json.dumps(faers_bundles))
    print("  openFDA FAERS OK:", sum(1 for v in faers_bundles.values() if "true_ps_count" in v))

    print("[8/8] Fetching 1000G Phase 3 EUR/EAS/AFR LD via Ensembl REST + GEO suppl inventory...")
    # Pick key canonical rsIDs + lead eQTL rsIDs from GTEx
    seed_rsids = ["rs10774671", "rs4760125", "rs7398511", "rs34942769"]
    for g in ["SRL", "MAPT", "BIN1", "NDUFS1", "FOXRED2", "CD40", "SLC7A11", "PRKAR2B", "CCDC71L", "LMNA", "ATP2A2", "STIM1", "NUP153", "SLC12A5", "GLP1R", "PDE4C", "IL1RL1", "ESR2", "LIMD1"]:
        eqs = gtex_bundles.get(g, {}).get("eqtls", [])
        if eqs:
            best = min(eqs, key=lambda x: float(x.get("pValue", 1.0)))
            rs = best.get("snpId")
            if rs and rs.startswith("rs") and rs not in seed_rsids:
                seed_rsids.append(rs)
    ld_path = CACHE_DIR / "ensembl_ld_3pop.json"
    if ld_path.exists():
        ld_bundles = json.loads(ld_path.read_text())
    else:
        ld_bundles = {}
        with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:
            futs = {ex.submit(fetch_ensembl_ld, rs): rs for rs in seed_rsids[:22]}
            for fut in concurrent.futures.as_completed(futs):
                ld_bundles[futs[fut]] = fut.result()
        ld_path.write_text(json.dumps(ld_bundles))
    print("  Ensembl 3-pop LD OK:", len(ld_bundles))

    geo_check = {}
    for gse in ["GSE278420", "GSE130727", "GSE121212", "GSE185263", "GSE155512", "GSE120575"]:
        geo_check[gse] = list_geo_suppl_files(gse)
    (CACHE_DIR / "geo_suppl_index.json").write_text(json.dumps(geo_check, indent=2))
    for k, v in geo_check.items():
        print(f"  GEO {k}: {v[:4]}")

    print(f"Stage 1 completed in {time.time() - t0:.1f}s.")

if __name__ == "__main__":
    main()
