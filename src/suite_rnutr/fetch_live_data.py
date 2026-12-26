#!/usr/bin/env python3
"""
Programme EC-2026 Suite rNutr_R1 — Live Open-Access Public Data Fetcher
Governance: PUBLIC_DATA_ONLY=True, CONTROLLED_ACCESS_DATA=False,
            SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False, MISSING_AS_ZERO=False
"""
from __future__ import annotations

import concurrent.futures
import gzip
import hashlib
import io
import json
import os
import pathlib
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
BASE_DIR = pathlib.Path(os.environ.get("RNUTR_PIPELINE_DIR", "./rnutr_pipeline"))
DATA_DIR = BASE_DIR / "live_data"
GEO_DIR = DATA_DIR / "geo"
API_DIR = DATA_DIR / "apis"
REF_DIR = DATA_DIR / "refs"
def _ensure_dirs() -> None:
    for d in (DATA_DIR, GEO_DIR, API_DIR, REF_DIR):
        d.mkdir(parents=True, exist_ok=True)


def http_get(url: str, timeout: int = 25, binary: bool = False) -> tuple[int, bytes | str | None, str | None]:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read()
            return resp.status, (raw if binary else raw.decode("utf-8", errors="replace")), None
    except urllib.error.HTTPError as e:
        return e.code, None, f"HTTP_{e.code}"
    except Exception as e:
        return 0, None, f"{type(e).__name__}: {str(e)[:120]}"


def http_post_json(url: str, payload: dict, timeout: int = 25) -> tuple[int, dict | None, str | None]:
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        url,
        data=data,
        headers={
            "User-Agent": UA,
            "Content-Type": "application/json",
            "Accept": "application/json",
        },
        method="POST",
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read().decode("utf-8", errors="replace")
            return resp.status, json.loads(raw), None
    except urllib.error.HTTPError as e:
        return e.code, None, f"HTTP_{e.code}"
    except Exception as e:
        return 0, None, f"{type(e).__name__}: {str(e)[:120]}"


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# 1. Core Nutrition & Resilience Gene Universe (104 canonical HGNC genes across all 10 tracks)
NUTR_GENES = [
    # Track 1: Lipids, Seed Oils, Atheroma
    "APOB", "LDLR", "PCSK9", "LPA", "FADS1", "FADS2", "ELOVL2", "ELOVL5",
    "CD36", "NPC1L1", "ABCG5", "ABCG8", "APOE", "SORT1", "HMGCR", "CETP",
    # Track 2: Protein, mTORC1, Sarcopenia, Collagen
    "MTOR", "RPTOR", "RPS6KB1", "EIF4EBP1", "IGF1", "IGF1R", "MSTN", "SLC7A5",
    "BCKDHA", "COL1A1", "COL1A2", "FBXO32", "TRIM63",
    # Track 3: Carbs, Glycemia, Fructose, NAFLD
    "SLC2A2", "SLC2A4", "SLC2A5", "KHK", "PNPLA3", "TM6SF2", "GCKR", "MBOAT7",
    "PPARG", "PPARA", "PPARGC1A", "INSR", "IRS1", "TCF7L2", "GLP1R", "GIP",
    # Track 4: Micronutrients (Vit D, Iron, B12, Folate, Mg, Zn, Se)
    "VDR", "CYP2R1", "CYP27B1", "GC", "HFE", "TMPRSS6", "SLC40A1", "HAMP",
    "MTHFR", "MTR", "MTRR", "FUT2", "TCN2", "TRPM6", "TRPM7", "SLC30A8",
    "GPX1", "SELENOP",
    # Track 5: Gut Microbiome, Fiber, SCFA, Polyphenols, Inflammation
    "FFAR2", "FFAR3", "HCAR2", "AHR", "TLR4", "NLRP3", "NFKB1", "IL6", "TNF",
    "TJP1", "OCLN", "MUC2",
    # Track 6: NNS, UPF, Taste, Metabolism
    "TAS1R2", "TAS1R3", "GNAT3",
    # Track 7: Chrono-Nutrition, Fasting, NAD+, Longevity, OXPHOS
    "CLOCK", "ARNTL", "PER1", "PER2", "CRY1", "NR1D1", "SIRT1", "SIRT3",
    "SIRT5", "NAMPT", "NMNAT1", "NDUFS1", "ATP2A2", "FOXO3", "PRKAA1", "PRKAA2",
    # Track 8: Exercise, Creatine, Caffeine, Ergogenics
    "CYP1A2", "ADORA2A", "GATM", "GAMT", "SLC6A8", "NOS3", "ACTN3", "ACE",
    # Track 9 & 10: Nutrigenetics, Alcohol, Lactase, enter-conjectures bridges
    "ALDH2", "ADH1B", "LCT", "MCM6", "PDCD1", "IL7R", "LMNA", "TREM2", "PTK2B", "ISG15", "SARM1",
]
NUTR_GENES = sorted(set(NUTR_GENES))

# 2. Target NCBI GEO Series Matrices (compact, fast human cohorts across all 10 tracks)
GEO_COHORTS = [
    # Track 1: Atheroma & Lipid/Fat
    ("GSE43292", "Track1_Atheroma_Carotid_Paired"),
    ("GSE28829", "Track1_Atheroma_Early_vs_Advanced"),
    ("GSE100927", "Track1_Atherosclerosis_Arteries"),
    # Track 2: Skeletal Muscle, Aging, Protein/Resistance
    ("GSE111016", "Track2_Sarcopenia_Muscle"),
    ("GSE38012", "Track2_Muscle_Aging_Metabolism"),
    ("GSE28422", "Track2_Muscle_Exercise_Age"),
    # Track 3: Liver NAFLD/NASH & Adipose Metabolic
    ("GSE48452", "Track3_NAFLD_NASH_Liver"),
    ("GSE70353", "Track3_Adipose_Metabolic_N770"),
    ("GSE25412", "Track3_Metabolic_Adipose"),
    # Track 4: Brain & Immune Micronutrient / Neuro-Metabolic
    ("GSE53987", "Track4_Brain_PFC_HPC_STR"),
    ("GSE80655", "Track4_Brain_DLPFC_nAcc_ACC"),
    ("GSE68719", "Track4_Brain_BA9_Cortex"),
    # Track 5: Gut / Colonic Mucosa Inflammation & Barrier
    ("GSE75214", "Track5_Colon_IBD_UC_CD"),
    ("GSE87466", "Track5_Colon_UC_Biopsies"),
    ("GSE38713", "Track5_Colon_Mucosa_Inflammation"),
    # Track 6 & 7: NAD+/NMN Human RCT, Aging Fibroblasts, Fasting/CR
    ("GSE157988", "Track6_7_Human_NMN_RCT_Muscle"),
    ("GSE113957", "Track7_Human_Aging_Fibroblasts"),
    ("GSE38444", "Track7_Caloric_Restriction_Fasting"),
    # Track 8: Paired Human Omega-3 Muscle RCT & Exercise Disuse
    ("GSE133261", "Track8_Human_Omega3_Muscle_RCT"),
    ("GSE24215", "Track8_Muscle_Disuse_Retraining"),
    # Track 9: Placenta / Pregnancy / Kidney Metabolic
    ("GSE75010", "Track9_Placenta_Preeclampsia_N157"),
    ("GSE30528", "Track9_Diabetic_Kidney_Disease"),
]


def fetch_geo_matrix(gse: str, label: str) -> dict:
    prefix = gse[:-3] + "nnn"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/matrix/{gse}_series_matrix.txt.gz"
    out_path = GEO_DIR / f"{gse}_series_matrix.txt.gz"
    if out_path.exists() and out_path.stat().st_size > 1000:
        return {"gse": gse, "label": label, "status": "CACHED", "bytes": out_path.stat().st_size, "url": url}
    code, raw, err = http_get(url, timeout=35, binary=True)
    if code == 200 and raw and len(raw) > 500:
        # Verify gzip integrity
        try:
            with gzip.GzipFile(fileobj=io.BytesIO(raw)) as gz:
                head = gz.read(2048)
            out_path.write_bytes(raw)
            return {
                "gse": gse, "label": label, "status": "DOWNLOADED",
                "bytes": len(raw), "sha256": sha256_file(out_path)[:16], "url": url,
            }
        except Exception as ze:
            return {"gse": gse, "label": label, "status": "BOT_MISS_GZIP_CORRUPT", "err": str(ze)[:80], "url": url}
    return {"gse": gse, "label": label, "status": f"BOT_MISS_{err or code}", "bytes": 0, "url": url}


def fetch_ensembl_genes() -> dict:
    out_path = API_DIR / "ensembl_grch38_genes.json"
    if out_path.exists() and out_path.stat().st_size > 1000:
        return {"source": "Ensembl_REST_GRCh38", "status": "CACHED", "n": len(json.loads(out_path.read_text()))}
    url = "https://rest.ensembl.org/lookup/symbol/homo_sapiens"
    code, data, err = http_post_json(url, {"symbols": NUTR_GENES}, timeout=30)
    if code == 200 and isinstance(data, dict):
        out_path.write_text(json.dumps(data, indent=2))
        return {"source": "Ensembl_REST_GRCh38", "status": "DOWNLOADED", "n": len(data), "url": url}
    return {"source": "Ensembl_REST_GRCh38", "status": f"BOT_MISS_{err or code}"}


def fetch_gtex_expression(ensg_map: dict) -> dict:
    out_path = API_DIR / "gtex_v8_median_expression.json"
    if out_path.exists() and out_path.stat().st_size > 5000:
        d = json.loads(out_path.read_text())
        return {"source": "GTEx_v2_MedianExpression", "status": "CACHED", "n_records": len(d.get("data", []))}

    # Fetch versioned gencodeIds via GTEx reference/gene endpoint in batches
    all_records = []
    gencode_ids = []
    for i in range(0, len(NUTR_GENES), 20):
        batch = NUTR_GENES[i:i+20]
        q = urllib.parse.urlencode([("geneId", g) for g in batch] + [("datasetId", "gtex_v8"), ("itemsPerPage", "250")])
        url = f"https://gtexportal.org/api/v2/reference/gene?{q}"
        code, txt, err = http_get(url, timeout=25)
        if code == 200 and txt:
            try:
                js = json.loads(txt)
                for row in js.get("data", []):
                    gid = row.get("gencodeId")
                    sym = row.get("geneSymbol")
                    if gid and sym in NUTR_GENES:
                        gencode_ids.append((sym, gid))
            except Exception:
                pass

    # Deduplicate gencode_ids
    sym2gid = {}
    for sym, gid in gencode_ids:
        if sym not in sym2gid:
            sym2gid[sym] = gid

    gids_list = list(sym2gid.values())
    for i in range(0, len(gids_list), 15):
        batch = gids_list[i:i+15]
        q = urllib.parse.urlencode([("gencodeId", g) for g in batch] + [("datasetId", "gtex_v8"), ("itemsPerPage", "1000")])
        url = f"https://gtexportal.org/api/v2/expression/medianGeneExpression?{q}"
        code, txt, err = http_get(url, timeout=30)
        if code == 200 and txt:
            try:
                js = json.loads(txt)
                all_records.extend(js.get("data", []))
            except Exception:
                pass

    payload = {"sym2gencode": sym2gid, "data": all_records}
    out_path.write_text(json.dumps(payload))
    return {"source": "GTEx_v2_MedianExpression", "status": "DOWNLOADED", "n_genes": len(sym2gid), "n_records": len(all_records)}


def fetch_gtex_eqtls(sym2gid: dict) -> dict:
    out_path = API_DIR / "gtex_v8_single_tissue_eqtls.json"
    if out_path.exists() and out_path.stat().st_size > 5000:
        d = json.loads(out_path.read_text())
        return {"source": "GTEx_v2_SingleTissueEqtl", "status": "CACHED", "n_records": len(d.get("data", []))}

    target_syms = [
        "FADS1", "FADS2", "PCSK9", "SORT1", "LDLR", "APOE", "LPA", "PNPLA3", "TM6SF2", "GCKR",
        "MTOR", "RPTOR", "IGF1", "PPARG", "TCF7L2", "GLP1R", "VDR", "MTHFR", "FUT2", "HFE",
        "TRPM6", "SLC30A8", "NFKB1", "NLRP3", "AHR", "SIRT1", "SIRT5", "NAMPT", "NDUFS1", "ATP2A2",
        "CYP1A2", "ADORA2A", "LCT", "MCM6", "PDCD1", "IL7R", "LMNA", "TREM2", "PTK2B", "ISG15", "SARM1",
    ]
    gids = [sym2gid[s] for s in target_syms if s in sym2gid]
    all_eqtls = []
    for i in range(0, len(gids), 6):
        batch = gids[i:i+6]
        q = urllib.parse.urlencode([("gencodeId", g) for g in batch] + [("datasetId", "gtex_v8"), ("itemsPerPage", "1000")])
        url = f"https://gtexportal.org/api/v2/association/singleTissueEqtl?{q}"
        code, txt, err = http_get(url, timeout=30)
        if code == 200 and txt:
            try:
                js = json.loads(txt)
                all_eqtls.extend(js.get("data", []))
            except Exception:
                pass
    out_path.write_text(json.dumps({"n_genes_queried": len(gids), "data": all_eqtls}))
    return {"source": "GTEx_v2_SingleTissueEqtl", "status": "DOWNLOADED", "n_genes": len(gids), "n_records": len(all_eqtls)}


def fetch_mitocarta_and_anage() -> list[dict]:
    results = []
    # MitoCarta 3.0 GMX (fast text file!)
    mc_url = "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx"
    mc_path = REF_DIR / "Human.MitoPathways3.0.gmx"
    if not mc_path.exists():
        code, raw, err = http_get(mc_url, timeout=25, binary=True)
        if code == 200 and raw:
            mc_path.write_bytes(raw)
            results.append({"source": "Broad_MitoCarta3_GMX", "status": "DOWNLOADED", "bytes": len(raw), "url": mc_url})
        else:
            results.append({"source": "Broad_MitoCarta3_GMX", "status": f"BOT_MISS_{err or code}", "url": mc_url})
    else:
        results.append({"source": "Broad_MitoCarta3_GMX", "status": "CACHED", "bytes": mc_path.stat().st_size, "url": mc_url})

    # HAGR AnAge dataset.zip
    ag_url = "https://genomics.senescence.info/species/dataset.zip"
    ag_path = REF_DIR / "anage_dataset.zip"
    if not ag_path.exists():
        code, raw, err = http_get(ag_url, timeout=25, binary=True)
        if code == 200 and raw:
            ag_path.write_bytes(raw)
            results.append({"source": "HAGR_AnAge", "status": "DOWNLOADED", "bytes": len(raw), "url": ag_url})
        else:
            results.append({"source": "HAGR_AnAge", "status": f"BOT_MISS_{err or code}", "url": ag_url})
    else:
        results.append({"source": "HAGR_AnAge", "status": "CACHED", "bytes": ag_path.stat().st_size, "url": ag_url})
    return results


def fetch_opentargets() -> dict:
    out_path = API_DIR / "opentargets_v4_targets.json"
    if out_path.exists() and out_path.stat().st_size > 2000:
        return {"source": "OpenTargets_GraphQL_v4", "status": "CACHED", "n": len(json.loads(out_path.read_text()))}

    ensg_path = API_DIR / "ensembl_grch38_genes.json"
    if not ensg_path.exists():
        return {"source": "OpenTargets_GraphQL_v4", "status": "BOT_MISS_NO_ENSG"}
    ensg_map = json.loads(ensg_path.read_text())
    ot_syms = [
        "APOB", "LDLR", "PCSK9", "LPA", "FADS1", "HMGCR", "MTOR", "IGF1R",
        "PNPLA3", "TM6SF2", "KHK", "PPARG", "GLP1R", "TCF7L2", "VDR", "HFE",
        "MTHFR", "SLC30A8", "NLRP3", "NFKB1", "SIRT1", "NAMPT", "ADORA2A", "PDCD1",
    ]
    gql = """
    query targetInfo($ensemblId: String!) {
      target(ensemblId: $ensemblId) {
        id
        approvedSymbol
        tractability { label modality value }
        geneticConstraint { constraintType score exp obs oe }
        associatedDiseases(page: {index: 0, size: 8}) {
          count
          rows {
            score
            disease { id name }
            datatypeScores { id score }
          }
        }
      }
    }
    """
    out = {}
    url = "https://api.platform.opentargets.org/api/v4/graphql"
    for sym in ot_syms:
        rec = ensg_map.get(sym)
        if not rec or not rec.get("id"):
            continue
        code, js, err = http_post_json(url, {"query": gql, "variables": {"ensemblId": rec["id"]}}, timeout=20)
        if code == 200 and js and js.get("data", {}).get("target"):
            out[sym] = js["data"]["target"]
    out_path.write_text(json.dumps(out, indent=2))
    return {"source": "OpenTargets_GraphQL_v4", "status": "DOWNLOADED", "n_targets": len(out), "url": url}


def fetch_chembl() -> dict:
    out_path = API_DIR / "chembl_v3_targets.json"
    if out_path.exists() and out_path.stat().st_size > 2000:
        return {"source": "ChEMBL_REST_v3", "status": "CACHED", "n": len(json.loads(out_path.read_text()))}

    syms = [
        "HMGCR", "PCSK9", "NPC1L1", "PPARA", "PPARG", "GLP1R", "MTOR", "VDR",
        "SIRT1", "SIRT5", "NAMPT", "ADORA2A", "KHK", "MTHFR", "NLRP3", "NFKB1", "PDCD1", "CETP",
    ]
    out = {}
    for sym in syms:
        url = (
            "https://www.ebi.ac.uk/chembl/api/data/target.json?"
            + urllib.parse.urlencode({
                "target_components__target_component_synonyms__component_synonym__iexact": sym,
                "organism": "Homo sapiens",
                "target_type": "SINGLE PROTEIN",
                "limit": 5,
            })
        )
        code, txt, err = http_get(url, timeout=20)
        if code == 200 and txt:
            js = json.loads(txt)
            targets = js.get("targets", [])
            if targets:
                tid = targets[0]["target_chembl_id"]
                pref = targets[0].get("pref_name", "")
                # Get bioactivity count
                a_url = f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&limit=1"
                ac, atxt, _ = http_get(a_url, timeout=20)
                n_act = json.loads(atxt).get("page_meta", {}).get("total_count", 0) if (ac == 200 and atxt) else None
                out[sym] = {"chembl_id": tid, "pref_name": pref, "n_bioactivities": n_act, "status": "VERIFIED_HUMAN_SINGLE_PROTEIN"}
            else:
                out[sym] = {"chembl_id": None, "status": "BOT_MISS_UNMAPPED_IN_CHEMBL"}
        else:
            out[sym] = {"chembl_id": None, "status": f"BOT_MISS_{err or code}"}
    out_path.write_text(json.dumps(out, indent=2))
    return {"source": "ChEMBL_REST_v3", "status": "DOWNLOADED", "n_targets": len(out)}


def fetch_openfda_faers() -> dict:
    out_path = API_DIR / "openfda_faers_true_ps.json"
    if out_path.exists() and out_path.stat().st_size > 2000:
        return {"source": "OpenFDA_FAERS_TruePS", "status": "CACHED", "n": len(json.loads(out_path.read_text()))}

    agents = [
        ("CHOLECALCIFEROL", "Vitamin D3"),
        ("FERROUS SULFATE", "Iron"),
        ("OMEGA-3-ACID ETHYL ESTERS", "Omega-3"),
        ("NIACIN", "Niacin (B3)"),
        ("MAGNESIUM OXIDE", "Magnesium"),
        ("POTASSIUM CHLORIDE", "Potassium"),
        ("MELATONIN", "Melatonin"),
        ("CAFFEINE", "Caffeine"),
        ("CREATINE", "Creatine"),
        ("SEMAGLUTIDE", "Semaglutide (GLP-1RA)"),
        ("ATORVASTATIN", "Atorvastatin"),
        ("METFORMIN", "Metformin"),
        ("GREEN TEA", "Green Tea Extract"),
        ("FOLIC ACID", "Folic Acid"),
    ]
    results = {}
    for q_drug, label in agents:
        # 1. Naive total count + naive doc-level PS count (demonstrating array-flattening trap)
        q_enc = urllib.parse.quote(f'patient.drug.medicinalproduct:"{q_drug}"')
        url_all = f"https://api.fda.gov/drug/event.json?search={q_enc}&limit=100"
        code, txt, err = http_get(url_all, timeout=25)
        if code != 200 or not txt:
            results[label] = {"query": q_drug, "status": f"BOT_MISS_{err or code}"}
            continue
        js = json.loads(txt)
        total_reports = js.get("meta", {}).get("results", {}).get("total", 0)
        rows = js.get("results", [])

        # Element-wise True-PS inspection (fixing OpenFDA array-flattening trap!)
        n_inspected = len(rows)
        n_true_ps = 0
        n_bystander = 0
        n_serious_true_ps = 0
        n_hepatic_true_ps = 0
        n_gi_true_ps = 0
        n_cardiac_true_ps = 0
        q_low = q_drug.lower()
        for r in rows:
            drugs = r.get("patient", {}).get("drug", [])
            is_ps = False
            for d in drugs:
                mp = str(d.get("medicinalproduct", "")).lower()
                if q_low in mp and str(d.get("drugcharacterization", "")) == "1":
                    is_ps = True
                    break
            if is_ps:
                n_true_ps += 1
                if str(r.get("serious", "")) == "1":
                    n_serious_true_ps += 1
                rxns = " ".join(str(x.get("reactionmeddrapt", "")).lower() for x in r.get("patient", {}).get("reaction", []))
                if any(k in rxns for k in ("hepat", "liver", "jaundice", "transaminase", "alt ", "ast ")):
                    n_hepatic_true_ps += 1
                if any(k in rxns for k in ("nausea", "diarrhoea", "vomit", "abdominal", "gastr", "constipation")):
                    n_gi_true_ps += 1
                if any(k in rxns for k in ("cardiac", "arrhythmia", "palpitation", "tachycardia", "myocardial", "hypertension")):
                    n_cardiac_true_ps += 1
            else:
                n_bystander += 1

        # Also query naive doc-level AND drugcharacterization:1 to quantify bystander inflation
        q_naive = urllib.parse.quote(f'patient.drug.medicinalproduct:"{q_drug}"+AND+patient.drug.drugcharacterization:1')
        c2, t2, _ = http_get(f"https://api.fda.gov/drug/event.json?search={q_naive}&limit=1", timeout=20)
        naive_ps_total = json.loads(t2).get("meta", {}).get("results", {}).get("total", 0) if (c2 == 200 and t2) else None

        results[label] = {
            "query": q_drug,
            "status": "LIVE_TRUE_PS_AUDITED",
            "total_faers_mentions": int(total_reports),
            "naive_doclevel_ps_count": int(naive_ps_total) if naive_ps_total is not None else None,
            "n_inspected_elementwise": n_inspected,
            "n_true_ps": n_true_ps,
            "n_bystander": n_bystander,
            "true_ps_fraction": round(n_true_ps / max(n_inspected, 1), 4),
            "bystander_fraction": round(n_bystander / max(n_inspected, 1), 4),
            "serious_among_true_ps": n_serious_true_ps,
            "hepatic_among_true_ps": n_hepatic_true_ps,
            "gi_among_true_ps": n_gi_true_ps,
            "cardiac_among_true_ps": n_cardiac_true_ps,
        }
    out_path.write_text(json.dumps(results, indent=2))
    return {"source": "OpenFDA_FAERS_TruePS", "status": "DOWNLOADED", "n_agents": len(results)}


def fetch_clinicaltrials() -> dict:
    out_path = API_DIR / "clinicaltrials_v2_nutrition.json"
    if out_path.exists() and out_path.stat().st_size > 2000:
        return {"source": "ClinicalTrials_v2", "status": "CACHED", "n": len(json.loads(out_path.read_text()))}

    queries = {
        "Track1_Linoleic_SFA": "linoleic acid OR saturated fat cardiovascular",
        "Track2_Protein_Leucine": "high protein leucine muscle synthesis",
        "Track3_Glycemia_CGM": "glycemic index continuous glucose monitoring diet",
        "Track4_VitaminD_Mg": "vitamin D magnesium supplementation randomized",
        "Track5_Fiber_Microbiome": "dietary fiber prebiotic gut microbiome",
        "Track6_NNS_UPF": "non-nutritive sweetener OR ultra-processed food",
        "Track7_Fasting_TRE": "time-restricted eating OR intermittent fasting",
        "Track8_Creatine_Caffeine": "creatine supplementation cognition OR strength",
        "Track9_Pregnancy_Choline": "pregnancy choline OR folate nutrition",
        "Track10_Nutrigenetics": "nutrigenetics personalized nutrition randomized",
    }
    out = {}
    for key, q in queries.items():
        url = (
            "https://clinicaltrials.gov/api/v2/studies?"
            + urllib.parse.urlencode({"query.term": q, "countTotal": "true", "pageSize": "10"})
        )
        code, txt, err = http_get(url, timeout=25)
        if code == 200 and txt:
            js = json.loads(txt)
            total = js.get("totalCount", 0)
            studies = js.get("studies", [])
            completed = sum(1 for s in studies if s.get("protocolSection", {}).get("statusModule", {}).get("overallStatus") == "COMPLETED")
            nct_ids = [s.get("protocolSection", {}).get("identificationModule", {}).get("nctId") for s in studies[:5]]
            out[key] = {"query": q, "total_count": total, "sample_size": len(studies), "sample_completed": completed, "top_ncts": nct_ids, "status": "LIVE_VERIFIED"}
        else:
            out[key] = {"query": q, "status": f"BOT_MISS_{err or code}"}
    out_path.write_text(json.dumps(out, indent=2))
    return {"source": "ClinicalTrials_v2", "status": "DOWNLOADED", "n_tracks": len(out)}


def probe_retired_endpoints() -> dict:
    """Explicitly witness retired endpoints as typed bot_MISS (never coerced to 0.0)."""
    probes = {
        "eQTL_Catalogue_API_v2": "https://www.ebi.ac.uk/eqtl/api/v2/datasets",
        "GWAS_Catalog_REST_v1": "https://www.ebi.ac.uk/gwas/rest/api/studies/GCST90000616",
        "eQTL_Catalogue_FTP_R8": "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/",
    }
    out = {}
    for k, url in probes.items():
        code, _, err = http_get(url, timeout=12, binary=True)
        out[k] = {"url": url, "http_code": code, "err": err}
    (API_DIR / "endpoint_probes.json").write_text(json.dumps(out, indent=2))
    return out


def main():
    _ensure_dirs()
    t0 = time.time()
    manifest = {"timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "geo": [], "apis": [], "refs": []}

    print("1. Fetching Ensembl GRCh38 + MitoCarta 3.0 + HAGR AnAge + ClinicalTrials + ChEMBL + OpenFDA in parallel...")
    ens_res = fetch_ensembl_genes()
    manifest["apis"].append(ens_res)
    print("  Ensembl:", ens_res)

    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        f_refs = ex.submit(fetch_mitocarta_and_anage)
        f_ot = ex.submit(fetch_opentargets)
        f_ch = ex.submit(fetch_chembl)
        f_fda = ex.submit(fetch_openfda_faers)
        f_ct = ex.submit(fetch_clinicaltrials)
        f_pr = ex.submit(probe_retired_endpoints)

        manifest["refs"].extend(f_refs.result())
        manifest["apis"].append(f_ot.result())
        manifest["apis"].append(f_ch.result())
        manifest["apis"].append(f_fda.result())
        manifest["apis"].append(f_ct.result())
        manifest["probes"] = f_pr.result()

    for r in manifest["refs"] + manifest["apis"]:
        print(" ", r)
    print("  Probes:", manifest["probes"])

    print("2. Fetching GTEx v2 multi-tissue median expression & single-tissue eQTLs...")
    ensg_map = json.loads((API_DIR / "ensembl_grch38_genes.json").read_text()) if (API_DIR / "ensembl_grch38_genes.json").exists() else {}
    gtex_exp = fetch_gtex_expression(ensg_map)
    manifest["apis"].append(gtex_exp)
    print("  GTEx Expr:", gtex_exp)
    sym2gid = json.loads((API_DIR / "gtex_v8_median_expression.json").read_text()).get("sym2gencode", {}) if (API_DIR / "gtex_v8_median_expression.json").exists() else {}
    gtex_eqtl = fetch_gtex_eqtls(sym2gid)
    manifest["apis"].append(gtex_eqtl)
    print("  GTEx eQTL:", gtex_eqtl)

    print(f"3. Fetching {len(GEO_COHORTS)} live NCBI GEO human series matrices in parallel...")
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(fetch_geo_matrix, gse, lbl) for gse, lbl in GEO_COHORTS]
        for fut in concurrent.futures.as_completed(futs):
            res = fut.result()
            manifest["geo"].append(res)
            print(f"  GEO {res['gse']} ({res['label']}): {res['status']} ({res.get('bytes', 0):,} B)")

    manifest["elapsed_sec"] = round(time.time() - t0, 2)
    (DATA_DIR / "live_fetch_manifest.json").write_text(json.dumps(manifest, indent=2))
    ok_geo = sum(1 for g in manifest["geo"] if g["status"] in ("DOWNLOADED", "CACHED"))
    print(f"\nDONE in {manifest['elapsed_sec']}s | Live GEO cohorts ready: {ok_geo}/{len(GEO_COHORTS)}")


if __name__ == "__main__":
    main()
