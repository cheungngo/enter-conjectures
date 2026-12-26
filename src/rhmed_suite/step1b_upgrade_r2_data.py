import os, sys, json, time, urllib.request, urllib.parse
from concurrent.futures import ThreadPoolExecutor

CACHE_DIR = os.environ.get("RHMED_CACHE_DIR", str(os.path.join(os.getcwd(), "cache")))
UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

def http_get_json(url, timeout=25, retries=2):
    for attempt in range(retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8", errors="replace"))
        except Exception as e:
            if attempt == retries:
                return {"_error": str(e), "_url": url}
            time.sleep(0.5 * (attempt + 1))

def http_post_json(url, payload, timeout=30, retries=2):
    data = json.dumps(payload).encode("utf-8")
    for attempt in range(retries + 1):
        try:
            req = urllib.request.Request(
                url, data=data,
                headers={"User-Agent": UA, "Content-Type": "application/json", "Accept": "application/json"}
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8", errors="replace"))
        except Exception as e:
            if attempt == retries:
                return {"_error": str(e), "_url": url}
            time.sleep(0.6 * (attempt + 1))

gtex_ref = json.load(open(os.path.join(CACHE_DIR, "gtex_gene_reference.json")))
gtex_eqtls = json.load(open(os.path.join(CACHE_DIR, "gtex_flagship_eqtls.json")))
ensembl = json.load(open(os.path.join(CACHE_DIR, "ensembl_genes_grch38.json")))
ot_targets = json.load(open(os.path.join(CACHE_DIR, "opentargets_genes.json")))

# 1. Expand GTEx v8 singleTissueEqtl from 32 -> 64 genes
EXTRA_EQTL_GENES = [
    "PPARG", "LDLR", "HMGCR", "INSR", "NR3C1", "TSHR", "DIO2", "HSD11B2",
    "GABRA1", "GABRA2", "SLC12A5", "STIM1", "MTNR1A", "HTR1A", "HTR2A", "TRPV1",
    "OPRM1", "NLRP3", "IL6", "TNF", "STAT3", "JAK2", "TLR4", "CYP2D6",
    "CYP2C9", "CYP2C19", "UGT1A1", "ABCB1", "AR", "CYP19A1", "FLG", "IL4R"
]
def fetch_eqtl(sym):
    meta = gtex_ref.get(sym)
    if not meta:
        return sym, []
    gid = meta["gencodeId"]
    qs = urllib.parse.urlencode({"gencodeId": gid, "datasetId": "gtex_v8", "itemsPerPage": 250})
    r = http_get_json(f"https://gtexportal.org/api/v2/association/singleTissueEqtl?{qs}")
    return sym, r.get("data", []) if isinstance(r, dict) else []

print("=== R2 UPGRADE 1: Expanding GTEx v8 singleTissueEqtl to 64 genes ===")
with ThreadPoolExecutor(max_workers=8) as ex:
    for sym, rows in ex.map(fetch_eqtl, EXTRA_EQTL_GENES):
        gtex_eqtls[sym] = rows
total_eqtls = sum(len(v) for v in gtex_eqtls.values())
print(f"GTEx v8 eQTLs now: {total_eqtls} rows across {len(gtex_eqtls)} genes")
with open(os.path.join(CACHE_DIR, "gtex_flagship_eqtls.json"), "w") as f:
    json.dump(gtex_eqtls, f, indent=2)

# 2. Fetch live GTEx v8 singleTissueSqtl (splicing QTLs!) for 16 flagship genes
SQTL_GENES = [
    "ABAT", "SRL", "GABRA1", "GABRA2", "GABRB2", "SLC12A5", "LMNA", "MAPT",
    "ESR1", "CD40", "IL7R", "NFKB1", "SLC7A11", "NAMPT", "ODC1", "GLP1R"
]
def fetch_sqtl(sym):
    meta = gtex_ref.get(sym)
    if not meta:
        return sym, []
    gid = meta["gencodeId"]
    qs = urllib.parse.urlencode({"gencodeId": gid, "datasetId": "gtex_v8", "itemsPerPage": 150})
    r = http_get_json(f"https://gtexportal.org/api/v2/association/singleTissueSqtl?{qs}")
    return sym, r.get("data", []) if isinstance(r, dict) else []

print("=== R2 UPGRADE 2: Fetching Live GTEx v8 singleTissueSqtl (16 flagship isoform genes) ===")
gtex_sqtls = {}
with ThreadPoolExecutor(max_workers=8) as ex:
    for sym, rows in ex.map(fetch_sqtl, SQTL_GENES):
        gtex_sqtls[sym] = rows
total_sqtls = sum(len(v) for v in gtex_sqtls.values())
print(f"GTEx v8 sQTLs fetched: {total_sqtls} rows across {len(gtex_sqtls)} genes")
with open(os.path.join(CACHE_DIR, "gtex_flagship_sqtls.json"), "w") as f:
    json.dump(gtex_sqtls, f, indent=2)

# 3. Retry missing Open Targets genes
missing_ensg = [info["id"] for sym, info in ensembl.items() if sym not in ot_targets and isinstance(info, dict) and "id" in info]
if missing_ensg:
    print(f"=== R2 UPGRADE 3: Retrying {len(missing_ensg)} missing Open Targets genes ===")
    OT_QUERY = """
    query targetBatch($ids: [String!]!) {
      targets(ensemblIds: $ids) {
        id
        approvedSymbol
        biotype
        tractability { label modality value }
        safetyLiabilities { event biosamples { tissueLabel } }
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
    r = http_post_json("https://api.platform.opentargets.org/api/v4/graphql", {"query": OT_QUERY, "variables": {"ids": missing_ensg}})
    if isinstance(r, dict) and "data" in r and r["data"] and r["data"].get("targets"):
        for t in r["data"]["targets"]:
            ot_targets[t["approvedSymbol"]] = t
    print(f"Open Targets total now: {len(ot_targets)}/{len(ensembl)}")
    with open(os.path.join(CACHE_DIR, "opentargets_genes.json"), "w") as f:
        json.dump(ot_targets, f, indent=2)

# 4. Expand OpenFDA FAERS Element-Wise True-PS Audit across 28 herbs with synonym queries
FAERS_SYNONYMS = {
    "st john's wort": ["st john", "hypericum"],
    "valerian": ["valerian", "valeriana"],
    "ashwagandha": ["ashwagandha", "withania"],
    "turmeric": ["turmeric", "curcuma"],
    "curcumin": ["curcumin"],
    "kava": ["kava", "piper methysticum"],
    "kratom": ["kratom", "mitragyna"],
    "berberine": ["berberine"],
    "ginkgo": ["ginkgo"],
    "green tea": ["green tea", "camellia sinensis"],
    "milk thistle": ["milk thistle", "silymarin", "silybum"],
    "garlic": ["garlic", "allium sativum"],
    "ginger": ["ginger", "zingiber"],
    "ginseng": ["ginseng", "panax"],
    "licorice": ["licorice", "glycyrrhiza"],
    "black cohosh": ["black cohosh", "cimicifuga", "actaea racemosa"],
    "red yeast rice": ["red yeast rice", "monascus"],
    "saw palmetto": ["saw palmetto", "serenoa"],
    "echinacea": ["echinacea"],
    "elderberry": ["elderberry", "sambucus"],
    "lemon balm": ["lemon balm", "melissa officinalis"],
    "passionflower": ["passionflower", "passiflora"],
    "chamomile": ["chamomile", "matricaria"],
    "lavender": ["lavender", "lavandula"],
    "peppermint": ["peppermint", "mentha piperita"],
    "hawthorn": ["hawthorn", "crataegus"],
    "fenugreek": ["fenugreek", "trigonella"],
    "rhodiola": ["rhodiola"]
}

def fetch_faers_v2(item):
    herb, terms = item
    # Build OR query on medicinalproduct
    clause = " OR ".join(f'patient.drug.medicinalproduct:"{t}"' for t in terms)
    q = urllib.parse.quote(f"({clause})")
    r_tot = http_get_json(f"https://api.fda.gov/drug/event.json?search={q}&limit=1")
    tot_any = r_tot.get("meta", {}).get("results", {}).get("total", 0) if isinstance(r_tot, dict) and "_error" not in r_tot else 0
    if tot_any == 0:
        return herb, {"total_faers_any_role": 0, "sampled_n": 0, "true_ps_rate": None, "naive_ps_rate": None, "bystander_inflation_ratio": None}
    q_naive = urllib.parse.quote(f"({clause}) AND patient.drug.drugcharacterization:1")
    r_naive = http_get_json(f"https://api.fda.gov/drug/event.json?search={q_naive}&limit=1")
    tot_naive_ps = r_naive.get("meta", {}).get("results", {}).get("total", 0) if isinstance(r_naive, dict) and "_error" not in r_naive else 0
    r_raw = http_get_json(f"https://api.fda.gov/drug/event.json?search={q}&limit=100")
    recs = r_raw.get("results", []) if isinstance(r_raw, dict) else []
    n_sampled = len(recs)
    n_true_ps = n_secondary = n_concomitant = n_serious = n_hepato = 0
    for rec in recs:
        if str(rec.get("serious", "")) == "1":
            n_serious += 1
        rx_terms = " ".join((x.get("reactionmeddrapt") or "").lower() for x in rec.get("patient", {}).get("reaction", []))
        if any(k in rx_terms for k in ["hepat", "liver", "jaundice", "transaminase", "cholesta"]):
            n_hepato += 1
        matched_chars = set()
        for d in rec.get("patient", {}).get("drug", []):
            mp = (d.get("medicinalproduct") or "").lower()
            if any(t.lower() in mp for t in terms):
                matched_chars.add(str(d.get("drugcharacterization", "")))
        if "1" in matched_chars:
            n_true_ps += 1
        elif "3" in matched_chars:
            n_secondary += 1
        elif "2" in matched_chars:
            n_concomitant += 1
    true_ps_rate = round(n_true_ps / n_sampled, 4) if n_sampled > 0 else None
    naive_rate = round(tot_naive_ps / tot_any, 4) if tot_any > 0 else None
    inflation_ratio = round(naive_rate / true_ps_rate, 3) if (naive_rate is not None and true_ps_rate and true_ps_rate > 0) else None
    return herb, {
        "total_faers_any_role": tot_any,
        "naive_doc_level_ps": tot_naive_ps,
        "sampled_n": n_sampled,
        "elementwise_true_ps_n": n_true_ps,
        "elementwise_concomitant_n": n_concomitant,
        "elementwise_interacting_n": n_secondary,
        "true_ps_rate": true_ps_rate,
        "naive_ps_rate": naive_rate,
        "bystander_inflation_ratio": inflation_ratio,
        "serious_n_in_sample": n_serious,
        "hepatotoxicity_n_in_sample": n_hepato
    }

print("=== R2 UPGRADE 4: OpenFDA FAERS Element-Wise True-PS Audit (28 herbs with Latin/common synonyms) ===")
faers_v2 = {}
with ThreadPoolExecutor(max_workers=5) as ex:
    for herb, res in ex.map(fetch_faers_v2, FAERS_SYNONYMS.items()):
        faers_v2[herb] = res

live_faers = sum(1 for v in faers_v2.values() if v.get("sampled_n", 0) > 0)
print(f"FAERS R2 live herbs with element-wise True-PS samples: {live_faers}/{len(FAERS_SYNONYMS)}")
with open(os.path.join(CACHE_DIR, "openfda_faers_true_ps_r2.json"), "w") as f:
    json.dump(faers_v2, f, indent=2)
for h, v in sorted(faers_v2.items(), key=lambda kv: -kv[1].get("total_faers_any_role", 0))[:12]:
    print(f"  {h:15s} | any={v.get('total_faers_any_role',0):>6d} | naive={v.get('naive_ps_rate')} | true_ps={v.get('true_ps_rate')} | infl={v.get('bystander_inflation_ratio')}x | hepato={v.get('hepatotoxicity_n_in_sample',0)}/{v.get('sampled_n',0)}")
print("R2 LIVE PUBLIC DATA UPGRADE COMPLETE!")
