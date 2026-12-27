import os
#!/usr/bin/env python3
"""
Stage 1b: Complete Open Targets v4 GraphQL, sequential openFDA FAERS True-PS (all 22 drugs),
remaining enter-connections KG JSONLs, and compact live human GEO cohorts.
"""
import concurrent.futures
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

CACHE_DIR = Path(os.environ.get("CONN08_15_WORKDIR", "results/CONN08_CONN15"))
GEO_DIR = CACHE_DIR / "geo"
GEO_DIR.mkdir(parents=True, exist_ok=True)
UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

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
            time.sleep(0.7 * (attempt + 1))

def http_download(url, dest: Path, timeout=90):
    if dest.exists() and dest.stat().st_size > 100:
        return {"status": "cached", "bytes": dest.stat().st_size}
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            with open(dest, "wb") as f:
                while True:
                    chunk = r.read(1 << 18)
                    if not chunk:
                        break
                    f.write(chunk)
        return {"status": "downloaded", "bytes": dest.stat().st_size}
    except Exception as e:
        return {"status": "error", "error": str(e)}

def main():
    t0 = time.time()
    # 1. Retry any missing enter-connections KG files
    kg_dir = CACHE_DIR / "enter_connections"
    base = "https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/connections/knowledge/"
    for fn in ["studies.jsonl", "connections.jsonl", "contradictions.jsonl", "hypotheses.jsonl", "insights.jsonl", "missingness.jsonl", "provenance.json"]:
        p = kg_dir / fn
        if not p.exists() or p.stat().st_size < 10:
            res = http_download(base + fn, p, timeout=60)
            print(f"  KG retry {fn}: {res}")

    # 2. Open Targets v4 GraphQL (clean 26.12 schema)
    gtex = json.loads((CACHE_DIR / "gtex_bundles.json").read_text())
    ot_q = """
    query($id: String!) {
      target(ensemblId: $id) {
        id
        approvedSymbol
        biotype
        tractability { label modality value }
        safetyLiabilities { event }
        associatedDiseases(page: {index: 0, size: 10}) {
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
    def fetch_ot(sym, ensg):
        if not ensg:
            return {"symbol": sym, "bot_miss": "NO_ENSEMBL_ID"}
        res = http_get_json(
            "https://api.platform.opentargets.org/api/v4/graphql",
            data=json.dumps({"query": ot_q, "variables": {"id": ensg}}).encode(),
            headers={"Content-Type": "application/json"},
            timeout=20,
        )
        t = (res.get("data") or {}).get("target") if isinstance(res, dict) else None
        if not t:
            return {"symbol": sym, "ensemblId": ensg, "bot_miss": str(res.get("errors", res.get("_error", "OT_NOT_FOUND")))[:120]}
        return {"symbol": sym, "ensemblId": ensg, **t}

    ot_bundles = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        futs = {ex.submit(fetch_ot, g, v.get("ensemblId")): g for g, v in gtex.items()}
        for fut in concurrent.futures.as_completed(futs):
            ot_bundles[futs[fut]] = fut.result()
    (CACHE_DIR / "opentargets_bundles.json").write_text(json.dumps(ot_bundles))
    print("  Open Targets v4 OK:", sum(1 for v in ot_bundles.values() if "approvedSymbol" in v), "/", len(ot_bundles))

    # 3. Sequential openFDA FAERS for remaining drugs (avoid rate limit)
    faers_path = CACHE_DIR / "faers_true_ps.json"
    faers = json.loads(faers_path.read_text()) if faers_path.exists() else {}
    for drug_name, val in list(faers.items()):
        if "true_ps_count" in val:
            continue
        time.sleep(0.35)
        q = urllib.parse.quote(f'patient.drug.medicinalproduct:"{drug_name}"')
        res = http_get_json(f"https://api.fda.gov/drug/event.json?search={q}&limit=100", timeout=20, retries=1)
        if "_error" in res:
            # Try generic/substance name search if brand/medicinalproduct misses
            q2 = urllib.parse.quote(f'patient.drug.openfda.substance_name:"{drug_name}"')
            res = http_get_json(f"https://api.fda.gov/drug/event.json?search={q2}&limit=100", timeout=20, retries=1)
        if "_error" in res:
            faers[drug_name] = {"drug": drug_name, "bot_miss": res["_error"]}
            continue
        total_reported = (res.get("meta") or {}).get("results", {}).get("total", 0)
        rows = res.get("results", [])
        true_ps = bystander = serious_true_ps = female_true_ps = male_true_ps = 0
        rxns_ps = {}
        co_ps = {}
        dn_u = drug_name.upper()
        for r in rows:
            drugs = (r.get("patient") or {}).get("drug") or []
            is_ps = False
            for d in drugs:
                mp = str(d.get("medicinalproduct", "")).upper()
                subs = [str(s).upper() for s in ((d.get("openfda") or {}).get("substance_name") or [])]
                if (dn_u in mp or any(dn_u in s for s in subs)) and str(d.get("drugcharacterization", "")) == "1":
                    is_ps = True
                    break
            rxns = [str(x.get("reactionmeddrapt", "")).upper() for x in ((r.get("patient") or {}).get("reaction") or [])]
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
                    rxns_ps[rx] = rxns_ps.get(rx, 0) + 1
                for d in drugs:
                    mp = str(d.get("medicinalproduct", "")).upper()
                    if mp and dn_u not in mp:
                        co_ps[mp] = co_ps.get(mp, 0) + 1
            else:
                bystander += 1
        faers[drug_name] = {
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
            "top_reactions_true_ps": sorted(rxns_ps.items(), key=lambda x: -x[1])[:12],
            "top_codrugs_true_ps": sorted(co_ps.items(), key=lambda x: -x[1])[:10],
        }
    faers_path.write_text(json.dumps(faers))
    print("  openFDA FAERS OK:", sum(1 for v in faers.values() if "true_ps_count" in v), "/", len(faers))

    # 4. Download compact live human GEO cohorts
    geo_downloads = [
        ("GSE121212_readcount.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE121nnn/GSE121212/suppl/GSE121212_readcount.txt.gz"),
        ("GSE185263_raw_counts.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE185nnn/GSE185263/suppl/GSE185263_raw_counts.csv.gz"),
        ("GSE155512_RAW.tar", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155512/suppl/GSE155512_RAW.tar"),
        ("GSE278420_RAW.tar", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE278nnn/GSE278420/suppl/GSE278420_RAW.tar"),
    ]
    for fn, url in geo_downloads:
        res = http_download(url, GEO_DIR / fn, timeout=120)
        print(f"  GEO {fn}: {res}")

    print(f"Stage 1b completed in {time.time() - t0:.1f}s.")

if __name__ == "__main__":
    main()
