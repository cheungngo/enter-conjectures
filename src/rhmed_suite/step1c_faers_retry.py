import os, json, time, urllib.request, urllib.parse

CACHE_DIR = os.environ.get("RHMED_CACHE_DIR", str(os.path.join(os.getcwd(), "cache")))
UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
faers_path = os.path.join(CACHE_DIR, "openfda_faers_true_ps_r2.json")
faers_v2 = json.load(open(faers_path))

RETRY_HERBS = {
    "green tea": ["green tea"],
    "turmeric": ["turmeric", "curcuma"],
    "milk thistle": ["milk thistle", "silymarin"],
    "ginkgo": ["ginkgo"],
    "ginger": ["ginger"],
    "red yeast rice": ["red yeast rice"],
    "valerian": ["valerian"],
    "peppermint": ["peppermint"],
    "ashwagandha": ["ashwagandha"],
    "st john's wort": ["st john", "hypericum"],
    "garlic": ["garlic"],
    "ginseng": ["ginseng"],
    "licorice": ["licorice"],
    "kratom": ["kratom", "mitragyna"],
    "berberine": ["berberine"],
    "kava": ["kava"]
}

for herb, terms in RETRY_HERBS.items():
    cur = faers_v2.get(herb, {})
    if cur.get("sampled_n", 0) > 0:
        continue
    clause = " OR ".join(f'patient.drug.medicinalproduct:"{t}"' for t in terms)
    q = urllib.parse.quote(f"({clause})")
    url = f"https://api.fda.gov/drug/event.json?search={q}&limit=50"
    try:
        req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=25) as resp:
            recs = json.loads(resp.read().decode("utf-8", errors="replace")).get("results", [])
    except Exception as e:
        recs = []
    if recs:
        n_s = len(recs)
        n_tps = n_sec = n_conc = n_ser = n_hep = 0
        for rec in recs:
            if str(rec.get("serious", "")) == "1":
                n_ser += 1
            rx = " ".join((x.get("reactionmeddrapt") or "").lower() for x in rec.get("patient", {}).get("reaction", []))
            if any(k in rx for k in ["hepat", "liver", "jaundice", "transaminase", "cholesta"]):
                n_hep += 1
            mc = set()
            for d in rec.get("patient", {}).get("drug", []):
                mp = (d.get("medicinalproduct") or "").lower()
                if any(t.lower() in mp for t in terms):
                    mc.add(str(d.get("drugcharacterization", "")))
            if "1" in mc: n_tps += 1
            elif "3" in mc: n_sec += 1
            elif "2" in mc: n_conc += 1
        tpr = round(n_tps / n_s, 4)
        nr = cur.get("naive_ps_rate")
        infl = round(nr / tpr, 3) if (nr is not None and tpr > 0) else None
        cur.update({
            "sampled_n": n_s,
            "elementwise_true_ps_n": n_tps,
            "elementwise_concomitant_n": n_conc,
            "elementwise_interacting_n": n_sec,
            "true_ps_rate": tpr,
            "bystander_inflation_ratio": infl,
            "serious_n_in_sample": n_ser,
            "hepatotoxicity_n_in_sample": n_hep
        })
        faers_v2[herb] = cur
        print(f"  RECOVERED {herb:15s} | any={cur.get('total_faers_any_role',0):>6d} | naive={nr} | true_ps={tpr} | infl={infl}x | hepato={n_hep}/{n_s}")
    time.sleep(0.35)

with open(faers_path, "w") as f:
    json.dump(faers_v2, f, indent=2)
live_n = sum(1 for v in faers_v2.values() if v.get("sampled_n", 0) > 0)
print(f"TOTAL FAERS R2 LIVE ELEMENT-WISE TRUE-PS HERBS: {live_n}/28")
