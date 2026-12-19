import os, json, re, requests
from concurrent.futures import ThreadPoolExecutor

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
HEADERS = {"User-Agent": UA}

GEO_LIST = [
    "GSE157585", "GSE107894", "GSE8479", "GSE164471", "GSE5086",
    "GSE109700", "GSE63577", "GSE64553", "GSE268487", "GSE262856",
    "GSE132007", "GSE132008", "GSE145722", "GSE97084", "GSE330697",
    "GSE276957", "GSE65515", "GSE167186", "GSE143704"
]

def probe_geo(gse):
    prefix = gse[:-3] + "nnn"
    url_suppl = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/suppl/"
    url_matrix = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/matrix/"
    res = {"gse": gse, "matrix": [], "suppl": []}
    for kind, url in [("matrix", url_matrix), ("suppl", url_suppl)]:
        try:
            r = requests.get(url, headers=HEADERS, timeout=12)
            if r.status_code == 200:
                files = re.findall(r'href="([^"?/][^"]*)"', r.text)
                res[kind] = [f for f in files if not f.startswith("..") and f != "Parent Directory"]
        except Exception as e:
            res[kind] = [f"ERR:{type(e).__name__}"]
    return res

def probe_other():
    urls = {
        "PRIDE_PXD011967": "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD011967/files?pageSize=50",
        "PRIDE_PXD006182": "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD006182/files?pageSize=50",
        "eLife_49874": "https://elifesciences.org/articles/49874",
        "MassIVE_MSV000086195": "https://massive.ucsd.edu/ProteoSAFe/MassiveServlet?function=massiveproxy&task=MSV000086195",
        "Mendeley_cg475bbzmf": "https://data.mendeley.com/api/datasets/cg475bbzmf/files?version=1",
        "BioStudies_EMTAB13874": "https://www.ebi.ac.uk/biostudies/api/v1/studies/E-MTAB-13874",
        "RIKEN_SC2018": "http://gerg.gsc.riken.jp/SC2018/",
        "OUKA_104062": "https://ir.library.osaka-u.ac.jp/repo/ouka/all/104062/",
        "OpenTargets_API": "https://api.platform.opentargets.org/api/v4/graphql",
    }
    out = {}
    for k, u in urls.items():
        try:
            r = requests.get(u, headers=HEADERS, timeout=12)
            out[k] = {"status": r.status_code, "len": len(r.text), "sample": r.text[:250].replace("\n", " ")}
        except Exception as e:
            out[k] = {"status": f"ERR:{type(e).__name__}", "sample": str(e)[:120]}
    return out

with ThreadPoolExecutor(max_workers=8) as ex:
    geo_res = list(ex.map(probe_geo, GEO_LIST))

other_res = probe_other()
BASE = Path(os.environ.get("EC108F_BASE", "/tmp/suite_108F"))
BASE.mkdir(parents=True, exist_ok=True)
with open(BASE / "probe_manifest.json", "w") as f:
    json.dump({"geo": geo_res, "other": other_res}, f, indent=2)

print("=== GEO ACCESSIBILITY ===")
for g in geo_res:
    print(f"{g['gse']:10s} | matrix={len(g['matrix'])} {g['matrix'][:2]} | suppl={len(g['suppl'])} {g['suppl'][:4]}")

print("\n=== OTHER REPOSITORIES ===")
for k, v in other_res.items():
    print(f"{k:24s} | status={v['status']} | len={v.get('len',0)}")
