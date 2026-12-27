#!/usr/bin/env python3
"""
Polite curl-based backfill for EMOL04 live open-access public data streams.
Updates cache/PUBLIC_DATA_MANIFEST.json with SHA-256 seals.
"""
import hashlib
import json
import os
import subprocess
import time
from datetime import datetime, timezone

BASE_DIR = "<repo_root>/results/EMOL04"
CACHE_DIR = os.path.join(BASE_DIR, "cache")
UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()

def curl_fetch(name, url, relpath, post_json=None, timeout=45, max_bytes=35_000_000):
    out_path = os.path.join(CACHE_DIR, relpath)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    if os.path.exists(out_path) and os.path.getsize(out_path) > 0:
        return {"name": name, "relpath": relpath, "url": url, "status": "CACHED",
                "bytes": os.path.getsize(out_path), "sha256": sha256_file(out_path)}
    cmd = ["curl", "-fsSL", "--retry", "2", "--retry-delay", "1", "--max-time", str(timeout),
           "-A", UA, "-o", out_path]
    if post_json is not None:
        cmd += ["-H", "Content-Type: application/json", "-d", json.dumps(post_json)]
    cmd.append(url)
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout + 10)
        if r.returncode == 0 and os.path.exists(out_path) and os.path.getsize(out_path) > 0:
            sz = os.path.getsize(out_path)
            if sz > max_bytes:
                os.remove(out_path)
                return {"name": name, "relpath": relpath, "url": url, "status": "LIFTED_MISSING", "reason": f"EXCEEDS_MAX_BYTES_{max_bytes}"}
            return {"name": name, "relpath": relpath, "url": url, "status": "DOWNLOADED",
                    "bytes": sz, "sha256": sha256_file(out_path)}
        if os.path.exists(out_path):
            os.remove(out_path)
        return {"name": name, "relpath": relpath, "url": url, "status": "LIFTED_MISSING",
                "reason": (r.stderr or f"curl_rc_{r.returncode}").strip()[:160]}
    except Exception as e:
        if os.path.exists(out_path):
            try:
                os.remove(out_path)
            except OSError:
                pass
        return {"name": name, "relpath": relpath, "url": url, "status": "LIFTED_MISSING", "reason": str(e)[:160]}

def main():
    t0 = time.time()
    mpath = os.path.join(CACHE_DIR, "PUBLIC_DATA_MANIFEST.json")
    manifest = json.load(open(mpath))
    by_name = {f["name"]: f for f in manifest["files"]}
    miss_by_name = {m["name"]: m for m in manifest["lifted_missing"]}

    def record(res):
        if res["status"] in ("DOWNLOADED", "CACHED"):
            by_name[res["name"]] = res
            miss_by_name.pop(res["name"], None)
        else:
            if res["name"] not in by_name:
                miss_by_name[res["name"]] = res

    # 1. Retry PDBs with curl
    pdb_list = [
        ("pdb_4CMH", "https://files.rcsb.org/download/4CMH.pdb", "pdb/biologics/4CMH_CD38_daratumumab_fab.pdb"),
        ("pdb_6PE8", "https://files.rcsb.org/download/6PE8.pdb", "pdb/biologics/6PE8_CD40_antibody.pdb"),
        ("pdb_3SQO", "https://files.rcsb.org/download/3SQO.pdb", "pdb/biologics/3SQO_PCSK9_evolocumab_fab.pdb"),
        ("pdb_6Y6C", "https://files.rcsb.org/download/6Y6C.pdb", "pdb/biologics/6Y6C_TREM2_antibody.pdb"),
        ("pdb_5VNV", "https://files.rcsb.org/download/5VNV.pdb", "pdb/biologics/5VNV_VHH_nanobody_1.pdb"),
        ("pdb_6B20", "https://files.rcsb.org/download/6B20.pdb", "pdb/biologics/6B20_VHH_nanobody_2.pdb"),
        ("pdb_7D2Z", "https://files.rcsb.org/download/7D2Z.pdb", "pdb/biologics/7D2Z_VHH_nanobody_4.pdb"),
        ("pdb_1MEL", "https://files.rcsb.org/download/1MEL.pdb", "pdb/biologics/1MEL_VHH_lysozyme_cleft.pdb"),
        ("pdb_1JTP", "https://files.rcsb.org/download/1JTP.pdb", "pdb/biologics/1JTP_IgG_Fab_lysozyme.pdb"),
        ("cryptic_1PZO", "https://files.rcsb.org/download/1PZO.pdb", "pdb/cryptic/1PZO_TEM1_holo_cryptic.pdb"),
        ("cryptic_1R2D", "https://files.rcsb.org/download/1R2D.pdb", "pdb/cryptic/1R2D_BCLXL_apo.pdb"),
        ("cryptic_2HNP", "https://files.rcsb.org/download/2HNP.pdb", "pdb/cryptic/2HNP_PTP1B_apo.pdb"),
        ("cryptic_1T49", "https://files.rcsb.org/download/1T49.pdb", "pdb/cryptic/1T49_PTP1B_holo_allosteric.pdb"),
        ("protac_5T35", "https://files.rcsb.org/download/5T35.pdb", "pdb/protac/5T35.pdb"),
        ("protac_6BOY", "https://files.rcsb.org/download/6BOY.pdb", "pdb/protac/6BOY.pdb"),
        ("protac_6BN7", "https://files.rcsb.org/download/6BN7.pdb", "pdb/protac/6BN7.pdb"),
        ("protac_6HAX", "https://files.rcsb.org/download/6HAX.pdb", "pdb/protac/6HAX.pdb"),
        ("protac_7JTO", "https://files.rcsb.org/download/7JTO.pdb", "pdb/protac/7JTO.pdb"),
        ("onc_4HJO", "https://files.rcsb.org/download/4HJO.pdb", "pdb/oncology/4HJO_EGFR_erlotinib.pdb"),
        ("onc_2HYY", "https://files.rcsb.org/download/2HYY.pdb", "pdb/oncology/2HYY_ABL1_imatinib.pdb"),
        ("onc_3OG7", "https://files.rcsb.org/download/3OG7.pdb", "pdb/oncology/3OG7_BRAF_vemurafenib.pdb"),
        ("onc_5P9J", "https://files.rcsb.org/download/5P9J.pdb", "pdb/oncology/5P9J_BTK_ibrutinib.pdb"),
        ("onc_4JPS", "https://files.rcsb.org/download/4JPS.pdb", "pdb/oncology/4JPS_PIK3CA_alpelisib.pdb"),
        ("onc_3ERT", "https://files.rcsb.org/download/3ERT.pdb", "pdb/oncology/3ERT_ESR1_tamoxifen.pdb"),
    ]
    for n, u, p in pdb_list:
        record(curl_fetch(n, u, p))

    # 2. FLAb tree & Jain 2017 CSVs
    r_flab = curl_fetch("flab_repo_tree", "https://api.github.com/repos/Graylab/FLAb/git/trees/main?recursive=1", "flab/flab_tree.json")
    record(r_flab)
    flab_tp = os.path.join(CACHE_DIR, "flab/flab_tree.json")
    if os.path.exists(flab_tp):
        tree = json.load(open(flab_tp)).get("tree", [])
        jain_csvs = [it["path"] for it in tree if it["path"].startswith("data/") and it["path"].endswith(".csv") and "jain2017" in it["path"].lower()]
        for p in jain_csvs[:12]:
            fn = os.path.basename(p)
            record(curl_fetch(f"flab_{fn}", f"https://raw.githubusercontent.com/Graylab/FLAb/main/{p}", f"flab/csvs/{fn}"))

    # 3. AB-Bind actual CSVs
    ab_p = os.path.join(CACHE_DIR, "abbind/repo_contents.json")
    if os.path.exists(ab_p):
        for it in json.load(open(ab_p)):
            if isinstance(it, dict) and it.get("name", "").endswith((".csv", ".tsv")) and it.get("download_url"):
                record(curl_fetch(f"abbind_{it['name']}", it["download_url"], f"abbind/{it['name']}"))

    # 4. OpenFF PLB tree + ligands.yml
    r_plb = curl_fetch("openff_plb_tree", "https://api.github.com/repos/openforcefield/protein-ligand-benchmark/git/trees/main?recursive=1", "openff_plb/tree.json")
    record(r_plb)
    plb_tp = os.path.join(CACHE_DIR, "openff_plb/tree.json")
    if os.path.exists(plb_tp):
        tree = json.load(open(plb_tp)).get("tree", [])
        ymls = [it["path"] for it in tree if it["path"].endswith("ligands.yml")]
        for p in ymls[:12]:
            target = p.split("/")[-2]
            record(curl_fetch(f"plb_{target}", f"https://raw.githubusercontent.com/openforcefield/protein-ligand-benchmark/main/{p}", f"openff_plb/{target}_ligands.yml"))

    # 5. SAMPL6 experimental pKa & logP exact paths
    record(curl_fetch("sampl6_pka_dir", "https://api.github.com/repos/samplchallenges/SAMPL6/contents/physical_properties/pKa/experimental_data", "sampl6/pka_dir.json"))
    record(curl_fetch("sampl6_logp_dir", "https://api.github.com/repos/samplchallenges/SAMPL6/contents/physical_properties/logP/experimental_data", "sampl6/logp_dir.json"))
    for dfile, sub in [("sampl6/pka_dir.json", "pka"), ("sampl6/logp_dir.json", "logp")]:
        dp = os.path.join(CACHE_DIR, dfile)
        if os.path.exists(dp):
            for it in json.load(open(dp)):
                if isinstance(it, dict) and it.get("name", "").endswith(".csv") and it.get("download_url"):
                    record(curl_fetch(f"sampl6_{sub}_{it['name']}", it["download_url"], f"sampl6/{it['name']}"))

    # 6. ProteinGym zero-shot summary CSVs
    record(curl_fetch("pg_bench_dir", "https://api.github.com/repos/OATML-Markslab/ProteinGym/contents/benchmarks/DMS_zero_shot/substitutions/Spearman", "proteingym/spearman_dir.json"))
    pg_dp = os.path.join(CACHE_DIR, "proteingym/spearman_dir.json")
    if os.path.exists(pg_dp):
        for it in json.load(open(pg_dp)):
            if isinstance(it, dict) and it.get("name", "").endswith(".csv") and it.get("download_url"):
                record(curl_fetch(f"pg_{it['name']}", it["download_url"], f"proteingym/{it['name']}"))

    # 7. Tsuboyama Data_tables_for_figs.zip via curl
    record(curl_fetch("tsuboyama_fig_tables", "https://zenodo.org/api/records/7992926/files/Data_tables_for_figs.zip/content", "tsuboyama/Data_tables_for_figs.zip", timeout=60))

    # 8. JointSyn (O'Neil & NCI-ALMANAC synergy CSVs)
    js_tp = os.path.join(CACHE_DIR, "drugcomb/jointsyn_tree.json")
    if os.path.exists(js_tp):
        tree = json.load(open(js_tp)).get("tree", [])
        for it in tree:
            p = it["path"]
            if p.endswith((".csv", ".tsv")) and it.get("size", 0) < 15_000_000:
                fn = os.path.basename(p)
                record(curl_fetch(f"jointsyn_{fn}", f"https://raw.githubusercontent.com/LiHongCSBLab/JointSyn/main/{p}", f"drugcomb/{fn}"))

    # 9. Open Targets v4 GraphQL (fixed schema: remove max_clinical_trial_phase field that caused 400)
    ot_targets = {
        "EGFR": "ENSG00000146648", "KRAS": "ENSG00000133703", "ABL1": "ENSG00000097007",
        "ALK": "ENSG00000171094", "BRAF": "ENSG00000157764", "BTK": "ENSG00000010671",
        "PIK3CA": "ENSG00000121879", "ESR1": "ENSG00000091831", "TP53": "ENSG00000141510",
        "BRCA1": "ENSG00000012048", "PTEN": "ENSG00000171862", "CD38": "ENSG00000004468",
        "CD40": "ENSG00000101017", "IL6R": "ENSG00000160712", "PCSK9": "ENSG00000169174",
        "TREM2": "ENSG00000095970", "MTOR": "ENSG00000198793", "SARM1": "ENSG00000004139",
        "MAPT": "ENSG00000186868", "BCL2L1": "ENSG00000171552"
    }
    ot_q = """query($id: String!){ target(ensemblId: $id){ id approvedSymbol tractability{ label modality value } associatedDiseases(page:{index:0,size:5}){ count rows{ score disease{ name } } } } }"""
    for sym, ens in ot_targets.items():
        record(curl_fetch(f"ot_{sym}", "https://api.platform.opentargets.org/api/v4/graphql", f"opentargets/{sym}.json",
                          post_json={"query": ot_q, "variables": {"id": ens}}))

    # 10. ChEMBL mechanisms retry + OnSIDES release asset check
    record(curl_fetch("chembl_mechanisms", "https://www.ebi.ac.uk/chembl/api/data/mechanism.json?limit=250", "chembl/mechanisms_250.json", timeout=45))
    ons_rp = os.path.join(CACHE_DIR, "onsides/latest_release.json")
    if os.path.exists(ons_rp):
        rel = json.load(open(ons_rp))
        for asset in rel.get("assets", []):
            if asset.get("size", 0) < 30_000_000 and asset.get("browser_download_url"):
                record(curl_fetch(f"onsides_{asset['name']}", asset["browser_download_url"], f"onsides/{asset['name']}", timeout=60))

    # 11. Microbiome Zimmermann et al. PMC open supplementary Excel via PMC CDN
    record(curl_fetch("zimmermann_pmc_t2", "https://pmc.ncbi.nlm.nih.gov/articles/instance/6597290/bin/NIHMS1526761-supplement-Table_S2.xlsx", "microbiome/NIHMS1526761_Table_S2.xlsx"))
    record(curl_fetch("zimmermann_pmc_t4", "https://pmc.ncbi.nlm.nih.gov/articles/instance/6597290/bin/NIHMS1526761-supplement-Table_S4.xlsx", "microbiome/NIHMS1526761_Table_S4.xlsx"))
    # Also fetch open GitHub microbiome drug metabolism benchmark (e.g., MicrobeRX / Zimmermann curated CSV if available)
    record(curl_fetch("therasabdab_summary_v2", "https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/therasabdab/search/?all=true", "sabdab/therasabdab_all.html"))

    # Save updated manifest
    files_list = sorted(by_name.values(), key=lambda x: x["name"])
    miss_list = sorted(miss_by_name.values(), key=lambda x: x["name"])
    total_bytes = sum(f.get("bytes", 0) for f in files_list)
    manifest["generated_utc"] = datetime.now(timezone.utc).isoformat()
    manifest["total_files_sealed"] = len(files_list)
    manifest["total_lifted_missing"] = len(miss_list)
    manifest["total_bytes"] = total_bytes
    manifest["total_mb"] = round(total_bytes / (1024 * 1024), 3)
    manifest["files"] = files_list
    manifest["lifted_missing"] = miss_list
    with open(mpath, "w") as f:
        json.dump(manifest, f, indent=2, allow_nan=False)

    print(f"BACKFILL COMPLETE -> SEALED: {len(files_list)} files ({manifest['total_mb']} MB), LIFTED_MISSING: {len(miss_list)}, elapsed: {round(time.time()-t0, 2)}s")

if __name__ == "__main__":
    main()
