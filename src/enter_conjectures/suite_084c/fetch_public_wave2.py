#!/usr/bin/env python3
"""Fetch Wave 2 live public datasets for Programme 084C (ENTER-SIS 4.4)."""
import os
import json
import gzip
import time
import subprocess
import urllib.parse
from pathlib import Path
import pandas as pd

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
import os
_REPO_ROOT = Path(__file__).resolve().parents[3]
BASE = Path(os.environ.get("EC2026_084C_CACHE_DIR", str(_REPO_ROOT / "results" / "084C" / "cache" / "public")))

def curl_bytes(url: str, timeout: int = 45) -> bytes:
    cmd = ["curl", "-4", "-sSL", "--retry", "3", "--max-time", str(timeout), "-A", UA, url]
    res = subprocess.run(cmd, capture_output=True)
    if res.returncode != 0 or not res.stdout:
        raise RuntimeError(f"curl failed ({res.returncode}): {res.stderr.decode(errors='ignore')[:200]}")
    return res.stdout

def curl_to_file(url: str, out_path: Path, timeout: int = 120):
    out_path.parent.mkdir(parents=True, exist_ok=True)
    cmd = ["curl", "-4", "-sSL", "--retry", "3", "--max-time", str(timeout), "-A", UA, "-o", str(out_path), url]
    res = subprocess.run(cmd, capture_output=True)
    if res.returncode != 0 or not out_path.exists() or out_path.stat().st_size == 0:
        raise RuntimeError(f"curl_to_file failed ({res.returncode}): {res.stderr.decode(errors='ignore')[:200]}")

def fetch_json(url: str, out_path: Path, timeout: int = 30):
    try:
        raw = curl_bytes(url, timeout=timeout)
        data = json.loads(raw.decode("utf-8"))
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(data, indent=2, allow_nan=False))
        return data
    except Exception as e:
        print(f"  [WARN] {url} -> {e}")
        return None

def main():
    print("=== 1. EBI GWAS Catalog v2 Ancestry Audit ===")
    for acc in ["GCST90018579", "GCST90018799", "GCST010098"]:
        url = f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies/{acc}"
        d = fetch_json(url, BASE / "gwas" / f"{acc}_meta.json", timeout=25)
        if d:
            print(f"  {acc}: trait={d.get('disease_trait')} | initial_anc={d.get('initial_ancestry')} | full_sumstats={d.get('full_pvalue_set')}")

    print("\n=== 2. DepMap 24Q4 Breast Lineage Subset ===")
    fig = json.loads((BASE / "depmap/figshare_27993248.json").read_text())
    files = {f["name"]: f["download_url"] for f in fig.get("files", [])}
    model_path = BASE / "depmap/Model.csv"
    if not model_path.exists() or model_path.stat().st_size < 100000:
        curl_to_file(files["Model.csv"], model_path, timeout=90)
    mdf = pd.read_csv(model_path)
    breast = mdf[mdf["OncotreeLineage"].astype(str).str.contains("Breast", case=False, na=False)].copy()
    breast.to_csv(BASE / "depmap/Breast_Model.csv", index=False)
    breast_ids = set(breast["ModelID"].astype(str))
    print(f"  DepMap 24Q4 Breast cell lines: n={len(breast_ids)}")

    # Stream-filter CRISPRGeneEffect.csv and Expression using curl pipe to keep disk tiny
    for fname, outname in [
        ("CRISPRGeneEffect.csv", "Breast_CRISPRGeneEffect.csv"),
        ("OmicsExpressionProteinCodingGenesTPMLogp1.csv", "Breast_Expression.csv"),
    ]:
        outp = BASE / "depmap" / outname
        if fname in files and (not outp.exists() or outp.stat().st_size < 50000):
            print(f"  Streaming {fname} via curl...")
            proc = subprocess.Popen(
                ["curl", "-4", "-sSL", "-A", UA, files[fname]],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            kept = 0
            with open(outp, "wb") as fout:
                header = proc.stdout.readline()
                fout.write(header)
                for line in proc.stdout:
                    mid = line.split(b",", 1)[0].decode("utf-8", errors="ignore").strip('"')
                    if mid in breast_ids:
                        fout.write(line)
                        kept += 1
            proc.wait()
            print(f"    Saved {outname}: {kept} rows, {outp.stat().st_size/1e6:.2f} MB")

    print("\n=== 3. GTEx Portal API v2 (Breast + Blood + Spleen + Uterus + Adipose) ===")
    gtex_meta = fetch_json("https://gtexportal.org/api/v2/dataset/datasetInfo", BASE / "gtex/datasetInfo.json")
    target_genes = [
        "SIRT5", "SIRT6", "SIRT1", "PARP1", "NAMPT", "BCL2", "BCL2L1", "MCL1",
        "BAX", "TP53", "BRCA1", "BARD1", "GLS", "AMT", "MAP1A", "ATP2A2",
        "ITPR1", "CCT2", "ODC1", "CD274"
    ]
    gencode_map = {}
    q_url = "https://gtexportal.org/api/v2/reference/gene?geneId=" + "&geneId=".join(target_genes) + "&gencodeVersion=v26&genomeBuild=GRCh38%2Fhg38&itemsPerPage=100"
    gref = fetch_json(q_url, BASE / "gtex/target_genes_ref.json")
    if gref:
        for rec in gref.get("data", []):
            gencode_map[rec["geneSymbol"]] = rec["gencodeId"]
        print(f"  Mapped {len(gencode_map)}/20 genes to GTEx GENCODE v26 IDs")

    eqtl_records = []
    tissues = ["Breast_Mammary_Tissue", "Whole_Blood", "Spleen", "Adipose_Visceral_Omentum", "Uterus"]
    for sym, gid in gencode_map.items():
        u = f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={urllib.parse.quote(gid)}&datasetId=gtex_v8&itemsPerPage=250"
        try:
            res = json.loads(curl_bytes(u, timeout=20).decode("utf-8"))
            for r in res.get("data", []):
                if r.get("tissueSiteDetailId") in tissues:
                    eqtl_records.append(r)
        except Exception as e:
            print(f"  [WARN] GTEx eQTL {sym}: {e}")
    (BASE / "gtex/gtex_v8_target_eqtls.json").write_text(json.dumps(eqtl_records, indent=2, allow_nan=False))
    print(f"  Collected {len(eqtl_records)} GTEx v8 significant eQTLs across 5 tissues.")

    print("\n=== 4. OpenFDA FAERS (Frozen Element-wise True-PS) & ClinicalTrials.gov v2 ===")
    drugs = [
        "VENETOCLAX", "OLAPARIB", "TALAZOPARIB", "PALBOCICLIB",
        "RIBOCICLIB", "ABEMACICLIB", "TAMOXIFEN", "FLUOXETINE",
        "PAROXETINE", "BUPROPION", "DEXTROMETHORPHAN"
    ]
    faers_summary = {"queried_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "drugs": {}}
    cyto_terms = {"NEUTROPENIA", "THROMBOCYTOPENIA", "ANAEMIA", "PANCYTOPENIA", "LEUKOPENIA", "FEBRILE NEUTROPENIA"}
    np_terms = {"DEPRESSION", "ANXIETY", "INSOMNIA", "SUICIDAL IDEATION", "CONFUSIONAL STATE", "FATIGUE", "AGITATION"}
    hep_terms = {"HEPATOTOXICITY", "ALANINE AMINOTRANSFERASE INCREASED", "LIVER INJURY", "DRUG-INDUCED LIVER INJURY"}
    for drug in drugs:
        try:
            q_cnt = urllib.parse.quote(f'patient.drug.openfda.generic_name:"{drug}"')
            u_cnt = f"https://api.fda.gov/drug/event.json?search={q_cnt}&count=patient.reaction.reactionmeddrapt.exact&limit=15"
            top_rx = json.loads(curl_bytes(u_cnt, timeout=20).decode("utf-8"))
            u_rec = f"https://api.fda.gov/drug/event.json?search={q_cnt}&limit=100"
            recs = json.loads(curl_bytes(u_rec, timeout=20).decode("utf-8"))
            total_meta = recs.get("meta", {}).get("results", {}).get("total", 0)
            true_ps = cytopenia_ps = neuropsych_ps = hepato_ps = 0
            for ev in recs.get("results", []):
                p_drugs = ev.get("patient", {}).get("drug", [])
                is_ps = False
                for pd_item in p_drugs:
                    char = str(pd_item.get("drugcharacterization", ""))
                    gnames = [g.upper() for g in pd_item.get("openfda", {}).get("generic_name", [])]
                    mp = str(pd_item.get("medicinalproduct", "")).upper()
                    if char == "1" and (any(drug in g for g in gnames) or drug in mp):
                        is_ps = True
                        break
                if is_ps:
                    true_ps += 1
                    rpts = {str(r.get("reactionmeddrapt", "")).upper() for r in ev.get("patient", {}).get("reaction", [])}
                    if rpts & cyto_terms:
                        cytopenia_ps += 1
                    if rpts & np_terms:
                        neuropsych_ps += 1
                    if rpts & hep_terms:
                        hepato_ps += 1
            faers_summary["drugs"][drug] = {
                "total_reports_any_role": total_meta,
                "sampled_n": len(recs.get("results", [])),
                "true_ps_n": true_ps,
                "true_ps_cytopenia_n": cytopenia_ps,
                "true_ps_neuropsych_n": neuropsych_ps,
                "true_ps_hepato_n": hepato_ps,
                "top_reactions": top_rx.get("results", [])[:10],
            }
            print(f"  FAERS {drug}: total={total_meta:,}, TruePS={true_ps}/100 (cyto={cytopenia_ps}, neuropsych={neuropsych_ps}, hep={hepato_ps})")
            time.sleep(0.15)
        except Exception as e:
            print(f"  [WARN] FAERS {drug}: {e}")
    (BASE / "pharma/faers_frozen_audit.json").write_text(json.dumps(faers_summary, indent=2, allow_nan=False))

    ct_queries = {
        "BCL2_venetoclax_breast": "breast cancer AND (venetoclax OR BCL-2 OR MCL-1)",
        "GLS_telaglenastat_breast": "breast cancer AND (telaglenastat OR CB-839 OR glutaminase)",
        "Senolytics_breast": "breast cancer AND (dasatinib AND quercetin OR fisetin OR navitoclax)",
        "NAMPT_NAD_breast": "breast cancer AND (NAMPT OR nicotinamide riboside OR SIRT5)",
        "PARPi_breast": "breast cancer AND (olaparib OR talazoparib)",
    }
    ct_out = {"queried_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "queries": {}}
    for k, q in ct_queries.items():
        try:
            u = f"https://clinicaltrials.gov/api/v2/studies?query.term={urllib.parse.quote(q)}&pageSize=50&countTotal=true"
            d = json.loads(curl_bytes(u, timeout=20).decode("utf-8"))
            studies = []
            for s in d.get("studies", []):
                ps = s.get("protocolSection", {})
                idm = ps.get("identificationModule", {})
                stm = ps.get("statusModule", {})
                dsm = ps.get("designModule", {})
                studies.append({
                    "nctId": idm.get("nctId"),
                    "briefTitle": idm.get("briefTitle"),
                    "status": stm.get("overallStatus"),
                    "phases": dsm.get("phases", []),
                    "enrollment": dsm.get("enrollmentInfo", {}).get("count"),
                })
            ct_out["queries"][k] = {"totalCount": d.get("totalCount", len(studies)), "studies": studies}
            print(f"  CT.gov {k}: totalCount={ct_out['queries'][k]['totalCount']}")
        except Exception as e:
            print(f"  [WARN] CT.gov {k}: {e}")
    (BASE / "pharma/clinicaltrials_v2_frozen.json").write_text(json.dumps(ct_out, indent=2, allow_nan=False))

    print("\n=== 5. Zenodo 4739739 (Wu Visium) & GEO Lightweight Metadata ===")
    zen = json.loads((BASE / "visium/zenodo_4739739.json").read_text())
    for f in zen.get("files", []):
        print(f"  Zenodo 4739739: {f['key']} ({f['size']/1e6:.2f} MB)")

    # Fetch GEO series_matrix / SOFT summaries for key GEO datasets
    geo_accs = ["GSE25066", "GSE150997", "GSE296805", "GSE113957", "GSE262856", "GSE176078", "GSE161529", "GSE235326"]
    geo_meta = {}
    for acc in geo_accs:
        try:
            u = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=brief"
            txt = curl_bytes(u, timeout=20).decode("utf-8", errors="ignore")
            title = ""
            n_samples = 0
            summary = ""
            for ln in txt.splitlines():
                if ln.startswith("!Series_title = "):
                    title = ln.split(" = ", 1)[1]
                elif ln.startswith("!Series_sample_id = "):
                    n_samples += 1
                elif ln.startswith("!Series_summary = "):
                    summary += ln.split(" = ", 1)[1] + " "
            geo_meta[acc] = {"title": title, "n_samples": n_samples, "summary": summary[:400]}
            print(f"  GEO {acc}: n_samples={n_samples} | {title[:80]}")
        except Exception as e:
            print(f"  [WARN] GEO {acc}: {e}")
    (BASE / "geo/geo_series_audit.json").write_text(json.dumps(geo_meta, indent=2, allow_nan=False))

    # Download GSE25066 series matrix (neoadjuvant breast cancer pCR, n=508) for 084CvI & 084CvT!
    gse25066_p = BASE / "geo/GSE25066_series_matrix.txt.gz"
    if not gse25066_p.exists():
        print("  Downloading GSE25066_series_matrix.txt.gz (neoadjuvant pCR, n=508)...")
        curl_to_file(
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE25nnn/GSE25066/matrix/GSE25066_series_matrix.txt.gz",
            gse25066_p,
            timeout=90,
        )
        print(f"    Saved GSE25066_series_matrix.txt.gz ({gse25066_p.stat().st_size/1e6:.2f} MB)")

if __name__ == "__main__":
    main()
