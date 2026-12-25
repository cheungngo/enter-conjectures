#!/usr/bin/env python3
"""Fetch live public API datasets for Programme REV001E-R1.
Zero synthetic data: every output is fetched verbatim from public REST APIs.
"""
import json
import os
import time
import urllib.parse
import urllib.request
from pathlib import Path

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
DATA_DIR = Path(os.environ.get("REV001E_DATA_DIR", str(Path(__file__).resolve().parents[2] / ".cache" / "rev001e_work" / "data")))
API_DIR = DATA_DIR / "live_apis"
API_DIR.mkdir(parents=True, exist_ok=True)


def http_get_json(url: str, timeout: int = 30, retries: int = 2):
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
    for attempt in range(retries + 1):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as e:
            if attempt == retries:
                return {"_error": str(e), "_url": url}
            time.sleep(0.5 * (attempt + 1))


def http_post_json(url: str, payload: dict, timeout: int = 45):
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        url, data=data,
        headers={"User-Agent": UA, "Accept": "application/json", "Content-Type": "application/json"},
        method="POST",
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return json.loads(resp.read().decode("utf-8"))
    except Exception as e:
        return {"_error": str(e), "_url": url}


CORE_GENES = sorted(set([
    # Axis 1: Direct Reversal & Alkylation Bioactivation / Zonation
    "MGMT", "CYP2E1", "GLUL", "CYP1A2", "ASS1", "ALB", "HAL", "SDS", "MPG", "ALKBH2", "ALKBH3",
    # Axis 2: p53/NOXA Acute Apoptosis
    "PMAIP1", "CDKN1A", "MDM2", "BAX", "BBC3", "TP53", "GADD45A", "AEN", "PHLDA3", "EDA2R",
    # Axis 3: NHEJ-to-HR DSB Rewiring
    "XRCC6", "XRCC5", "PRKDC", "LIG4", "BRCA1", "BRCA2", "EXO1", "RAD51", "BARD1", "RRM2", "FANCD2", "CHEK1", "UBD", "LY6D",
    # Axis 4: OXPHOS / Complex I-V / CoQ10 / NAD+ Repair (HYP-EC-0051)
    "NDUFB8", "NDUFS1", "NDUFS2", "NDUFV1", "SDHB", "UQCRC2", "COX4I1", "ATP5F1A", "ATP5F1B",
    "COQ9", "COQ7", "MTFP1", "ECI1", "NAXE", "NAMPT", "NMNAT1", "NMNAT3", "PARP1", "SIRT1", "SIRT3", "PPARGC1A", "TFAM",
    # Axis 5: ABAT / dNTP Salvage / HDAC1 (TENS-0004)
    "ABAT", "SUCLA2", "SUCLG2", "RRM2B", "TK2", "DGUOK", "HDAC1", "HDAC2", "ALDH5A1", "GAD1",
    # Axis 6: SAMac / Myeloid Scar-Associated Macrophages (BRIDGE-008)
    "TREM2", "GPNMB", "MMP12", "CCR2", "TIMP1", "PIK3CG", "CD68", "CSF1R", "TYROBP", "SPP1", "CD9", "FABP5", "IL1B", "NFKB1", "MARCO", "VSIG4",
    # Axis 7: Sterile Interferon / TPE_OLD (TENS-0035)
    "ISG15", "OAS2", "OAS3", "OAS1", "IFIT1", "IFIT3", "MX1", "MX2", "STAT1", "IRF7", "CH25H", "CGAS", "STING1", "USP18", "RSAD2",
    # Axis 8: Ferroptosis Defense / GSH / Nrf2 (TENS-0022)
    "SLC7A11", "GPX2", "GPX4", "GSTA1", "GSTA2", "GCLC", "GCLM", "CBR3", "NQO1", "NFE2L2", "FTH1", "FTL", "ACSL4", "PTGS2", "TFRC", "HMOX1",
    # Axis 9: Proliferation / Cell Cycle Confounder (CONN-00056)
    "MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "PCNA", "MCM2", "MCM6", "BIRC5", "UBE2C", "E2F1",
    # Axis 10: Hepatic Stellate / Fibrosis / ECM
    "COL1A1", "COL1A2", "COL3A1", "ACTA2", "PDGFRB", "LOXL2", "TGFB1", "CTGF", "CCN2",
    # Axis 11: Hepatocyte Identity / Metabolic Differentiation
    "HNF4A", "HNF1A", "APOB", "FGB", "SERPINA1", "TTR", "KRT19", "EPCAM", "SOX9", "AFP", "GPC3",
    # Axis 12: Adaptive-Maladaptive / Immunosurveillance
    "CD8A", "CD3D", "GZMB", "PRF1", "IFNG", "PDCD1", "CD274", "CTLA4", "FOXP3", "NKG7",
]))


def fetch_tcga_lihc():
    print("[1/5] Fetching TCGA-LIHC (cBioPortal PanCancer Atlas 2018)...")
    study = "lihc_tcga_pan_can_atlas_2018"
    # 1. Clinical patient + sample data
    clin_pat = http_get_json(f"https://www.cbioportal.org/api/studies/{study}/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY", timeout=45)
    clin_smp = http_get_json(f"https://www.cbioportal.org/api/studies/{study}/clinical-data?clinicalDataType=SAMPLE&projection=SUMMARY", timeout=45)
    # 2. Map gene symbols -> entrezGeneId
    entrez_map = {}
    gene_resp = http_post_json("https://www.cbioportal.org/api/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", CORE_GENES, timeout=45)
    if isinstance(gene_resp, list):
        for g in gene_resp:
            if "hugoGeneSymbol" in g and "entrezGeneId" in g:
                entrez_map[g["hugoGeneSymbol"]] = g["entrezGeneId"]
    # 3. Molecular profiles
    profs = http_get_json(f"https://www.cbioportal.org/api/studies/{study}/molecular-profiles", timeout=30)
    rna_prof = None
    mut_prof = None
    if isinstance(profs, list):
        for p in profs:
            pid = p.get("molecularProfileId", "")
            if "rna_seq_v2_mrna" in pid and "zscore" not in pid and "median" not in pid:
                rna_prof = pid
            elif pid.endswith("_mutations"):
                mut_prof = pid
    # 4. Sample list
    sl = http_get_json(f"https://www.cbioportal.org/api/studies/{study}/sample-lists", timeout=30)
    rna_sl = f"{study}_rna_seq_v2_mrna"
    if isinstance(sl, list):
        for s in sl:
            if "rna_seq_v2_mrna" in s.get("sampleListId", ""):
                rna_sl = s["sampleListId"]
                break
    # Fetch expression for all mapped entrez IDs
    expr_rows = []
    eids = list(entrez_map.values())
    if rna_prof and eids:
        for i in range(0, len(eids), 60):
            chunk = eids[i:i+60]
            res = http_post_json(
                f"https://www.cbioportal.org/api/molecular-profiles/{rna_prof}/molecular-data/fetch?projection=SUMMARY",
                {"sampleListId": rna_sl, "entrezGeneIds": chunk},
                timeout=60,
            )
            if isinstance(res, list):
                expr_rows.extend(res)
    # Fetch mutations for key cancer / repair genes
    mut_genes = [entrez_map[g] for g in ["TP53", "CTNNB1", "MGMT", "XRCC6", "BRCA1", "BRCA2", "ABAT", "NFE2L2"] if g in entrez_map]
    mut_rows = []
    if mut_prof and mut_genes:
        res = http_post_json(
            f"https://www.cbioportal.org/api/molecular-profiles/{mut_prof}/mutations/fetch?projection=SUMMARY",
            {"sampleListId": f"{study}_sequenced", "entrezGeneIds": mut_genes},
            timeout=45,
        )
        if isinstance(res, list):
            mut_rows = res

    out = {
        "study": study,
        "rna_profile": rna_prof,
        "mut_profile": mut_prof,
        "entrez_map": entrez_map,
        "n_clinical_patient_rows": len(clin_pat) if isinstance(clin_pat, list) else 0,
        "n_clinical_sample_rows": len(clin_smp) if isinstance(clin_smp, list) else 0,
        "n_expr_rows": len(expr_rows),
        "n_mut_rows": len(mut_rows),
        "clinical_patient": clin_pat if isinstance(clin_pat, list) else [],
        "clinical_sample": clin_smp if isinstance(clin_smp, list) else [],
        "expression": expr_rows,
        "mutations": mut_rows,
    }
    (API_DIR / "tcga_lihc_cbioportal.json").write_text(json.dumps(out))
    print(f"   TCGA-LIHC saved: {len(entrez_map)} genes, {len(expr_rows)} expr records, {len(mut_rows)} muts")


def fetch_gtex_v8():
    print("[2/5] Fetching GTEx v8 median TPM (54 tissues) & Liver cis-eQTLs...")
    # Resolve GENCODE IDs via GTEx reference API
    target_genes = [
        "MGMT", "CYP2E1", "GLUL", "PMAIP1", "XRCC6", "BRCA1", "EXO1", "UBD", "LY6D",
        "NDUFB8", "NDUFS1", "COQ9", "MTFP1", "ECI1", "NAXE", "NAMPT", "PARP1", "SIRT3",
        "ABAT", "SUCLA2", "HDAC1", "TREM2", "GPNMB", "MMP12", "CCR2", "TIMP1", "PIK3CG",
        "ISG15", "OAS2", "OAS3", "CH25H", "SLC7A11", "GPX2", "GPX4", "GSTA1", "CBR3",
        "MKI67", "TOP2A", "COL1A1", "HNF4A", "CD68", "IL1B", "NFKB1"
    ]
    gencode_map = {}
    for g in target_genes:
        url = f"https://gtexportal.org/api/v2/reference/gene?geneId={urllib.parse.quote(g)}&gencodeVersion=v26&genomeBuild=GRCh38%2Fhg38"
        res = http_get_json(url, timeout=20)
        if isinstance(res, dict) and res.get("data"):
            for item in res["data"]:
                if item.get("geneSymbol", "").upper() == g.upper():
                    gencode_map[g] = item["gencodeId"]
                    break
    # Fetch median gene expression across all 54 tissues in chunks
    median_rows = []
    gids = list(gencode_map.values())
    for i in range(0, len(gids), 10):
        chunk = gids[i:i+10]
        qs = "&".join(f"gencodeId={urllib.parse.quote(gid)}" for gid in chunk)
        url = f"https://gtexportal.org/api/v2/expression/medianGeneExpression?datasetId=gtex_v8&{qs}&itemsPerPage=1000"
        res = http_get_json(url, timeout=30)
        if isinstance(res, dict) and res.get("data"):
            median_rows.extend(res["data"])
    # Fetch Liver cis-eQTLs for priority loci
    eqtl_genes = ["MGMT", "ABAT", "NAXE", "XRCC6", "PIK3CG", "CCR2", "ISG15", "SLC7A11", "GPX2", "NDUFB8", "COQ9", "TREM2", "GPNMB", "MMP12", "CYP2E1", "HDAC1"]
    liver_eqtls = {}
    for g in eqtl_genes:
        gid = gencode_map.get(g)
        if not gid:
            liver_eqtls[g] = {"status": "bot_MISS_GENCODE"}
            continue
        url = f"https://gtexportal.org/api/v2/association/singleTissueEqtl?datasetId=gtex_v8&gencodeId={urllib.parse.quote(gid)}&tissueSiteDetailId=Liver&itemsPerPage=50"
        res = http_get_json(url, timeout=25)
        if isinstance(res, dict) and "data" in res:
            liver_eqtls[g] = {"gencodeId": gid, "n_eqtls": len(res["data"]), "data": res["data"]}
        else:
            liver_eqtls[g] = {"gencodeId": gid, "status": "bot_MISS_API", "error": res.get("_error")}

    out = {"gencode_map": gencode_map, "n_median_rows": len(median_rows), "median_expression": median_rows, "liver_eqtls": liver_eqtls}
    (API_DIR / "gtex_v8_liver.json").write_text(json.dumps(out))
    print(f"   GTEx v8 saved: {len(gencode_map)} genes mapped, {len(median_rows)} tissue-gene rows, {sum(v.get('n_eqtls',0) for v in liver_eqtls.values())} Liver cis-eQTLs")


def fetch_openfda_faers():
    print("[3/5] Fetching OpenFDA FAERS True-PS vs All-Role hepatotoxicity disproportionality...")
    drugs = [
        ("nicotinamide", "NAD+ salvage / OXPHOS preservation"),
        ("metformin", "AMPK / Complex I & HCC chemoprevention"),
        ("ursodiol", "Hepatoprotective bile acid / mitochondrial stabilizer"),
        ("acetylcysteine", "GSH precursor / ferroptosis-oxidative defense"),
        ("nintedanib", "Antifibrotic / scar remodeling"),
        ("pirfenidone", "Antifibrotic / TGF-beta-macrophage modulation"),
        ("duvelisib", "PI3K-delta/gamma (PIK3CG) inhibitor"),
        ("copanlisib", "Pan-PI3K inhibitor"),
        ("vorinostat", "HDAC1/pan-HDAC inhibitor (TENS-0004 comparator)"),
        ("olaparib", "PARP1 inhibitor (NAD+ sparing vs HR/DSB toxicity)"),
        ("temozolomide", "Alkylating agent / MGMT substrate positive control"),
        ("cenicriviroc", "CCR2/CCR5 antagonist (premarket/discontinued bot_MISS check)"),
    ]
    # Total FAERS events & total hepatotoxicity events for 2x2 contingency table
    tot_all_res = http_get_json("https://api.fda.gov/drug/event.json?limit=1", timeout=20)
    N_total = tot_all_res.get("meta", {}).get("results", {}).get("total", 0)
    dili_q = '(patient.reaction.reactionmeddrapt.exact:"DRUG-INDUCED+LIVER+INJURY"+OR+patient.reaction.reactionmeddrapt.exact:"HEPATOTOXICITY"+OR+patient.reaction.reactionmeddrapt.exact:"HEPATIC+FAILURE"+OR+patient.reaction.reactionmeddrapt.exact:"LIVER+INJURY"+OR+patient.reaction.reactionmeddrapt.exact:"HEPATITIS"+OR+patient.reaction.reactionmeddrapt.exact:"TRANSAMINASES+INCREASED")'
    tot_dili_res = http_get_json(f"https://api.fda.gov/drug/event.json?search={dili_q}&limit=1", timeout=20)
    N_dili = tot_dili_res.get("meta", {}).get("results", {}).get("total", 0)

    records = []
    for drug, mechanism in drugs:
        dn = urllib.parse.quote(drug.upper())
        # All roles
        r_all = http_get_json(f'https://api.fda.gov/drug/event.json?search=patient.drug.medicinalproduct:"{dn}"&limit=1', timeout=20)
        n_drug_all = r_all.get("meta", {}).get("results", {}).get("total", 0) if "_error" not in r_all else 0
        r_all_dili = http_get_json(f'https://api.fda.gov/drug/event.json?search=patient.drug.medicinalproduct:"{dn}"+AND+{dili_q}&limit=1', timeout=20)
        n_drug_all_dili = r_all_dili.get("meta", {}).get("results", {}).get("total", 0) if "_error" not in r_all_dili else 0
        # True-PS (drugcharacterization:1)
        r_ps = http_get_json(f'https://api.fda.gov/drug/event.json?search=patient.drug.medicinalproduct:"{dn}"+AND+patient.drug.drugcharacterization:1&limit=1', timeout=20)
        n_drug_ps = r_ps.get("meta", {}).get("results", {}).get("total", 0) if "_error" not in r_ps else 0
        r_ps_dili = http_get_json(f'https://api.fda.gov/drug/event.json?search=patient.drug.medicinalproduct:"{dn}"+AND+patient.drug.drugcharacterization:1+AND+{dili_q}&limit=1', timeout=20)
        n_drug_ps_dili = r_ps_dili.get("meta", {}).get("results", {}).get("total", 0) if "_error" not in r_ps_dili else 0

        records.append({
            "drug": drug,
            "mechanism": mechanism,
            "n_all_reports": n_drug_all,
            "n_all_dili": n_drug_all_dili,
            "n_ps_reports": n_drug_ps,
            "n_ps_dili": n_drug_ps_dili,
        })
        time.sleep(0.12)

    out = {"N_total_faers": N_total, "N_total_dili": N_dili, "drugs": records}
    (API_DIR / "openfda_faers_live.json").write_text(json.dumps(out, indent=2))
    print(f"   OpenFDA FAERS saved: N_total={N_total}, N_dili={N_dili}, {len(records)} compounds")


def fetch_chembl_and_ctgov():
    print("[4/5] Fetching ChEMBL v34 target bioactivity & ClinicalTrials.gov v2 landscape...")
    targets = ["PIK3CG", "CCR2", "HDAC1", "ABAT", "MMP12", "MGMT", "SLC7A11", "PARP1", "CYP2E1", "TREM2"]
    chembl_out = {}
    for sym in targets:
        t_res = http_get_json(f"https://www.ebi.ac.uk/chembl/api/data/target.json?target_synonym__iexact={sym}&organism=Homo%20sapiens&limit=5", timeout=25)
        t_list = t_res.get("targets", []) if isinstance(t_res, dict) else []
        t_id = None
        for t in t_list:
            if t.get("target_type") == "SINGLE PROTEIN":
                t_id = t.get("target_chembl_id")
                break
        if not t_id and t_list:
            t_id = t_list[0].get("target_chembl_id")
        if not t_id:
            chembl_out[sym] = {"status": "bot_MISS_CHEMBL_TARGET"}
            continue
        act_res = http_get_json(f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={t_id}&pchembl_value__gte=6&limit=5", timeout=25)
        n_pot = act_res.get("page_meta", {}).get("total_count", 0) if isinstance(act_res, dict) else 0
        mech_res = http_get_json(f"https://www.ebi.ac.uk/chembl/api/data/mechanism.json?target_chembl_id={t_id}&limit=10", timeout=25)
        n_mech = mech_res.get("page_meta", {}).get("total_count", 0) if isinstance(mech_res, dict) else 0
        chembl_out[sym] = {
            "target_chembl_id": t_id,
            "n_potent_activities_pchembl_ge_6": n_pot,
            "n_approved_mechanisms": n_mech,
        }
        time.sleep(0.1)

    ct_queries = [
        ("CCR2_liver_fibrosis", "CCR2 AND (liver fibrosis OR cirrhosis OR NASH OR MASH OR hepatocellular)"),
        ("PI3K_gamma_liver_HCC", "(PI3K OR PIK3CG OR duvelisib OR eganelisib) AND (hepatocellular OR liver cancer)"),
        ("NAD_salvage_liver", "(nicotinamide riboside OR nicotinamide mononucleotide OR NAD+) AND (liver OR NAFLD OR MASH OR cirrhosis)"),
        ("HDAC_HCC_liver", "(vorinostat OR entinostat OR panobinostat OR HDAC) AND (hepatocellular OR liver cancer)"),
        ("PARP_HCC_liver", "(olaparib OR niraparib OR rucaparib OR PARP) AND (hepatocellular OR liver cancer)"),
        ("ferroptosis_SLC7A11_liver", "(acetylcysteine OR ferroptosis OR SLC7A11 OR glutathione) AND (liver injury OR cirrhosis OR hepatocellular)"),
        ("metformin_HCC_chemoprevention", "metformin AND (hepatocellular carcinoma OR cirrhosis)"),
        ("TREM2_liver_macrophage", "TREM2 AND (liver OR fibrosis OR hepatocellular)"),
    ]
    ct_out = {}
    for key, q in ct_queries:
        url = f"https://clinicaltrials.gov/api/v2/studies?query.term={urllib.parse.quote(q)}&countTotal=true&pageSize=10"
        res = http_get_json(url, timeout=25)
        if isinstance(res, dict) and "totalCount" in res:
            studies = res.get("studies", [])
            phases = {}
            statuses = {}
            sample_ncts = []
            for st in studies:
                ps = st.get("protocolSection", {})
                nct = ps.get("identificationModule", {}).get("nctId", "")
                if nct:
                    sample_ncts.append(nct)
                st_stat = ps.get("statusModule", {}).get("overallStatus", "UNKNOWN")
                statuses[st_stat] = statuses.get(st_stat, 0) + 1
                for ph in ps.get("designModule", {}).get("phases", ["NA"]):
                    phases[ph] = phases.get(ph, 0) + 1
            ct_out[key] = {
                "query": q,
                "total_count": res["totalCount"],
                "sample_ncts": sample_ncts[:5],
                "sample_phases": phases,
                "sample_statuses": statuses,
            }
        else:
            ct_out[key] = {"query": q, "status": "bot_MISS_CTGOV", "error": res.get("_error")}
        time.sleep(0.1)

    (API_DIR / "chembl_ctgov_live.json").write_text(json.dumps({"chembl": chembl_out, "clinicaltrials": ct_out}, indent=2))
    print(f"   ChEMBL ({len(chembl_out)} targets) & CT.gov ({len(ct_out)} queries) saved.")


def fetch_eqtl_catalogue_index():
    print("[5/5] Checking eQTL Catalogue EBI FTP Liver/Macrophage dataset manifest...")
    url = "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/tabix/tabix_ftp_paths.tsv"
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    try:
        with urllib.request.urlopen(req, timeout=25) as resp:
            text = resp.read().decode("utf-8")
        lines = text.splitlines()
        hdr = lines[0].split("\t")
        matched = []
        for ln in lines[1:]:
            if any(k in ln.lower() for k in ["liver", "macrophage", "monocyte"]):
                cols = ln.split("\t")
                rec = dict(zip(hdr, cols))
                matched.append({
                    "study_label": rec.get("study_label"),
                    "dataset_id": rec.get("dataset_id"),
                    "tissue_label": rec.get("tissue_label"),
                    "quant_method": rec.get("quant_method"),
                    "sample_size": rec.get("sample_size"),
                    "ftp_path": rec.get("ftp_path"),
                })
        (API_DIR / "eqtl_catalogue_liver_macrophage_manifest.json").write_text(json.dumps({"n_matched": len(matched), "datasets": matched[:40]}, indent=2))
        print(f"   eQTL Catalogue manifest saved: {len(matched)} liver/macrophage datasets")
    except Exception as e:
        (API_DIR / "eqtl_catalogue_liver_macrophage_manifest.json").write_text(json.dumps({"status": "bot_MISS_FTP_MANIFEST", "error": str(e)}))
        print(f"   eQTL Catalogue manifest warning: {e}")


if __name__ == "__main__":
    fetch_tcga_lihc()
    fetch_gtex_v8()
    fetch_openfda_faers()
    fetch_chembl_and_ctgov()
    fetch_eqtl_catalogue_index()
    print("ALL LIVE API SNAPSHOTS COMPLETE.")
