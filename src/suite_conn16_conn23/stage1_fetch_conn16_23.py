import json
import os
import time
import urllib.request
import urllib.parse
import zipfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
REPO_ROOT = Path(__file__).resolve().parents[2]
CACHE = Path(os.environ.get("CONN16_23_CACHE_DIR", str(REPO_ROOT / "results" / "CONN16_CONN23" / "cache")))
CACHE.mkdir(parents=True, exist_ok=True)

def fetch_json(url, timeout=20, post_data=None):
    headers = {"User-Agent": UA, "Accept": "application/json"}
    data = None
    if post_data is not None:
        data = json.dumps(post_data).encode("utf-8")
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, headers=headers)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8", errors="ignore"))

def fetch_text(url, timeout=25):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="ignore")

# 1. AlphaFold DB v4 + RCSB PDB metadata for 18 core CONN17 targets
TARGETS_UNIPROT = {
    "SLC7A11": "Q9UPY5", "SRL": "Q86TD4", "ORAI1": "Q96D31", "STIM1": "Q13586",
    "NUP153": "P49790", "SLC12A5": "Q9H2X9", "SIRT5": "Q9NXA8", "FOXRED2": "Q8IWF2",
    "TXNDC16": "Q9P2K2", "ESR1": "P03372", "ESR2": "Q92731", "LIMD1": "Q9UGP4",
    "KLHL40": "Q2TBA0", "TRIM63": "Q969Q1", "FBXO32": "Q969P5", "ATP2A2": "P16615",
    "NAMPT": "P43490", "LMNA": "P02545",
}

def fetch_struct_target(gene, uniprot):
    rec = {"gene": gene, "uniprot": uniprot, "af_models": 0, "af_plddt": None, "af_pdb_url": None, "rcsb_count": 0, "rcsb_ids": []}
    try:
        af = fetch_json(f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot}", timeout=15)
        if isinstance(af, list) and af:
            rec["af_models"] = len(af)
            rec["af_plddt"] = af[0].get("globalMetricValue")
            rec["af_pdb_url"] = af[0].get("pdbUrl")
            rec["af_version"] = af[0].get("latestVersion")
            rec["seq_len"] = af[0].get("uniprotEnd")
    except Exception as e:
        rec["af_error"] = str(e)[:120]
    try:
        q = {
            "query": {
                "type": "terminal",
                "service": "text",
                "parameters": {
                    "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                    "operator": "exact_match",
                    "value": uniprot,
                },
            },
            "return_type": "entry",
            "request_options": {"paginate": {"start": 0, "rows": 10}},
        }
        r = fetch_json("https://search.rcsb.org/rcsbsearch/v2/query", timeout=15, post_data=q)
        if isinstance(r, dict):
            rec["rcsb_count"] = int(r.get("total_count", 0))
            rec["rcsb_ids"] = [x.get("identifier") for x in r.get("result_set", [])[:5]]
    except Exception as e:
        rec["rcsb_error"] = str(e)[:120]
    return gene, rec

print("=== 1. Fetching AlphaFold v4 + RCSB PDB metadata (18 targets) ===")
struct_bundles = {}
with ThreadPoolExecutor(max_workers=6) as ex:
    futs = [ex.submit(fetch_struct_target, g, u) for g, u in TARGETS_UNIPROT.items()]
    for fut in as_completed(futs):
        g, rec = fut.result()
        struct_bundles[g] = rec
(CACHE / "structure_bundles.json").write_text(json.dumps(struct_bundles, indent=2), encoding="utf-8")
print(f"  Structures fetched: {len(struct_bundles)} (AF ok: {sum(1 for v in struct_bundles.values() if v['af_models']>0)}, RCSB>0: {sum(1 for v in struct_bundles.values() if v['rcsb_count']>0)})")

# Download 2 real PDB pairs (SIRT5 + ESR2) for real Kabsch/TM/lDDT & PoseBusters geometry validation
pdb_dir = CACHE / "pdbs"
pdb_dir.mkdir(exist_ok=True)
for gene, pdb_id in [("SIRT5", "3RIY"), ("ESR2", "1QKM")]:
    try:
        exp_txt = fetch_text(f"https://files.rcsb.org/download/{pdb_id}.pdb", timeout=20)
        (pdb_dir / f"{gene}_{pdb_id}_exp.pdb").write_text(exp_txt, encoding="utf-8")
        af_url = struct_bundles.get(gene, {}).get("af_pdb_url")
        if af_url:
            af_txt = fetch_text(af_url, timeout=20)
            (pdb_dir / f"{gene}_AF.pdb").write_text(af_txt, encoding="utf-8")
        print(f"  Downloaded {gene} exp ({pdb_id}) & AF PDBs.")
    except Exception as e:
        print(f"  PDB download warning for {gene}: {e}")

# 2. ClinicalTrials.gov API v2 for 14 clinical CONN targets
CT_TARGETS = ["SLC7A11", "CD40", "NFKB1", "SIRT5", "ODC1", "NAMPT", "PDCD1", "ORAI1", "ESR1", "ESR2", "HDAC1", "GLP1R", "GPR139", "ATP2A2"]
def fetch_ct(gene):
    url = f"https://clinicaltrials.gov/api/v2/studies?query.term={urllib.parse.quote(gene)}&pageSize=50&countTotal=true"
    try:
        d = fetch_json(url, timeout=20)
        studies = d.get("studies", [])
        phases, statuses, term_reasons = {}, {}, []
        durations_days = []
        for s in studies:
            ps = s.get("protocolSection", {})
            st = ps.get("statusModule", {})
            ds = ps.get("designModule", {})
            status = st.get("overallStatus", "UNKNOWN")
            statuses[status] = statuses.get(status, 0) + 1
            for ph in (ds.get("phases") or ["NA"]):
                phases[ph] = phases.get(ph, 0) + 1
            if st.get("whyStopped"):
                term_reasons.append(st["whyStopped"][:120])
            sd = (st.get("startDateStruct") or {}).get("date", "")
            cd = (st.get("primaryCompletionDateStruct") or st.get("completionDateStruct") or {}).get("date", "")
            if len(sd) >= 7 and len(cd) >= 7:
                try:
                    y1, m1 = int(sd[:4]), int(sd[5:7])
                    y2, m2 = int(cd[:4]), int(cd[5:7])
                    dm = (y2 - y1) * 12 + (m2 - m1)
                    if 0 < dm < 300:
                        durations_days.append(dm * 30.4)
                except Exception:
                    pass
        return gene, {
            "total_count": int(d.get("totalCount", len(studies))),
            "sampled": len(studies),
            "phases": phases,
            "statuses": statuses,
            "terminated_count": statuses.get("TERMINATED", 0) + statuses.get("WITHDRAWN", 0),
            "completed_count": statuses.get("COMPLETED", 0),
            "sample_why_stopped": term_reasons[:5],
            "durations_days": durations_days[:40],
        }
    except Exception as e:
        return gene, {"error": str(e)[:120]}

print("=== 2. Fetching ClinicalTrials.gov API v2 (14 targets) ===")
ct_bundles = {}
with ThreadPoolExecutor(max_workers=5) as ex:
    for g, rec in [f.result() for f in [ex.submit(fetch_ct, g) for g in CT_TARGETS]]:
        ct_bundles[g] = rec
(CACHE / "clinicaltrials_v2.json").write_text(json.dumps(ct_bundles, indent=2), encoding="utf-8")
print(f"  ClinicalTrials fetched: {sum(1 for v in ct_bundles.values() if 'total_count' in v)}/{len(CT_TARGETS)}")

# 3. OpenFDA FAERS expanded drugs + sex-stratified True-PS
FAERS_DRUGS = [
    "PEMBROLIZUMAB", "NIVOLUMAB", "TAMOXIFEN", "RALOXIFENE", "LETROZOLE",
    "ANASTROZOLE", "COLCHICINE", "SEMAGLUTIDE", "LIRAGLUTIDE", "METFORMIN",
    "LEVOTHYROXINE", "SULFASALAZINE", "VORINOSTAT", "VALPROIC ACID", "RAPAMYCIN",
    "EFLORNITHINE", "MEMANTINE", "RILUZOLE", "LITHIUM", "CANAKINUMAB",
]
def fetch_faers_drug(drug):
    q = urllib.parse.quote(f'patient.drug.medicinalproduct:"{drug}"')
    url = f"https://api.fda.gov/drug/event.json?search={q}&limit=100"
    try:
        d = fetch_json(url, timeout=20)
        total = int(d.get("meta", {}).get("results", {}).get("total", 0))
        res = d.get("results", [])
        true_ps, byst, f_ps, m_ps, age_lt50, age_50_69, age_70p = 0, 0, 0, 0, 0, 0, 0
        co_drugs = {}
        for r in res:
            pat = r.get("patient", {})
            sex = str(pat.get("patientsex", ""))
            age = pat.get("patientonsetage")
            age_unit = str(pat.get("patientonsetageunit", "801"))
            age_yr = None
            if age is not None and age_unit == "801":
                try:
                    age_yr = float(age)
                except Exception:
                    pass
            is_ps = False
            for dr in pat.get("drug", []):
                mp = str(dr.get("medicinalproduct", "")).upper()
                ch = str(dr.get("drugcharacterization", ""))
                if drug in mp:
                    if ch == "1":
                        is_ps = True
                elif mp:
                    co_drugs[mp] = co_drugs.get(mp, 0) + 1
            if is_ps:
                true_ps += 1
                if sex == "2":
                    f_ps += 1
                elif sex == "1":
                    m_ps += 1
                if age_yr is not None:
                    if age_yr < 50:
                        age_lt50 += 1
                    elif age_yr < 70:
                        age_50_69 += 1
                    else:
                        age_70p += 1
            else:
                byst += 1
        n = len(res)
        rate = true_ps / n if n > 0 else 0.0
        infl = (n / true_ps) if true_ps > 0 else float(n)
        top_co = sorted(co_drugs.items(), key=lambda x: -x[1])[:5]
        return drug, {
            "total_mentions": total, "sampled": n, "true_ps": true_ps, "bystander": byst,
            "true_ps_rate": rate, "bystander_inflation_ratio": infl,
            "female_true_ps": f_ps, "male_true_ps": m_ps,
            "age_lt50": age_lt50, "age_50_69": age_50_69, "age_70p": age_70p,
            "top_codrugs": top_co,
        }
    except Exception as e:
        return drug, {"error": str(e)[:120]}

print("=== 3. Fetching OpenFDA FAERS True-PS + Sex/Age/Polypharmacy (20 drugs) ===")
faers_ext = {}
for dr in FAERS_DRUGS:
    g, rec = fetch_faers_drug(dr)
    faers_ext[g] = rec
    time.sleep(0.22)
(CACHE / "faers_extended.json").write_text(json.dumps(faers_ext, indent=2), encoding="utf-8")
print(f"  FAERS live fetched: {sum(1 for v in faers_ext.values() if 'true_ps' in v)}/{len(FAERS_DRUGS)}")

# 4. gnomAD v4.1 GraphQL constraint for core genes (batch sequentially with polite throttle)
CORE_GENES_GNOMAD = [
    "SLC7A11", "CD40", "NFKB1", "NDUFS1", "FOXRED2", "TXNDC16", "SLC12A5", "STIM1", "NUP153",
    "SIRT5", "EIF5A", "ODC1", "PDCD1", "CD274", "LMNA", "NAMPT", "ATP2A2", "BRCA1", "BARD1",
    "OGG1", "PARP1", "SRL", "OAS1", "RNASEL", "RTCB", "KLHL40", "TRIM63", "FBXO32", "CRBN", "VHL",
    "ORAI1", "PRKAR2B", "CCDC71L", "PIK3CG", "KDM6A", "KDM5C", "DDX3X", "ESR1", "ESR2", "LIMD1",
    "ATP5F1B", "ATP2A1", "CD28", "GLP1R", "GPR139", "HDAC1", "ABAT", "ISG15",
]
def fetch_gnomad(gene):
    q = {
        "query": """
        query GeneConstraint($symbol: String!) {
          gene(gene_symbol: $symbol, reference_genome: GRCh38) {
            symbol
            gene_id
            gnomad_constraint {
              oe_lof
              oe_lof_upper
              pLI
              mis_z
              lof_z
              syn_z
            }
          }
        }
        """,
        "variables": {"symbol": gene},
    }
    try:
        d = fetch_json("https://gnomad.broadinstitute.org/api", timeout=15, post_data=q)
        g = (d.get("data") or {}).get("gene") or {}
        c = g.get("gnomad_constraint") or {}
        if c:
            return gene, {
                "gene_id": g.get("gene_id"),
                "oe_lof": c.get("oe_lof"),
                "loeuf": c.get("oe_lof_upper"),
                "pLI": c.get("pLI"),
                "mis_z": c.get("mis_z"),
                "lof_z": c.get("lof_z"),
            }
        return gene, {"status": "no_constraint"}
    except Exception as e:
        return gene, {"error": str(e)[:120]}

print("=== 4. Fetching gnomAD v4.1 Constraint (48 core genes) ===")
gnomad_bundles = {}
with ThreadPoolExecutor(max_workers=4) as ex:
    for g, rec in [f.result() for f in [ex.submit(fetch_gnomad, g) for g in CORE_GENES_GNOMAD]]:
        gnomad_bundles[g] = rec
(CACHE / "gnomad_v4_constraint.json").write_text(json.dumps(gnomad_bundles, indent=2), encoding="utf-8")
print(f"  gnomAD v4 constraint fetched: {sum(1 for v in gnomad_bundles.values() if v.get('loeuf') is not None)}/{len(CORE_GENES_GNOMAD)}")

# 5. AnAge Build 14 zip download
print("=== 5. Downloading AnAge Build 14 ===")
try:
    req = urllib.request.Request("https://genomics.senescence.info/species/dataset.zip", headers={"User-Agent": UA})
    raw = urllib.request.urlopen(req, timeout=25).read()
    zp = CACHE / "anage_dataset.zip"
    zp.write_bytes(raw)
    with zipfile.ZipFile(zp) as zf:
        zf.extractall(CACHE / "anage")
    print(f"  AnAge downloaded & extracted ({len(raw):,} bytes)")
except Exception as e:
    print(f"  AnAge warning: {e}")

# 6. Ensembl 1000G Phase 3 AMR & SAS LD for 8 key CONN20vE SNPs
SNPS_5POP = ["rs10774671", "rs4760125", "rs7398511", "rs34942769", "rs2228145", "rs429358", "rs7412", "rs1801133"]
def fetch_ld_pop(snp, pop):
    url = f"https://rest.ensembl.org/ld/human/{snp}/1000GENOMES:phase_3:{pop}?r2=0.5"
    try:
        d = fetch_json(url, timeout=15)
        if isinstance(d, list):
            return (snp, pop), {"n_proxies_r2_05": len(d), "n_proxies_r2_08": sum(1 for x in d if float(x.get("r2", 0)) >= 0.8)}
        return (snp, pop), {"n_proxies_r2_05": 0, "n_proxies_r2_08": 0}
    except Exception as e:
        return (snp, pop), {"error": str(e)[:80]}

print("=== 6. Fetching Ensembl 1000G Phase 3 AMR & SAS LD (8 SNPs x 2 pops) ===")
ld_amr_sas = {}
with ThreadPoolExecutor(max_workers=4) as ex:
    futs = [ex.submit(fetch_ld_pop, s, p) for s in SNPS_5POP for p in ("AMR", "SAS")]
    for fut in as_completed(futs):
        (s, p), rec = fut.result()
        ld_amr_sas.setdefault(s, {})[p] = rec
(CACHE / "ensembl_ld_amr_sas.json").write_text(json.dumps(ld_amr_sas, indent=2), encoding="utf-8")
print(f"  Ensembl AMR/SAS LD fetched for {len(ld_amr_sas)} SNPs.")
print("=== Stage 1 Complete ===")
