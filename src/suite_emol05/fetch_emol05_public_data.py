#!/usr/bin/env python3
"""
Programme EC-2026 Series EMOL05 (EMOL05_R1) — Live Open-Access Public Data Harvester.
Strictly PUBLIC_DATA_ONLY = True. Every fetched file is SHA-256 sealed into
cache/PUBLIC_DATA_MANIFEST.json. Unavailable or oversized streams are explicitly
recorded as LIFTED_MISSING (never fabricated or zero-imputed).
"""
import concurrent.futures
import hashlib
import json
import os
import re
import subprocess
import time
import urllib.parse
from datetime import datetime, timezone

BASE_DIR = os.environ.get("EMOL05_WORK_DIR", str(Path(__file__).resolve().parents[2] / "results" / "EMOL05"))
CACHE_DIR = os.path.join(BASE_DIR, "cache")
os.makedirs(CACHE_DIR, exist_ok=True)

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def curl_fetch(name, url, relpath, timeout=40, max_bytes=45_000_000, expect_json=False):
    out_path = os.path.join(CACHE_DIR, relpath)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    if os.path.exists(out_path) and os.path.getsize(out_path) > 0:
        return {
            "name": name, "relpath": relpath, "url": url, "status": "CACHED",
            "bytes": os.path.getsize(out_path), "sha256": sha256_file(out_path),
        }
    cmd = [
        "curl", "-fsSL", "--retry", "2", "--retry-delay", "1",
        "--max-time", str(timeout), "-A", UA, "-o", out_path, url,
    ]
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout + 10)
        if r.returncode == 0 and os.path.exists(out_path) and os.path.getsize(out_path) > 0:
            sz = os.path.getsize(out_path)
            if sz > max_bytes:
                os.remove(out_path)
                return {"name": name, "relpath": relpath, "url": url, "status": "LIFTED_MISSING",
                        "reason": f"EXCEEDS_MAX_BYTES_{max_bytes}"}
            if expect_json:
                try:
                    with open(out_path, "r", encoding="utf-8", errors="replace") as f:
                        json.load(f)
                except Exception as exc:
                    os.remove(out_path)
                    return {"name": name, "relpath": relpath, "url": url, "status": "LIFTED_MISSING",
                            "reason": f"INVALID_JSON:{str(exc)[:80]}"}
            return {
                "name": name, "relpath": relpath, "url": url, "status": "DOWNLOADED",
                "bytes": sz, "sha256": sha256_file(out_path),
            }
        if os.path.exists(out_path):
            os.remove(out_path)
        return {"name": name, "relpath": relpath, "url": url, "status": "LIFTED_MISSING",
                "reason": f"CURL_RC_{r.returncode}:{(r.stderr or '').strip()[:120]}"}
    except Exception as exc:
        if os.path.exists(out_path):
            os.remove(out_path)
        return {"name": name, "relpath": relpath, "url": url, "status": "LIFTED_MISSING",
                "reason": f"EXC:{str(exc)[:120]}"}


def build_jobs():
    jobs = []

    # --- TRACK A: Covalent Warheads, RCSB PDB Cocrystals, UniProtKB, ChEMBL v35 ---
    covalent_targets = {
        "EGFR": "CHEMBL203", "BTK": "CHEMBL5251", "KRAS": "CHEMBL2189121",
        "JAK3": "CHEMBL2148", "FGFR4": "CHEMBL3973", "BTK_cov": "CHEMBL5251",
    }
    for sym, tid in [("EGFR", "CHEMBL203"), ("BTK", "CHEMBL5251"), ("KRAS", "CHEMBL2189121"),
                     ("JAK3", "CHEMBL2148"), ("FGFR4", "CHEMBL3973"), ("ERBB2", "CHEMBL1824")]:
        jobs.append((
            f"chembl_cov_ic50_{sym}",
            f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&standard_type=IC50&pchembl_value__isnull=false&limit=250",
            f"track_a/chembl_ic50_{sym}.json", 40, True,
        ))
        jobs.append((
            f"chembl_cov_ki_{sym}",
            f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&standard_type__in=Ki,Kd&pchembl_value__isnull=false&limit=200",
            f"track_a/chembl_ki_{sym}.json", 40, True,
        ))
    jobs.append((
        "chembl_covalent_mechanisms",
        "https://www.ebi.ac.uk/chembl/api/data/mechanism.json?action_type=INHIBITOR&limit=500",
        "track_a/chembl_mechanisms.json", 45, True,
    ))
    jobs.append((
        "chembl_kinact_ki_assays",
        "https://www.ebi.ac.uk/chembl/api/data/activity.json?standard_type__icontains=kinact&limit=500",
        "track_a/chembl_kinact_ki.json", 45, True,
    ))
    for pdb_id in ["6OIM", "4ZAU", "5P9J", "6LU7", "4K1L", "6V5P", "7L0D", "3QM4", "1OG5", "4GQS", "2H11",
                   "3SN6", "2RH1", "4DKL", "5C1M", "6CM4", "5VA1", "6C0V", "6VXH"]:
        jobs.append((
            f"rcsb_pdb_{pdb_id}",
            f"https://files.rcsb.org/download/{pdb_id}.pdb",
            f"structures/{pdb_id}.pdb", 45, False,
        ))

    # UniProtKB records across Tracks A, B, C, E, F
    uniprot_accs = {
        # Track A covalent targets
        "EGFR": "P00533", "BTK": "Q06187", "KRAS": "P01116", "JAK3": "P52333",
        "FGFR4": "P22455", "ERBB2": "P04626",
        # Track B membrane/GPCR/channel/transporter
        "HTR2A": "P28223", "HTR2B": "P41595", "OPRM1": "P35372", "DRD2": "P14416",
        "ADRB2": "P07550", "KCNH2": "Q12809", "SCN5A": "Q14524", "ABCB1": "P08183", "ABCG2": "Q9UNQ0",
        # Track C IDP/LLPS/amyloid
        "MAPT": "P10636", "FUS": "P35637", "TARDBP": "Q13148", "SNCA": "P37840",
        "NPM1": "P06748", "BRD4": "O60885", "TP53": "P04637", "MYC": "P01106",
        "TIA1": "P31483", "HNRNPA1": "P09651", "EWSR1": "Q01844", "HTT": "P42858",
        # Track E epigenetic/senolytic
        "EZH2": "Q15910", "HDAC1": "Q13547", "PRMT5": "O14744", "DOT1L": "Q8TEK3",
        "EHMT2": "Q96KQ7", "WDR5": "P61964", "BCL2L1": "Q07817", "NAMPT": "P43490", "SIRT1": "Q96EB6",
        # Track F PGx enzymes
        "CYP2D6": "P10635", "CYP2C9": "P11712", "CYP2C19": "P33261", "DPYD": "Q12882", "TPMT": "P51580",
    }
    for sym, acc in uniprot_accs.items():
        jobs.append((
            f"uniprot_{sym}_{acc}",
            f"https://rest.uniprot.org/uniprotkb/{acc}.json",
            f"uniprot/{sym}_{acc}.json", 35, True,
        ))

    # --- TRACK B: GtoPdb, GPCRdb, OPM, ChEMBL Membrane Targets ---
    for fname in ["targets_and_families.csv", "ligands.csv", "interactions.csv"]:
        jobs.append((
            f"gtopdb_{fname}",
            f"https://www.guidetopharmacology.org/DATA/{fname}",
            f"track_b/gtopdb_{fname}", 60, False,
        ))
    jobs.append(("gpcrdb_structures", "https://gpcrdb.org/services/structure/", "track_b/gpcrdb_structures.json", 45, True))
    jobs.append(("gpcrdb_receptors", "https://gpcrdb.org/services/receptorlist/", "track_b/gpcrdb_receptors.json", 45, True))
    jobs.append(("opm_primary_structures", "https://opm-back.cc.lehigh.edu/opm-backend/primary_structures?pageSize=250", "track_b/opm_primary_structures.json", 45, True))
    for pdb_id in ["3SN6", "2RH1", "4DKL", "5C1M", "6CM4", "5VA1", "6C0V", "6VXH"]:
        jobs.append((
            f"opm_pdb_{pdb_id}",
            f"https://opm-back.cc.lehigh.edu/opm-backend/primary_structures/pdbid/{pdb_id.lower()}",
            f"track_b/opm_{pdb_id}.json", 35, True,
        ))
    for sym, tid in [("HTR2A", "CHEMBL224"), ("HTR2B", "CHEMBL1833"), ("OPRM1", "CHEMBL233"),
                     ("DRD2", "CHEMBL217"), ("ADRB2", "CHEMBL210"), ("hERG", "CHEMBL240"),
                     ("Nav1_5", "CHEMBL1980"), ("ABCB1", "CHEMBL4302"), ("ABCG2", "CHEMBL5393")]:
        jobs.append((
            f"chembl_mem_{sym}",
            f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&pchembl_value__isnull=false&limit=250",
            f"track_b/chembl_{sym}.json", 45, True,
        ))

    # --- TRACK C: DisProt, MobiDB, PhaSePro, WALTZ-DB 2.0, AlphaFold DB v4, ChEMBL IDPs ---
    jobs.append((
        "disprot_human",
        "https://disprot.org/api/search?organism=Homo+sapiens&format=json&page_size=250",
        "track_c/disprot_human.json", 45, True,
    ))
    jobs.append((
        "phasepro_json",
        "https://phasepro.elte.hu/download_full.json",
        "track_c/phasepro_full.json", 45, True,
    ))
    jobs.append((
        "waltzdb_csv",
        "http://waltzdb.switchlab.org/sequences.csv",
        "track_c/waltzdb_sequences.csv", 45, False,
    ))
    idp_accs = ["P10636", "P35637", "Q13148", "P37840", "P06748", "O60885",
                "P04637", "P01106", "P31483", "P09651", "Q01844", "P42858"]
    for acc in idp_accs:
        jobs.append((
            f"mobidb_{acc}",
            f"https://mobidb.org/api/download?acc={acc}&format=json",
            f"track_c/mobidb_{acc}.json", 35, True,
        ))
        jobs.append((
            f"afdb_meta_{acc}",
            f"https://alphafold.ebi.ac.uk/api/prediction/{acc}",
            f"track_c/afdb_meta_{acc}.json", 35, True,
        ))
    for sym, tid in [("MAPT", "CHEMBL1293224"), ("SNCA", "CHEMBL6152"), ("MYC", "CHEMBL6130"), ("TP53", "CHEMBL4096")]:
        jobs.append((
            f"chembl_idp_{sym}",
            f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&pchembl_value__isnull=false&limit=200",
            f"track_c/chembl_idp_{sym}.json", 40, True,
        ))

    # --- TRACK D: CycPeptMPDB, ChEMBL Macrocycles & PPI targets, PubChem 3D ---
    jobs.append((
        "cycpeptmpdb_all",
        "http://cycpeptmpdb.com/static/CycPeptMPDB_Peptide_All.csv",
        "track_d/cycpeptmpdb_all.csv", 60, False,
    ))
    jobs.append((
        "cycpeptmpdb_download_page",
        "http://cycpeptmpdb.com/download/",
        "track_d/cycpeptmpdb_download.html", 30, False,
    ))
    jobs.append((
        "chembl_bro5_clinical",
        "https://www.ebi.ac.uk/chembl/api/data/molecule.json?molecule_properties__mw_freebase__gte=500&molecule_properties__mw_freebase__lte=1400&max_phase__gte=1&limit=500",
        "track_d/chembl_bro5_clinical.json", 45, True,
    ))
    for sym, tid in [("MDM2", "CHEMBL5023"), ("BCL2L1", "CHEMBL4625"), ("KEAP1", "CHEMBL2069156")]:
        jobs.append((
            f"chembl_ppi_{sym}",
            f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&pchembl_value__isnull=false&limit=250",
            f"track_d/chembl_ppi_{sym}.json", 45, True,
        ))
    macro_names = [
        "cyclosporine", "tacrolimus", "sirolimus", "erythromycin", "azithromycin",
        "clarithromycin", "vancomycin", "rifampicin", "simeprevir", "grazoprevir",
        "lorlatinib", "everolimus", "ivermectin", "amphotericin+B", "daptomycin",
    ]
    for nm in macro_names:
        safe = nm.replace("+", "_")
        jobs.append((
            f"pubchem_macro_{safe}",
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{nm}/property/MolecularWeight,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,CanonicalSMILES,IsomericSMILES/JSON",
            f"track_d/pubchem_{safe}.json", 30, True,
        ))

    # --- TRACK E: HAGR (DrugAge, GenAge, CellAge, LongevityMap), SGC Probes, ChEMBL Epigenetics ---
    jobs.append(("hagr_drugage_zip", "https://genomics.senescence.info/drugs/dataset.zip", "track_e/hagr_drugage.zip", 45, False))
    jobs.append(("hagr_genage_human_zip", "https://genomics.senescence.info/genes/human_genes.zip", "track_e/hagr_genage_human.zip", 45, False))
    jobs.append(("hagr_cellage_zip", "https://genomics.senescence.info/cells/cellAge.zip", "track_e/hagr_cellage.zip", 45, False))
    jobs.append(("hagr_longevity_zip", "https://genomics.senescence.info/longevity/longevity_genes.zip", "track_e/hagr_longevity.zip", 45, False))
    jobs.append(("sgc_probes_page", "https://www.thesgc.org/sgc-chemical-probes", "track_e/sgc_probes.html", 40, False))
    for sym, tid in [("BRD4", "CHEMBL1163125"), ("EZH2", "CHEMBL2189110"), ("HDAC1", "CHEMBL325"),
                     ("PRMT5", "CHEMBL1795116"), ("DOT1L", "CHEMBL1795117"), ("EHMT2", "CHEMBL6032"),
                     ("WDR5", "CHEMBL1075104"), ("SIRT1", "CHEMBL4506"), ("NAMPT", "CHEMBL1744525")]:
        jobs.append((
            f"chembl_epi_{sym}",
            f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&pchembl_value__isnull=false&limit=250",
            f"track_e/chembl_epi_{sym}.json", 45, True,
        ))

    # --- TRACK F: CPIC, FDA DILIrank 2.0, OpenFDA FAERS, Europe PMC ---
    jobs.append((
        "cpic_data_tsv",
        "https://raw.githubusercontent.com/cpicpgx/cpic-data/main/data.tsv",
        "track_f/cpic_data.tsv", 40, False,
    ))
    jobs.append((
        "cpic_repo_contents",
        "https://api.github.com/repos/cpicpgx/cpic-data/contents",
        "track_f/cpic_repo_contents.json", 35, True,
    ))
    jobs.append((
        "fda_dilirank_page",
        "https://www.fda.gov/science-research/liver-toxicity-knowledge-base-ltkb/drug-induced-liver-injury-rank-dilirank-20-dataset",
        "track_f/fda_dilirank_page.html", 40, False,
    ))
    # OpenFDA FAERS event counts for DILI / PGx / Ion-channel sentinel drugs
    faers_drugs = [
        "ACETAMINOPHEN", "AMOXICILLIN", "ISONIAZID", "VALPROIC+ACID", "DICLOFENAC",
        "CARBAMAZEPINE", "ALLOPURINOL", "ABACAVIR", "CLOPIDOGREL", "WARFARIN",
        "SIMVASTATIN", "CODEINE", "TAMOXIFEN", "AZATHIOPRINE", "FLUOROURACIL",
        "AMIODARONE", "HALOPERIDOL", "IBRUTINIB", "OSIMERTINIB", "SOTORASIB",
        "METFORMIN", "LISINOPRIL", "LEVOTHYROXINE", "OMEPRAZOLE",
    ]
    for drug in faers_drugs:
        safe = drug.replace("+", "_").lower()
        q_total = f'https://api.fda.gov/drug/event.json?search=patient.drug.medicinalproduct:"{drug}"&count=patient.reaction.reactionmeddrapt.exact&limit=100'
        jobs.append((f"openfda_faers_{safe}", q_total, f"track_f/faers_{safe}.json", 35, True))

    # Europe PMC 2024-2026 queries across Tracks A-F for HardFilterEvidenceRetriever 2.0
    epmc_queries = {
        "track_a_covalent": "covalent inhibitor cysteine kinact/KI selectivity PUB_YEAR:[2024 TO 2026]",
        "track_b_gpcr_bias": "GPCR biased agonism beta-arrestin G-protein coupling PUB_YEAR:[2024 TO 2026]",
        "track_c_idp_llps": "intrinsically disordered protein liquid-liquid phase separation small molecule PUB_YEAR:[2024 TO 2026]",
        "track_d_macrocycle": "cyclic peptide macrocycle chameleonic membrane permeability PUB_YEAR:[2024 TO 2026]",
        "track_e_epi_senolytic": "epigenetic chemical probe chromatin senolytic longevity PUB_YEAR:[2024 TO 2026]",
        "track_f_pgx_dili": "pharmacogenomics CPIC star allele drug-induced liver injury DILIrank PUB_YEAR:[2024 TO 2026]",
    }
    for key, q in epmc_queries.items():
        enc = urllib.parse.quote(q)
        jobs.append((
            f"epmc_{key}",
            f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={enc}&format=json&pageSize=50&resultType=core",
            f"literature/epmc_{key}.json", 35, True,
        ))

    return jobs


def main():
    t0 = time.time()
    jobs = build_jobs()
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        futs = [ex.submit(curl_fetch, name, url, rel, to, 45_000_000, ej)
                for (name, url, rel, to, ej) in jobs]
        for f in concurrent.futures.as_completed(futs):
            results.append(f.result())

    # Secondary discovery: parse FDA DILIrank 2.0 Excel/CSV link & SGC CSV link & CycPeptMPDB CSV link if HTML was fetched
    extra_jobs = []
    dili_html = os.path.join(CACHE_DIR, "track_f/fda_dilirank_page.html")
    if os.path.exists(dili_html):
        txt = open(dili_html, "r", encoding="utf-8", errors="replace").read()
        # Look for media download link on FDA page
        matches = re.findall(r'href="([^"]*(?:media/\d+/download|dilirank[^"]*\.(?:xlsx|xls|csv)))"', txt, re.I)
        for idx, m in enumerate(matches[:3]):
            url = m if m.startswith("http") else f"https://www.fda.gov{m}"
            extra_jobs.append((f"fda_dilirank_file_{idx}", url, f"track_f/fda_dilirank_2_0_{idx}.xlsx", 45, False))

    sgc_html = os.path.join(CACHE_DIR, "track_e/sgc_probes.html")
    if os.path.exists(sgc_html):
        txt = open(sgc_html, "r", encoding="utf-8", errors="replace").read()
        matches = re.findall(r'href="([^"]*\.(?:csv|xlsx|json))"', txt, re.I)
        for idx, m in enumerate(matches[:3]):
            url = m if m.startswith("http") else f"https://www.thesgc.org{m}"
            ext = m.split(".")[-1].lower()[:4]
            extra_jobs.append((f"sgc_probes_file_{idx}", url, f"track_e/sgc_probes_{idx}.{ext}", 40, False))

    cyc_html = os.path.join(CACHE_DIR, "track_d/cycpeptmpdb_download.html")
    if os.path.exists(cyc_html) and not os.path.exists(os.path.join(CACHE_DIR, "track_d/cycpeptmpdb_all.csv")):
        txt = open(cyc_html, "r", encoding="utf-8", errors="replace").read()
        matches = re.findall(r'href="([^"]*\.csv)"', txt, re.I)
        for idx, m in enumerate(matches[:3]):
            url = m if m.startswith("http") else f"http://cycpeptmpdb.com/{m.lstrip('/')}"
            extra_jobs.append((f"cycpeptmpdb_discovered_{idx}", url, f"track_d/cycpeptmpdb_disc_{idx}.csv", 45, False))

    # Also fetch AlphaFold v4 PDB for key IDP proteins from their metadata JSON
    for acc in ["P10636", "P35637", "Q13148", "P37840", "P04637", "P01106"]:
        mp = os.path.join(CACHE_DIR, f"track_c/afdb_meta_{acc}.json")
        if os.path.exists(mp):
            try:
                arr = json.load(open(mp))
                if isinstance(arr, list) and arr and "pdbUrl" in arr[0]:
                    extra_jobs.append((f"afdb_pdb_{acc}", arr[0]["pdbUrl"], f"track_c/afdb_{acc}.pdb", 40, False))
            except Exception:
                pass

    if extra_jobs:
        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
            futs = [ex.submit(curl_fetch, name, url, rel, to, 45_000_000, ej)
                    for (name, url, rel, to, ej) in extra_jobs]
            for f in concurrent.futures.as_completed(futs):
                results.append(f.result())

    results.sort(key=lambda x: x["name"])
    ok = [r for r in results if r["status"] in ("DOWNLOADED", "CACHED")]
    miss = [r for r in results if r["status"] == "LIFTED_MISSING"]
    total_bytes = sum(r.get("bytes", 0) for r in ok)

    manifest = {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "suite": "EMOL05_R1",
        "public_data_only": True,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_sec": round(time.time() - t0, 2),
        "n_total_jobs": len(results),
        "n_sealed_files": len(ok),
        "n_lifted_missing": len(miss),
        "total_bytes": total_bytes,
        "total_mb": round(total_bytes / (1024 * 1024), 2),
        "files": results,
    }
    manifest_path = os.path.join(CACHE_DIR, "PUBLIC_DATA_MANIFEST.json")
    with open(manifest_path, "w") as f:
        json.dump(manifest, f, indent=2)
    print(f"EMOL05 Harvest complete in {manifest['elapsed_sec']}s: "
          f"{len(ok)}/{len(results)} sealed ({manifest['total_mb']} MB), "
          f"{len(miss)} LIFTED_MISSING")
    if miss:
        print("LIFTED_MISSING summary:")
        for m in miss[:20]:
            print(f"  - {m['name']}: {m.get('reason', '')[:90]}")


if __name__ == "__main__":
    main()
