#!/usr/bin/env python3
"""
Programme EC-2026 Series EMOL06 (EMOL06_R1) — Live Open-Access Public Data Harvester.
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

BASE_DIR = os.environ.get("EMOL06_WORK_DIR", str(Path(__file__).resolve().parents[2] / "results" / "EMOL06"))
CACHE_DIR = os.path.join(BASE_DIR, "cache")
for sub in ["cache", "results", "figures", "src", "tests"]:
    os.makedirs(os.path.join(BASE_DIR, sub), exist_ok=True)

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def curl_fetch(name, url, relpath, timeout=45, max_bytes=45_000_000, expect_json=False):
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
                "reason": f"CURL_RC_{r.returncode}:{(r.stderr or '').strip()[:100]}"}
    except Exception as exc:
        if os.path.exists(out_path):
            os.remove(out_path)
        return {"name": name, "relpath": relpath, "url": url, "status": "LIFTED_MISSING",
                "reason": f"EXC:{str(exc)[:100]}"}


def build_jobs():
    jobs = []

    # --- TRACK A: PROTACs & Molecular Glues ---
    for pdb_id in ["5T35", "6BOY", "6BN7", "6HAX", "6SIS", "7KHH", "6H0F"]:
        jobs.append((f"pdb_protac_{pdb_id}", f"https://files.rcsb.org/download/{pdb_id}.pdb",
                     f"structures/{pdb_id}.pdb", 45, False))
    for sym, tid in [("BRD4", "CHEMBL1163125"), ("AR", "CHEMBL1871"), ("ESR1", "CHEMBL206"),
                     ("CRBN", "CHEMBL3301390"), ("VHL", "CHEMBL3430885")]:
        jobs.append((f"chembl_protac_{sym}",
                     f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&pchembl_value__isnull=false&limit=250",
                     f"track_a/chembl_{sym}.json", 45, True))
    for nm in ["lenalidomide", "pomalidomide", "thalidomide", "iberdomide", "mezigdomide",
               "bavdegalutamide", "vepdegestrant", "dBET1", "MZ1", "ARV-825", "dBET6"]:
        safe = nm.replace("-", "_")
        jobs.append((f"pubchem_deg_{safe}",
                     f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{nm}/property/MolecularWeight,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,CanonicalSMILES/JSON",
                     f"track_a/pubchem_{safe}.json", 30, True))
    for sym, acc in [("CRBN", "Q96SW2"), ("VHL", "P40337"), ("MDM2", "Q00987"), ("BIRC2", "Q13490"),
                     ("BIRC3", "Q13489"), ("DCAF15", "Q66K64"), ("KEAP1", "Q14145"),
                     ("BRD4", "O60885"), ("AR", "P10275"), ("ESR1", "P03372")]:
        jobs.append((f"uniprot_{sym}_{acc}", f"https://rest.uniprot.org/uniprotkb/{acc}.json",
                     f"uniprot/{sym}_{acc}.json", 35, True))

    # --- TRACK B: RNA-Targeted Small Molecules ---
    for pdb_id in ["1F27", "1Y26", "2GDI", "3Q50", "4FE5", "4LVV", "1QD3", "1UTS", "5BTP"]:
        jobs.append((f"pdb_rna_{pdb_id}", f"https://files.rcsb.org/download/{pdb_id}.pdb",
                     f"structures/{pdb_id}.pdb", 45, False))
    jobs.append(("chembl_fda_protein_drugs",
                 "https://www.ebi.ac.uk/chembl/api/data/molecule.json?max_phase=4&molecule_type=Small+molecule&limit=350",
                 "track_b/chembl_fda_small_mols.json", 45, True))
    rna_binders = [
        "risdiplam", "branaplam", "linezolid", "gentamicin", "kanamycin", "neomycin",
        "streptomycin", "tobramycin", "paromomycin", "tetracycline", "erythromycin",
        "chloramphenicol", "doxorubicin", "mitoxantrone", "amiloride", "amikacin",
        "ribocil", "netilmicin", "puromycin", "anisomycin", "sparsomycin",
    ]
    for nm in rna_binders:
        jobs.append((f"pubchem_rna_{nm}",
                     f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{nm}/property/MolecularWeight,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,Charge,CanonicalSMILES/JSON",
                     f"track_b/pubchem_{nm}.json", 30, True))
    jobs.append(("hariboss_zenodo_meta", "https://zenodo.org/api/records/591637", "track_b/hariboss_zenodo.json", 30, True))

    # --- TRACK C: Natural Products, Phytochemicals & Herb-Drug Interactions ---
    jobs.append(("chembl_natural_products",
                 "https://www.ebi.ac.uk/chembl/api/data/molecule.json?natural_product=1&limit=400",
                 "track_c/chembl_natural_products.json", 45, True))
    jobs.append(("coconut_zenodo_meta", "https://zenodo.org/api/records/13692394", "track_c/coconut_zenodo.json", 30, True))
    jobs.append(("lotus_zenodo_meta", "https://zenodo.org/api/records/8175939", "track_c/lotus_zenodo.json", 30, True))
    botanicals = [
        "curcumin", "quercetin", "resveratrol", "epigallocatechin+gallate", "berberine",
        "silybin", "hyperforin", "piperine", "sulforaphane", "genistein",
        "apigenin", "luteolin", "baicalein", "kaempferol", "naringenin", "artemisinin",
    ]
    for nm in botanicals:
        safe = nm.replace("+", "_")
        jobs.append((f"pubchem_bot_{safe}",
                     f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{nm}/property/MolecularWeight,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,CanonicalSMILES/JSON",
                     f"track_c/pubchem_{safe}.json", 30, True))
    for sym, tid in [("CYP3A4", "CHEMBL340"), ("CYP2D6", "CHEMBL289"), ("CYP2C9", "CHEMBL3397"), ("CYP1A2", "CHEMBL3356")]:
        jobs.append((f"chembl_cyp_{sym}",
                     f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&pchembl_value__isnull=false&limit=250",
                     f"track_c/chembl_{sym}.json", 45, True))

    # --- TRACK D: Antimicrobial Resistance (CARD) & Gram-Negative Permeability ---
    jobs.append(("card_latest_ontology", "https://card.mcmaster.ca/latest/ontology", "track_d/card_ontology.tar.bz2", 60, False))
    for sym, tid in [("Ecoli_MIC", "CHEMBL354"), ("Paeruginosa_MIC", "CHEMBL348"), ("Saureus_MIC", "CHEMBL352"),
                     ("GyrB_enz", "CHEMBL4199"), ("FabI_enz", "CHEMBL3867"), ("LpxC_enz", "CHEMBL2364166")]:
        jobs.append((f"chembl_amr_{sym}",
                     f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&pchembl_value__isnull=false&limit=250",
                     f"track_d/chembl_{sym}.json", 45, True))
    for pdb_id in ["1BTL", "2OV5", "2XCT", "1VQQ"]:
        jobs.append((f"pdb_amr_{pdb_id}", f"https://files.rcsb.org/download/{pdb_id}.pdb",
                     f"structures/{pdb_id}.pdb", 45, False))

    # --- TRACK E: Metalloenzymes (MetalPDB) & Hansen Ames Mutagenicity ---
    jobs.append(("hansen_toxbenchmark_page", "https://doc.ml.tu-berlin.de/toxbenchmark/", "track_e/hansen_page.html", 35, False))
    jobs.append(("hansen_ames_csv_direct", "https://doc.ml.tu-berlin.de/toxbenchmark/smiles_cas_N6512.smi", "track_e/hansen_ames_6512.smi", 45, False))
    for sym, tid in [("CA2", "CHEMBL205"), ("CA9", "CHEMBL3594"), ("MMP2", "CHEMBL333"),
                     ("MMP9", "CHEMBL321"), ("HDAC6", "CHEMBL1865"), ("NOS2", "CHEMBL4481")]:
        jobs.append((f"chembl_met_{sym}",
                     f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&pchembl_value__isnull=false&limit=250",
                     f"track_e/chembl_{sym}.json", 45, True))
    for pdb_id in ["3HS4", "3IAI", "1GKC", "5EDU", "1M9M"]:
        jobs.append((f"pdb_met_{pdb_id}", f"https://files.rcsb.org/download/{pdb_id}.pdb",
                     f"structures/{pdb_id}.pdb", 45, False))
    for sym, acc in [("CA2", "P00918"), ("CA9", "Q16790"), ("MMP9", "P14780"), ("HDAC6", "Q9UBN7"), ("SOD1", "P00441")]:
        jobs.append((f"uniprot_{sym}_{acc}", f"https://rest.uniprot.org/uniprotkb/{acc}.json",
                     f"uniprot/{sym}_{acc}.json", 35, True))

    # --- TRACK F: Endogenous Metabolites (ChEBI/HMDB) & Mitochondrial Bioenergetics (MitoCarta 3.0) ---
    jobs.append(("mitocarta_3_0_xls",
                 "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls",
                 "track_f/Human_MitoCarta3_0.xls", 50, False))
    metabolites = [
        "adenosine+triphosphate", "nicotinamide+adenine+dinucleotide", "glutathione",
        "spermidine", "spermine", "putrescine", "folic+acid", "S-adenosylmethionine",
        "pyruvic+acid", "citric+acid", "succinic+acid", "lactic+acid",
        "dopamine", "serotonin", "histamine", "gamma-aminobutyric+acid",
        "glutamic+acid", "taurine", "carnitine", "creatine",
        "cholesterol", "cortisol", "estradiol", "testosterone", "retinoic+acid",
    ]
    for nm in metabolites:
        safe = nm.replace("+", "_").replace("-", "_")
        jobs.append((f"pubchem_metab_{safe}",
                     f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{nm}/property/MolecularWeight,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,CanonicalSMILES/JSON",
                     f"track_f/pubchem_metab_{safe}.json", 30, True))
    for sym, tid in [("ComplexI", "CHEMBL2363065"), ("ATP_Synthase", "CHEMBL2095182")]:
        jobs.append((f"chembl_mito_{sym}",
                     f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&pchembl_value__isnull=false&limit=250",
                     f"track_f/chembl_{sym}.json", 45, True))

    # OpenFDA FAERS sentinel profiles (Tracks C & F)
    faers_sentinels = [
        "METFORMIN", "LINEZOLID", "AMIODARONE", "ZIDOVUDINE", "DOXORUBICIN", "TAMOXIFEN",
        "WARFARIN", "CYCLOSPORINE", "TACROLIMUS", "SIMVASTATIN", "CLOPIDOGREL", "ATORVASTATIN",
        "LISINOPRIL", "OMEPRAZOLE", "LEVOTHYROXINE", "AMOXICILLIN", "TURMERIC", "GINKGO",
    ]
    for drug in faers_sentinels:
        safe = drug.lower()
        q = f'https://api.fda.gov/drug/event.json?search=patient.drug.medicinalproduct:"{drug}"&count=patient.reaction.reactionmeddrapt.exact&limit=100'
        jobs.append((f"openfda_faers_{safe}", q, f"track_f/faers_{safe}.json", 35, True))

    # Europe PMC 2024-2026 literature across all 6 tracks
    epmc_queries = {
        "track_a_protac": "PROTAC ternary complex cooperativity E3 ligase degradation PUB_YEAR:[2024 TO 2026]",
        "track_b_rna": "RNA-targeted small molecule splicing modulator riboswitch PUB_YEAR:[2024 TO 2026]",
        "track_c_np_hdi": "natural product herb-drug interaction CYP inhibition bioavailability PUB_YEAR:[2024 TO 2026]",
        "track_d_amr": "Gram-negative antibiotic accumulation antimicrobial resistance CARD PUB_YEAR:[2024 TO 2026]",
        "track_e_metallo_ames": "metalloenzyme inhibitor Ames mutagenicity nitrosamine carcinogenicity PUB_YEAR:[2024 TO 2026]",
        "track_f_mito_metab": "mitochondrial toxicity OXPHOS complex I uncoupling MitoCarta PUB_YEAR:[2024 TO 2026]",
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

    results.sort(key=lambda x: x["name"])
    ok = [r for r in results if r["status"] in ("DOWNLOADED", "CACHED")]
    miss = [r for r in results if r["status"] == "LIFTED_MISSING"]
    total_bytes = sum(r.get("bytes", 0) for r in ok)

    manifest = {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "suite": "EMOL06_R1",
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
    with open(os.path.join(CACHE_DIR, "PUBLIC_DATA_MANIFEST.json"), "w") as f:
        json.dump(manifest, f, indent=2)
    print(f"EMOL06 Harvest complete in {manifest['elapsed_sec']}s: "
          f"{len(ok)}/{len(results)} sealed ({manifest['total_mb']} MB), "
          f"{len(miss)} LIFTED_MISSING")
    for m in miss:
        print(f"  MISS {m['name']}: {m.get('reason','')[:90]}")


if __name__ == "__main__":
    main()
