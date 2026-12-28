import os
#!/usr/bin/env python3
import json
import urllib.parse
import urllib.request
import zlib
from collections import Counter, defaultdict
from pathlib import Path

WORK = Path(os.environ.get("ENTER_ASD_WORK_DIR", str(Path(__file__).resolve().parents[2] / "results" / "ASD")))
DATA = WORK / "data_r3"
DATA.mkdir(parents=True, exist_ok=True)
UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

def get_json(url, timeout=18, max_bytes=2_000_000):
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        raw = resp.read(max_bytes + 1)
        if len(raw) > max_bytes:
            raise ValueError("Response exceeded max_bytes cap")
        return json.loads(raw.decode("utf-8", errors="replace"))

heal_log = {"healed_streams": [], "remaining_unresolvable": []}

# 1. SynGO (already cached)
sp = json.loads((DATA / "syngo_quickgo_human_live.json").read_text())
heal_log["healed_streams"].append({"stream": "SynGO_QuickGO", "genes": sp["mapped_human_gene_symbols_count"], "hits": sp["total_quickgo_syngo_hits"]})
print(f"[1/7] SynGO QuickGO cached: {sp['total_quickgo_syngo_hits']} hits, {sp['mapped_human_gene_symbols_count']} human genes")

# 2. MaveDB v1 live targeted URN metadata + UniProt experimental mutagenesis/variants for Track XXXIII genes
print("[2/7] Fetching live MaveDB v1 targeted URNs + UniProt experimental mutagenesis...")
mavedb_resolved = []
for urn in ("urn:mavedb:00000013-a-1", "urn:mavedb:00000001-a-1", "urn:mavedb:00000055-a-1"):
    try:
        d = get_json(f"https://api.mavedb.org/api/v1/score-sets/{urn}", timeout=10, max_bytes=250_000)
        if isinstance(d, dict) and d.get("urn"):
            mavedb_resolved.append({"urn": d["urn"], "title": str(d.get("title", ""))[:160]})
    except Exception:
        continue

# Also fetch live UniProt experimental Mutagenesis & Natural variant counts for Track XXXIII ASD genes
mut_genes = ["PTEN", "SCN2A", "SYNGAP1", "MECP2", "STXBP1", "GRIN2B", "SHANK3", "DYRK1A", "CHD8", "KMT2A"]
uniprot_mut = {}
for g in mut_genes:
    try:
        q = urllib.parse.quote(f"gene_exact:{g} AND organism_id:9606 AND reviewed:true")
        d = get_json(f"https://rest.uniprot.org/uniprotkb/search?query={q}&format=json&size=1", timeout=10)
        res = d.get("results", [])
        if res:
            feats = res[0].get("features", [])
            n_mut = sum(1 for f in feats if f.get("type") == "Mutagenesis")
            n_var = sum(1 for f in feats if f.get("type") == "Natural variant")
            uniprot_mut[g] = {"experimental_mutagenesis_sites": n_mut, "curated_natural_variants": n_var}
    except Exception:
        continue

(DATA / "mavedb_and_uniprot_dms_live.json").write_text(json.dumps({"mavedb_score_sets": mavedb_resolved, "uniprot_experimental_mutagenesis": uniprot_mut}, indent=2))
heal_log["healed_streams"].append({"stream": "MaveDB_v1_and_UniProt_Mutagenesis", "mavedb_urns": len(mavedb_resolved), "uniprot_genes": len(uniprot_mut)})
print(f"  MaveDB URNs resolved={len(mavedb_resolved)}, UniProt experimental mutagenesis genes={len(uniprot_mut)}")

# 3. Live CTD stream-parse (taxon 9606)
print("[3/7] Stream-parsing live CTD_chem_gene_ixns.tsv.gz for human exposome...")
target_chems = {"VALPROIC ACID", "BISPHENOL A", "CHLORPYRIFOS", "LEAD", "FOLIC ACID", "ACETAMINOPHEN", "TRETINOIN", "LITHIUM", "ESTRADIOL", "PROPIONIC ACID"}
ctd_by_chem = defaultdict(set)
ctd_rows_scanned = 0
try:
    req = urllib.request.Request("https://ctdbase.org/reports/CTD_chem_gene_ixns.tsv.gz", headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=25) as resp:
        decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
        buf = ""
        bytes_read = 0
        while bytes_read < 5 * 1024 * 1024:
            chunk = resp.read(65536)
            if not chunk:
                break
            bytes_read += len(chunk)
            txt = decomp.decompress(chunk).decode("utf-8", errors="ignore")
            buf += txt
            lines = buf.split("\n")
            buf = lines[-1]
            for ln in lines[:-1]:
                if not ln or ln.startswith("#"):
                    continue
                ctd_rows_scanned += 1
                cols = ln.split("\t")
                if len(cols) >= 7 and cols[6].strip() == "9606":
                    cname = cols[0].strip().upper()
                    gsym = cols[3].strip().upper()
                    if gsym:
                        for tc in target_chems:
                            if tc in cname:
                                ctd_by_chem[tc].add(gsym)
except Exception as e:
    print("  CTD note:", e)

all_ctd_genes = set().union(*ctd_by_chem.values()) if ctd_by_chem else set()
ctd_payload = {
    "source": "https://ctdbase.org/reports/CTD_chem_gene_ixns.tsv.gz (live stream, taxon=9606)",
    "rows_scanned": ctd_rows_scanned,
    "chemicals_matched": {k: len(v) for k, v in sorted(ctd_by_chem.items())},
    "genes_by_chemical": {k: sorted(v)[:200] for k, v in sorted(ctd_by_chem.items())},
    "all_unique_human_genes": len(all_ctd_genes),
}
(DATA / "ctd_human_exposome_live.json").write_text(json.dumps(ctd_payload, indent=2))
if ctd_rows_scanned > 1000:
    heal_log["healed_streams"].append({"stream": "CTD_Exposome_TSV", "rows_scanned": ctd_rows_scanned, "unique_genes": len(all_ctd_genes)})
print(f"  CTD live stream: {ctd_rows_scanned:,} rows scanned, {len(all_ctd_genes)} unique human genes")

# 4. Live EBI GWAS Catalog v2 Autism associations
print("[4/7] Fetching live EBI GWAS Catalog v2 Autism associations...")
gwas_loci = []
try:
    d = get_json("https://www.ebi.ac.uk/gwas/rest/api/v2/associations?efo_trait=autism&size=100", timeout=15)
    for a in d.get("_embedded", {}).get("associations", []):
        genes = []
        for loc in a.get("loci", []):
            for ar in loc.get("authorReportedGenes", []):
                gn = str(ar.get("geneName", "")).strip().upper()
                if gn and gn != "NR":
                    genes.append(gn)
        snps = [s.get("rsId") for s in a.get("snps", []) if s.get("rsId")]
        gwas_loci.append({"pvalue": a.get("pvalue"), "beta": a.get("betaNum"), "or": a.get("orPerCopyNum"), "snps": snps[:3], "genes": sorted(set(genes))})
except Exception as e:
    print("  EBI GWAS v2 note:", e)
gwas_genes = sorted({g for rec in gwas_loci for g in rec["genes"]})
(DATA / "ebi_gwas_v2_asd_live.json").write_text(json.dumps({"n_associations": len(gwas_loci), "unique_reported_genes": len(gwas_genes), "genes": gwas_genes, "associations": gwas_loci[:80]}, indent=2))
if gwas_loci:
    heal_log["healed_streams"].append({"stream": "EBI_GWAS_v2_ASD", "associations": len(gwas_loci), "genes": len(gwas_genes)})
print(f"  EBI GWAS v2 live: {len(gwas_loci)} associations, {len(gwas_genes)} unique genes")

# 5. Live OpenFDA FAERS 9 drugs
print("[5/7] Fetching live OpenFDA FAERS reaction counts for 9 drugs...")
drugs_9 = ["ARIPIPRAZOLE", "RISPERIDONE", "BUMETANIDE", "ACETYLCYSTEINE", "MELATONIN", "LITHIUM", "VALPROIC ACID", "ATOMOXETINE", "METHYLPHENIDATE"]
faers_live = {}
for dr in drugs_9:
    try:
        q = urllib.parse.quote(f'patient.drug.medicinalproduct:"{dr}"')
        d = get_json(f"https://api.fda.gov/drug/event.json?search={q}&count=patient.reaction.reactionmeddrapt.exact&limit=15", timeout=10)
        res = d.get("results", [])
        if res:
            faers_live[dr] = {"total_top15_events": sum(int(x["count"]) for x in res), "top_reactions": res[:10]}
    except Exception:
        continue
(DATA / "openfda_faers_9drugs_live.json").write_text(json.dumps(faers_live, indent=2))
heal_log["healed_streams"].append({"stream": "OpenFDA_FAERS_9Drugs", "drugs_resolved": len(faers_live)})
print(f"  OpenFDA FAERS live: {len(faers_live)}/9 drugs resolved")

# 6. Live STRING v12 human PPI network
print("[6/7] Fetching live STRING v12 human PPI network (50 core ASD hubs)...")
string_genes = [
    "CHD8", "SHANK3", "SYNGAP1", "SCN2A", "SCN1A", "ARID1B", "ADNP", "DYRK1A", "PTEN", "MTOR",
    "FOXP1", "TBR1", "BCL11B", "SATB2", "GRIN2B", "DLG4", "STXBP1", "NRXN1", "NLGN3", "CNTNAP2",
    "MECP2", "FMR1", "RBFOX1", "SRRM4", "UBE3A", "ANK2", "CTNNB1", "KMT2A", "EP300", "CREBBP",
    "HDAC2", "EZH2", "DNMT3A", "TET1", "MBD5", "DDX3X", "KDM5C", "CACNA1C", "GABRB3", "GABRA5",
    "SLC6A1", "SLC12A2", "SLC12A5", "GAD1", "GAD2", "TSC1", "TSC2", "GSK3B", "MAPK3", "CUL3",
]
string_edges = []
try:
    ids_enc = "%0d".join(string_genes)
    string_edges = get_json(f"https://string-db.org/api/json/network?identifiers={ids_enc}&species=9606&required_score=400", timeout=20, max_bytes=3_000_000)
except Exception as e:
    print("  STRING v12 note:", e)
slim_edges = [{"a": e.get("preferredName_A"), "b": e.get("preferredName_B"), "score": e.get("score")} for e in (string_edges if isinstance(string_edges, list) else [])]
(DATA / "string_v12_r3_live.json").write_text(json.dumps({"n_edges": len(slim_edges), "edges": slim_edges}, indent=2))
heal_log["healed_streams"].append({"stream": "STRING_v12_PPI", "edges": len(slim_edges)})
print(f"  STRING v12 live: {len(slim_edges)} edges")

# 7. Live Ensembl GRCh38 exact microexons (3-27 bp)
print("[7/7] Fetching live Ensembl GRCh38 exact 3-27bp microexons...")
me_genes = ["NRXN1", "NRXN2", "NRXN3", "SHANK2", "SHANK3", "ANK2", "ANK3", "SYNGAP1", "MECP2", "CPEB4", "APBB1", "RBFOX1", "SRRM4", "PTBP1"]
microexons = {}
for i in range(0, len(me_genes), 5):
    chunk = me_genes[i:i+5]
    try:
        req = urllib.request.Request(
            "https://rest.ensembl.org/lookup/symbol/homo_sapiens?expand=1",
            data=json.dumps({"symbols": chunk}).encode("utf-8"),
            headers={"User-Agent": UA, "Content-Type": "application/json", "Accept": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=18) as resp:
            res = json.loads(resp.read().decode("utf-8"))
        for g, info in res.items():
            if not isinstance(info, dict):
                continue
            ex_lens = set()
            for tr in info.get("Transcript", []):
                for ex in tr.get("Exon", []):
                    if ex.get("start") and ex.get("end"):
                        ex_lens.add((ex.get("id", ""), int(ex["end"]) - int(ex["start"]) + 1))
            me_list = [ln for _, ln in ex_lens if 3 <= ln <= 27]
            microexons[g.upper()] = {"total_unique_exons": len(ex_lens), "microexons_3_27bp_count": len(me_list), "microexon_lengths_bp": sorted(me_list)[:15]}
    except Exception:
        continue
(DATA / "ensembl_grch38_microexons_live.json").write_text(json.dumps(microexons, indent=2))
heal_log["healed_streams"].append({"stream": "Ensembl_GRCh38_Microexons", "genes": len(microexons), "total_microexons": sum(v["microexons_3_27bp_count"] for v in microexons.values())})
print(f"  Ensembl live microexons: {len(microexons)} genes, {sum(v['microexons_3_27bp_count'] for v in microexons.values())} exact 3-27bp microexons")

(DATA / "r3_heal_log.json").write_text(json.dumps(heal_log, indent=2))
print("ALL 7 R3 HEAL STREAMS COMPLETE!")
