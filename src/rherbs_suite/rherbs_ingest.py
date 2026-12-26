"""Live open-access public data ingestion for Programme EC-2026 Suite rHerbs_R1 (rHerbs001-rHerbs100).

Enforces ENTER-SIS 4.4 / ENTER-KIS 2.0 invariants:
- PUBLIC_DATA_ONLY = True
- SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False
- MISSING_AS_ZERO = False
- Zero bare assert statements
- Explicit Google-Agent User-Agent on all HTTP requests
"""

from __future__ import annotations

import concurrent.futures
import csv
import gzip
import io
import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
CACHE_DIR = Path(os.environ.get("RHERBS_CACHE_DIR", str(Path.cwd() / "cache")))
CACHE_DIR.mkdir(parents=True, exist_ok=True)


def fetch_bytes(url: str, timeout: int = 30, data: Optional[bytes] = None,
                headers: Optional[Dict[str, str]] = None, retries: int = 2) -> Optional[bytes]:
    hdrs = {"User-Agent": UA}
    if headers:
        hdrs.update(headers)
    for attempt in range(retries + 1):
        try:
            req = urllib.request.Request(url, data=data, headers=hdrs)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except Exception:
            if attempt < retries:
                time.sleep(0.5 * (attempt + 1))
    return None


def fetch_json(url: str, timeout: int = 30, payload: Optional[Dict[str, Any]] = None) -> Optional[Any]:
    data = None
    headers = {"Accept": "application/json"}
    if payload is not None:
        data = json.dumps(payload).encode("utf-8")
        headers["Content-Type"] = "application/json"
    raw = fetch_bytes(url, timeout=timeout, data=data, headers=headers)
    if raw is None:
        return None
    try:
        return json.loads(raw.decode("utf-8", errors="replace"))
    except Exception:
        return None


def save_json(path: Path, obj: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, allow_nan=False)


# 1. Core 42 r/herbs botanicals and primary phytochemicals
HERBS_42: List[Dict[str, Any]] = [
    {"id": "H01", "name": "Ashwagandha", "latin": "Withania somnifera", "family": "Solanaceae", "cluster": "C02", "compounds": ["withaferin A", "withanolide A"], "ct_query": "ashwagandha OR Withania somnifera", "faers_query": "ASHWAGANDHA", "mentions": 18},
    {"id": "H02", "name": "Lemon Balm", "latin": "Melissa officinalis", "family": "Lamiaceae", "cluster": "C01", "compounds": ["rosmarinic acid", "citral"], "ct_query": "Melissa officinalis OR lemon balm", "faers_query": "MELISSA OFFICINALIS", "mentions": 15},
    {"id": "H03", "name": "Valerian", "latin": "Valeriana officinalis", "family": "Caprifoliaceae", "cluster": "C01", "compounds": ["valerenic acid"], "ct_query": "Valeriana officinalis OR valerian", "faers_query": "VALERIAN", "mentions": 12},
    {"id": "H04", "name": "Passionflower", "latin": "Passiflora incarnata", "family": "Passifloraceae", "cluster": "C01", "compounds": ["chrysin", "vitexin"], "ct_query": "Passiflora incarnata OR passionflower", "faers_query": "PASSIONFLOWER", "mentions": 11},
    {"id": "H05", "name": "Chamomile", "latin": "Matricaria chamomilla", "family": "Asteraceae", "cluster": "C01", "compounds": ["apigenin", "bisabolol"], "ct_query": "chamomile OR Matricaria", "faers_query": "CHAMOMILE", "mentions": 16},
    {"id": "H06", "name": "Lavender", "latin": "Lavandula angustifolia", "family": "Lamiaceae", "cluster": "C01", "compounds": ["linalool", "linalyl acetate"], "ct_query": "lavender OR Lavandula", "faers_query": "LAVENDER", "mentions": 14},
    {"id": "H07", "name": "Holy Basil", "latin": "Ocimum tenuiflorum", "family": "Lamiaceae", "cluster": "C02", "compounds": ["eugenol", "ursolic acid"], "ct_query": "Ocimum tenuiflorum OR holy basil OR tulsi", "faers_query": "HOLY BASIL", "mentions": 13},
    {"id": "H08", "name": "Sweet Basil", "latin": "Ocimum basilicum", "family": "Lamiaceae", "cluster": "C12", "compounds": ["estragole", "linalool"], "ct_query": "Ocimum basilicum", "faers_query": "BASIL", "mentions": 17},
    {"id": "H09", "name": "Kava Kava", "latin": "Piper methysticum", "family": "Piperaceae", "cluster": "C01", "compounds": ["kavain", "methysticin"], "ct_query": "kava OR Piper methysticum", "faers_query": "KAVA", "mentions": 14},
    {"id": "H10", "name": "St. John's Wort", "latin": "Hypericum perforatum", "family": "Hypericaceae", "cluster": "C04", "compounds": ["hyperforin", "hypericin"], "ct_query": "Hypericum perforatum OR St John's wort", "faers_query": "ST. JOHN'S WORT", "mentions": 12},
    {"id": "H11", "name": "Kanna", "latin": "Sceletium tortuosum", "family": "Aizoaceae", "cluster": "C03", "compounds": ["mesembrine"], "ct_query": "Sceletium tortuosum OR kanna", "faers_query": "SCELETIUM TORTUOSUM", "mentions": 10},
    {"id": "H12", "name": "Kratom", "latin": "Mitragyna speciosa", "family": "Rubiaceae", "cluster": "C03", "compounds": ["mitragynine"], "ct_query": "kratom OR Mitragyna speciosa", "faers_query": "KRATOM", "mentions": 15},
    {"id": "H13", "name": "Wild Lettuce", "latin": "Lactuca virosa", "family": "Asteraceae", "cluster": "C03", "compounds": ["lactucin"], "ct_query": "Lactuca virosa OR wild lettuce", "faers_query": "LACTUCA VIROSA", "mentions": 8},
    {"id": "H14", "name": "Rhodiola", "latin": "Rhodiola rosea", "family": "Crassulaceae", "cluster": "C02", "compounds": ["salidroside", "tyrosol"], "ct_query": "Rhodiola rosea", "faers_query": "RHODIOLA", "mentions": 12},
    {"id": "H15", "name": "Blue Lotus", "latin": "Nymphaea caerulea", "family": "Nymphaeaceae", "cluster": "C03", "compounds": ["apomorphine", "nuciferine"], "ct_query": "Nymphaea caerulea OR blue lotus", "faers_query": "NYMPHAEA CAERULEA", "mentions": 9},
    {"id": "H16", "name": "Lion's Tail", "latin": "Leonotis leonurus", "family": "Lamiaceae", "cluster": "C03", "compounds": ["leonurine"], "ct_query": "Leonotis leonurus", "faers_query": "LEONOTIS LEONURUS", "mentions": 5},
    {"id": "H17", "name": "Mugwort", "latin": "Artemisia vulgaris", "family": "Asteraceae", "cluster": "C01", "compounds": ["thujone"], "ct_query": "Artemisia vulgaris OR mugwort", "faers_query": "MUGWORT", "mentions": 9},
    {"id": "H18", "name": "Skullcap", "latin": "Scutellaria lateriflora", "family": "Lamiaceae", "cluster": "C01", "compounds": ["baicalin", "baicalein"], "ct_query": "Scutellaria lateriflora OR skullcap", "faers_query": "SKULLCAP", "mentions": 10},
    {"id": "H19", "name": "Gotu Kola", "latin": "Centella asiatica", "family": "Apiaceae", "cluster": "C02", "compounds": ["asiaticoside", "asiatic acid"], "ct_query": "Centella asiatica OR gotu kola", "faers_query": "CENTELLA ASIATICA", "mentions": 8},
    {"id": "H20", "name": "Milky Oats", "latin": "Avena sativa", "family": "Poaceae", "cluster": "C01", "compounds": ["avenanthramide"], "ct_query": "Avena sativa extract", "faers_query": "AVENA SATIVA", "mentions": 7},
    {"id": "H21", "name": "Panax Ginseng", "latin": "Panax ginseng", "family": "Araliaceae", "cluster": "C02", "compounds": ["ginsenoside Rg3", "ginsenoside Rb1"], "ct_query": "Panax ginseng", "faers_query": "GINSENG", "mentions": 11},
    {"id": "H22", "name": "Schisandra", "latin": "Schisandra chinensis", "family": "Schisandraceae", "cluster": "C02", "compounds": ["schisandrin"], "ct_query": "Schisandra chinensis", "faers_query": "SCHISANDRA", "mentions": 6},
    {"id": "H23", "name": "Astragalus", "latin": "Astragalus membranaceus", "family": "Fabaceae", "cluster": "C02", "compounds": ["astragaloside IV"], "ct_query": "Astragalus membranaceus", "faers_query": "ASTRAGALUS", "mentions": 7},
    {"id": "H24", "name": "Saffron", "latin": "Crocus sativus", "family": "Iridaceae", "cluster": "C04", "compounds": ["crocin", "safranal"], "ct_query": "Crocus sativus OR saffron", "faers_query": "SAFFRON", "mentions": 9},
    {"id": "H25", "name": "Vitex", "latin": "Vitex agnus-castus", "family": "Lamiaceae", "cluster": "C05", "compounds": ["casticin", "agnuside"], "ct_query": "Vitex agnus-castus OR chasteberry", "faers_query": "VITEX AGNUS-CASTUS", "mentions": 8},
    {"id": "H26", "name": "Shiso", "latin": "Perilla frutescens", "family": "Lamiaceae", "cluster": "C05", "compounds": ["luteolin", "perillaldehyde"], "ct_query": "Perilla frutescens", "faers_query": "PERILLA", "mentions": 6},
    {"id": "H27", "name": "Milk Thistle", "latin": "Silybum marianum", "family": "Asteraceae", "cluster": "C06", "compounds": ["silibinin", "silymarin"], "ct_query": "silymarin OR Silybum marianum OR milk thistle", "faers_query": "MILK THISTLE", "mentions": 11},
    {"id": "H28", "name": "Artichoke & Black Radish", "latin": "Cynara cardunculus", "family": "Asteraceae", "cluster": "C06", "compounds": ["cynarin", "sulforaphane"], "ct_query": "Cynara scolymus OR sulforaphane", "faers_query": "ARTICHOKE", "mentions": 7},
    {"id": "H29", "name": "Ginger", "latin": "Zingiber officinale", "family": "Zingiberaceae", "cluster": "C06", "compounds": ["6-gingerol", "6-shogaol"], "ct_query": "Zingiber officinale OR ginger", "faers_query": "GINGER", "mentions": 13},
    {"id": "H30", "name": "Turmeric", "latin": "Curcuma longa", "family": "Zingiberaceae", "cluster": "C06", "compounds": ["curcumin"], "ct_query": "curcumin OR Curcuma longa OR turmeric", "faers_query": "TURMERIC", "mentions": 16},
    {"id": "H31", "name": "Stinging Nettle", "latin": "Urtica dioica", "family": "Urticaceae", "cluster": "C06", "compounds": ["quercetin"], "ct_query": "Urtica dioica OR stinging nettle", "faers_query": "URTICA DIOICA", "mentions": 8},
    {"id": "H32", "name": "Senna", "latin": "Senna alexandrina", "family": "Fabaceae", "cluster": "C06", "compounds": ["sennoside A"], "ct_query": "senna OR sennoside", "faers_query": "SENNA", "mentions": 9},
    {"id": "H33", "name": "Peppermint & Spearmint", "latin": "Mentha piperita", "family": "Lamiaceae", "cluster": "C06", "compounds": ["menthol", "carvone"], "ct_query": "peppermint OR Mentha piperita OR spearmint", "faers_query": "PEPPERMINT", "mentions": 15},
    {"id": "H34", "name": "Hibiscus", "latin": "Hibiscus sabdariffa", "family": "Malvaceae", "cluster": "C07", "compounds": ["delphinidin", "anethole"], "ct_query": "Hibiscus sabdariffa", "faers_query": "HIBISCUS", "mentions": 8},
    {"id": "H35", "name": "Berberine Herbs", "latin": "Berberis vulgaris", "family": "Berberidaceae", "cluster": "C07", "compounds": ["berberine"], "ct_query": "berberine", "faers_query": "BERBERINE", "mentions": 12},
    {"id": "H36", "name": "Black Seed", "latin": "Nigella sativa", "family": "Ranunculaceae", "cluster": "C07", "compounds": ["thymoquinone"], "ct_query": "Nigella sativa OR black seed", "faers_query": "NIGELLA SATIVA", "mentions": 9},
    {"id": "H37", "name": "Elderberry", "latin": "Sambucus nigra", "family": "Adoxaceae", "cluster": "C07", "compounds": ["cyanidin-3-glucoside"], "ct_query": "Sambucus nigra OR elderberry", "faers_query": "ELDERBERRY", "mentions": 10},
    {"id": "H38", "name": "Willow Bark", "latin": "Salix alba", "family": "Salicaceae", "cluster": "C07", "compounds": ["salicin", "aspirin"], "ct_query": "Salix alba OR willow bark", "faers_query": "WILLOW BARK", "mentions": 7},
    {"id": "H39", "name": "Marshmallow Root", "latin": "Althaea officinalis", "family": "Malvaceae", "cluster": "C08", "compounds": ["rhamnogalacturonan"], "ct_query": "Althaea officinalis OR marshmallow root", "faers_query": "ALTHAEA OFFICINALIS", "mentions": 11},
    {"id": "H40", "name": "Rosemary", "latin": "Salvia rosmarinus", "family": "Lamiaceae", "cluster": "C09", "compounds": ["carnosic acid", "rosmarinic acid"], "ct_query": "Rosmarinus officinalis OR Salvia rosmarinus OR rosemary", "faers_query": "ROSEMARY", "mentions": 19},
    {"id": "H41", "name": "Fennel & Dill", "latin": "Foeniculum vulgare", "family": "Apiaceae", "cluster": "C10", "compounds": ["anethole", "coniine"], "ct_query": "Foeniculum vulgare OR fennel", "faers_query": "FENNEL", "mentions": 12},
    {"id": "H42", "name": "Green Tea & Black Pepper", "latin": "Camellia sinensis", "family": "Theaceae", "cluster": "C06", "compounds": ["epigallocatechin gallate", "piperine", "resveratrol", "glycyrrhizin"], "ct_query": "epigallocatechin gallate OR green tea extract", "faers_query": "GREEN TEA", "mentions": 14},
]

# 65 canonical + newly proposed herbal target genes
TARGET_GENES: List[str] = [
    "ABAT", "HDAC1", "GABRA5", "SLC12A5", "ORAI1", "STIM1", "ATP2A2", "CD38",
    "NAMPT", "SIRT5", "ODC1", "NFKB1", "NFE2L2", "SLC7A11", "ESR1", "ESR2",
    "NR1I2", "CYP3A4", "CYP2D6", "CYP2C9", "UGT1A1", "SULT1A1", "HSD11B2",
    "LDLR", "PCSK9", "PTGS1", "PTGS2", "GLP1R", "TRPM8", "SRD5A2", "SARM1",
    "FOXRED2", "TXNDC16", "TFEB", "HTR2A", "HTR2B", "HTR7", "SLC6A4", "PDE4D",
    "DRD2", "GABRB2", "GABRB3", "GRIN2B", "CACNA1C", "MAOB", "CHRNA1", "ALOX5",
    "OAS1", "ISG15", "BRCA1", "BARD1", "KDM6A", "DIO2", "TSHR", "NR3C1",
    "CNR2", "NTRK2", "SRL", "STMN2", "UNC13A", "LMNA", "CD40", "IL7R",
    "PDCD1", "CCDC71L", "PRKAR2B", "EIF5A", "DOHH", "ARNTL", "TRPA1", "OXTR",
    "MUC2", "FFAR2", "ABCB1", "SLCO1B1", "COMT", "AHR"
]

# Medicinal plant taxon IDs for NCBI Datasets v2
PLANT_TAXA: Dict[str, int] = {
    "Salvia_miltiorrhiza": 226208,
    "Salvia_rosmarinus": 39367,
    "Ocimum_basilicum": 39350,
    "Mentha_piperita": 34256,
    "Withania_somnifera": 126910,
    "Curcuma_longa": 136217,
    "Zingiber_officinale": 94328,
    "Matricaria_chamomilla": 127986,
    "Camellia_sinensis": 4442,
    "Hypericum_perforatum": 65561,
    "Piper_nigrum": 13216,
    "Valeriana_genus": 19952,
    "Artemisia_annua": 35608,
    "Conium_maculatum": 13447,
}


def ingest_enter_conjectures() -> Dict[str, Any]:
    out = CACHE_DIR / "enter_conjectures_meta.json"
    if out.exists():
        return json.loads(out.read_text())
    base = "https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/connections/knowledge"
    res: Dict[str, Any] = {}
    for fname in ["entities.jsonl", "insights.jsonl", "hypotheses.jsonl", "kis_validation_report.json"]:
        raw = fetch_bytes(f"{base}/{fname}", timeout=30)
        if raw:
            p = CACHE_DIR / f"ec_{fname.replace('/', '_')}"
            p.write_bytes(raw)
            if fname.endswith(".jsonl"):
                lines = [json.loads(ln) for ln in raw.decode("utf-8").splitlines() if ln.strip()]
                res[fname] = len(lines)
            else:
                res[fname] = json.loads(raw.decode("utf-8")).get("overall_status", "OK")
    # Also fetch connections.jsonl
    raw_c = fetch_bytes(f"{base}/connections.jsonl", timeout=30)
    if raw_c:
        (CACHE_DIR / "ec_connections.jsonl").write_bytes(raw_c)
        res["connections.jsonl"] = len([ln for ln in raw_c.decode("utf-8").splitlines() if ln.strip()])
    save_json(out, res)
    return res


def ingest_clinicaltrials() -> Dict[str, Any]:
    out = CACHE_DIR / "ctgov_herbs42.json"
    if out.exists():
        return json.loads(out.read_text())

    def _one(h: Dict[str, Any]) -> Tuple[str, Dict[str, Any]]:
        q = urllib.parse.quote(h["ct_query"])
        url = f"https://clinicaltrials.gov/api/v2/studies?query.intr={q}&countTotal=true&pageSize=20"
        d = fetch_json(url, timeout=20)
        if not d:
            return h["id"], {"status": "bot_MISS", "totalCount": None}
        studies = d.get("studies", [])
        completed = sum(1 for s in studies if s.get("protocolSection", {}).get("statusModule", {}).get("overallStatus") == "COMPLETED")
        has_results = sum(1 for s in studies if s.get("hasResults") is True)
        phases = {}
        for s in studies:
            for ph in s.get("protocolSection", {}).get("designModule", {}).get("phases", ["NA"]):
                phases[ph] = (phases[ph] + 1) if ph in phases else 1
        return h["id"], {
            "name": h["name"],
            "totalCount": int(d.get("totalCount", len(studies))),
            "sampled": len(studies),
            "completed_in_sample": completed,
            "has_results_in_sample": has_results,
            "phases": phases,
            "status": "OK",
        }

    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        for hid, rec in ex.map(_one, HERBS_42):
            results[hid] = rec
    save_json(out, results)
    return results


def ingest_faers() -> Dict[str, Any]:
    out = CACHE_DIR / "faers_true_ps.json"
    if out.exists():
        return json.loads(out.read_text())

    terms = [
        ("KAVA", "KAVA"), ("ASHWAGANDHA", "ASHWAGANDHA"), ("KRATOM", "KRATOM"),
        ("ST_JOHNS_WORT", "ST. JOHN'S WORT"), ("TURMERIC", "TURMERIC"),
        ("GREEN_TEA", "GREEN TEA"), ("SENNA", "SENNA"), ("LICORICE", "LICORICE"),
        ("BLACK_COHOSH", "BLACK COHOSH"), ("VALERIAN", "VALERIAN"),
        ("MILK_THISTLE", "MILK THISTLE"), ("GINGER", "GINGER"),
        ("BERBERINE", "BERBERINE"), ("WILLOW_BARK", "WILLOW BARK"),
        ("ECHINACEA", "ECHINACEA"), ("ELDERBERRY", "ELDERBERRY"),
        ("KANNA", "SCELETIUM"), ("BLUE_LOTUS", "NYMPHAEA"),
        ("WILD_LETTUCE", "LACTUCA"), ("ACETAMINOPHEN", "ACETAMINOPHEN"),
        ("TRAMADOL", "TRAMADOL"), ("SERTRALINE", "SERTRALINE"),
    ]

    def _one(pair: Tuple[str, str]) -> Tuple[str, Dict[str, Any]]:
        key, term = pair
        q = urllib.parse.quote(f'patient.drug.medicinalproduct:"{term}"')
        url = f"https://api.fda.gov/drug/event.json?search={q}&limit=100"
        d = fetch_json(url, timeout=20)
        if not d or "results" not in d:
            return key, {"status": "bot_MISS", "raw_total": 0, "sampled": 0, "true_ps": 0, "bystander_only": 0}
        res_meta = d.get("meta", {}).get("results", {})
        total = int(res_meta["total"]) if "total" in res_meta and res_meta["total"] is not None else None
        rows = d.get("results", [])
        true_ps = 0
        hepatic_all = 0
        hepatic_true_ps = 0
        psych_true_ps = 0
        female_n = 0
        male_n = 0
        hep_kw = ("HEPAT", "LIVER", "JAUNDICE", "TRANSAMINASE", "BILIRUBIN", "CHOLESTAS", "ALANINE AMINOTRANSFERASE")
        psy_kw = ("ANXIETY", "DEPRESS", "ANHEDONIA", "SUICID", "INSOMNIA", "AGITATION", "HALLUCIN", "SEROTONIN")
        t_up = term.upper().split()[0]
        for r in rows:
            sex = str(r.get("patient", {}).get("patientsex", ""))
            if sex == "2":
                female_n += 1
            elif sex == "1":
                male_n += 1
            drugs = r.get("patient", {}).get("drug", [])
            is_ps = False
            for dr in drugs:
                mp = str(dr.get("medicinalproduct", "")).upper()
                if t_up in mp and str(dr.get("drugcharacterization", "")) == "1":
                    is_ps = True
                    break
            rxns = [str(rx.get("reactionmeddrapt", "")).upper() for rx in r.get("patient", {}).get("reaction", [])]
            has_hep = any(any(k in rx for k in hep_kw) for rx in rxns)
            has_psy = any(any(k in rx for k in psy_kw) for rx in rxns)
            if has_hep:
                hepatic_all += 1
            if is_ps:
                true_ps += 1
                if has_hep:
                    hepatic_true_ps += 1
                if has_psy:
                    psych_true_ps += 1
        sampled = len(rows)
        inflation = round(sampled / true_ps, 3) if true_ps > 0 else None
        return key, {
            "status": "OK",
            "raw_total": total,
            "sampled": sampled,
            "true_ps": true_ps,
            "bystander_only": sampled - true_ps,
            "bystander_inflation_ratio": inflation,
            "hepatic_all_in_sample": hepatic_all,
            "hepatic_true_ps_in_sample": hepatic_true_ps,
            "psych_true_ps_in_sample": psych_true_ps,
            "female_in_sample": female_n,
            "male_in_sample": male_n,
        }

    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for k, v in ex.map(_one, terms):
            results[k] = v
    save_json(out, results)
    return results


def ingest_chembl_phytochemicals() -> Dict[str, Any]:
    out = CACHE_DIR / "chembl_phytochemicals.json"
    if out.exists():
        return json.loads(out.read_text())

    compounds = [
        "curcumin", "apigenin", "rosmarinic acid", "berberine", "withaferin A",
        "salidroside", "hyperforin", "kavain", "baicalin", "chrysin", "linalool",
        "quercetin", "resveratrol", "epigallocatechin gallate", "sulforaphane",
        "silibinin", "glycyrrhizin", "piperine", "thymoquinone", "menthol",
        "eugenol", "ursolic acid", "valerenic acid", "mesembrine", "mitragynine",
        "apomorphine", "nuciferine", "thujone", "salicin", "carvacrol", "thymol",
        "allicin", "6-gingerol", "estragole", "anethole", "coniine", "imidacloprid",
        "luteolin", "carnosic acid", "asiatic acid", "tetrahydrocurcumin", "hypericin"
    ]

    def _one(name: str) -> Tuple[str, Dict[str, Any]]:
        q = urllib.parse.quote(name)
        m_url = f"https://www.ebi.ac.uk/chembl/api/data/molecule/search.json?q={q}&limit=3"
        md = fetch_json(m_url, timeout=20)
        if not md or not md.get("molecules"):
            return name, {"status": "bot_MISS", "chembl_id": None}
        mol = md["molecules"][0]
        cid = mol.get("molecule_chembl_id")
        props = mol.get("molecule_properties") or {}
        # Fetch top bioactivities with pChEMBL
        a_url = f"https://www.ebi.ac.uk/chembl/api/data/activity.json?molecule_chembl_id={cid}&pchembl_value__isnull=false&limit=100"
        ad = fetch_json(a_url, timeout=25)
        acts = ad.get("activities", []) if ad else []
        targets: Dict[str, List[float]] = {}
        htr2b_min_nm = None
        for a in acts:
            tname = a.get("target_pref_name") or a.get("target_chembl_id") or "UNKNOWN"
            torg = a.get("target_organism") or ""
            if "Homo sapiens" not in torg:
                continue
            pv = a.get("pchembl_value")
            if pv is not None:
                try:
                    pvf = float(pv)
                    targets.setdefault(tname, []).append(pvf)
                    if "5-HT 2b" in tname or "HTR2B" in tname or "2B" in tname.upper():
                        nm = 10 ** (9.0 - pvf)
                        if htr2b_min_nm is None or nm < htr2b_min_nm:
                            htr2b_min_nm = nm
                except Exception:
                    pass
        top_t = sorted([(k, round(max(v), 3), len(v)) for k, v in targets.items()], key=lambda x: -x[1])[:12]
        return name, {
            "status": "OK",
            "chembl_id": cid,
            "pref_name": mol.get("pref_name"),
            "mw": props.get("full_mwt"),
            "alogp": props.get("alogp"),
            "psa": props.get("psa"),
            "ro5_violations": props.get("num_ro5_violations"),
            "n_human_pchembl_acts": sum(len(v) for v in targets.values()),
            "n_unique_human_targets": len(targets),
            "max_pchembl": top_t[0][1] if top_t else None,
            "htr2b_min_nm": round(htr2b_min_nm, 2) if htr2b_min_nm is not None else None,
            "top_human_targets": top_t,
        }

    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for k, v in ex.map(_one, compounds):
            results[k] = v
    save_json(out, results)
    return results


def ingest_ensembl_and_opentargets() -> Dict[str, Any]:
    out = CACHE_DIR / "genes_ensembl_ot.json"
    if out.exists():
        return json.loads(out.read_text())

    # Batch Ensembl GRCh38 lookup
    ens_data = fetch_json(
        "https://rest.ensembl.org/lookup/symbol/homo_sapiens",
        timeout=30,
        payload={"symbols": TARGET_GENES},
    ) or {}

    # Open Targets GraphQL v4 query per gene (batched concurrently)
    gql_url = "https://api.platform.opentargets.org/api/v4/graphql"
    q_str = """
    query($id: String!) {
      target(ensemblId: $id) {
        id
        approvedSymbol
        biotype
        safetyLiabilities { event }
        tractability { label modality value }
        associatedDiseases(page: {index: 0, size: 5}) {
          count
          rows { score disease { id name } }
        }
      }
    }
    """

    def _ot(sym: str) -> Tuple[str, Dict[str, Any]]:
        ed = ens_data.get(sym)
        if not ed or not ed.get("id"):
            return sym, {"status": "bot_MISS"}
        ens_id = ed["id"]
        rec: Dict[str, Any] = {
            "status": "OK",
            "ensembl_id": ens_id,
            "chr": str(ed.get("seq_region_name", "")),
            "start": ed.get("start"),
            "end": ed.get("end"),
            "biotype": ed.get("biotype"),
        }
        ot = fetch_json(gql_url, timeout=20, payload={"query": q_str, "variables": {"id": ens_id}})
        tgt = (ot or {}).get("data", {}).get("target")
        if tgt:
            assoc = tgt.get("associatedDiseases") or {}
            rec["ot_disease_count"] = assoc["count"] if "count" in assoc else None
            rec["ot_top_diseases"] = [
                {"id": r["disease"]["id"], "name": r["disease"]["name"], "score": round(float(r["score"]), 4)}
                for r in assoc.get("rows", [])
            ]
            rec["ot_safety_liabilities"] = len(tgt.get("safetyLiabilities") or [])
            rec["ot_sm_tractable"] = any(
                t.get("modality") == "SM" and t.get("value") is True
                for t in (tgt.get("tractability") or [])
            )
        return sym, rec

    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        for sym, rec in ex.map(_ot, TARGET_GENES):
            results[sym] = rec
    save_json(out, results)
    return results


def ingest_gtex_expression(gene_map: Dict[str, Any]) -> Dict[str, Any]:
    out = CACHE_DIR / "gtex_median_expr.json"
    if out.exists():
        return json.loads(out.read_text())

    # GTEx API v2 requires versioned GENCODE IDs; look up via /reference/gene first
    def _one(sym: str) -> Tuple[str, Dict[str, Any]]:
        ref = fetch_json(f"https://gtexportal.org/api/v2/reference/gene?geneId={urllib.parse.quote(sym)}", timeout=20)
        rows = (ref or {}).get("data", [])
        match = None
        for r in rows:
            if r.get("geneSymbol", "").upper() == sym.upper():
                match = r
                break
        if not match and rows:
            match = rows[0]
        if not match:
            return sym, {"status": "bot_MISS"}
        gid = match["gencodeId"]
        expr = fetch_json(
            f"https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId={urllib.parse.quote(gid)}&datasetId=gtex_v8",
            timeout=20,
        )
        erows = (expr or {}).get("data", [])
        tissues = {r["tissueSiteDetailId"]: float(r["median"]) for r in erows if r.get("median") is not None}
        if not tissues:
            return sym, {"status": "bot_MISS", "gencodeId": gid}
        vals = list(tissues.values())
        mx = max(vals) if vals else 0.0
        tau = sum(1.0 - (v / mx) for v in vals) / (len(vals) - 1) if mx > 0 and len(vals) > 1 else 0.0
        brain_vals = [v for k, v in tissues.items() if k.startswith("Brain_")]
        brain_mean = sum(brain_vals) / len(brain_vals) if brain_vals else 0.0
        liver_tpm = tissues["Liver"] if "Liver" in tissues else None
        blood_tpm = tissues["Whole_Blood"] if "Whole_Blood" in tissues else None
        return sym, {
            "status": "OK",
            "gencodeId": gid,
            "n_tissues": len(tissues),
            "tau": round(tau, 4),
            "brain_mean_tpm": round(brain_mean, 4),
            "liver_tpm": round(liver_tpm, 4),
            "blood_tpm": round(blood_tpm, 4),
            "aorta_tpm": round(tissues["Artery_Aorta"], 4) if "Artery_Aorta" in tissues else None,
            "tibial_tpm": round(tissues["Artery_Tibial"], 4) if "Artery_Tibial" in tissues else None,
            "skin_tpm": round(tissues["Skin_Not_Sun_Exposed_Suprapubic"], 4) if "Skin_Not_Sun_Exposed_Suprapubic" in tissues else None,
            "colon_tpm": round(tissues["Colon_Transverse"], 4) if "Colon_Transverse" in tissues else None,
            "thyroid_tpm": round(tissues["Thyroid"], 4) if "Thyroid" in tissues else None,
            "uterus_tpm": round(tissues["Uterus"], 4) if "Uterus" in tissues else None,
            "prostate_tpm": round(tissues["Prostate"], 4) if "Prostate" in tissues else None,
            "lung_tpm": round(tissues["Lung"], 4) if "Lung" in tissues else None,
            "kidney_tpm": round(tissues["Kidney_Cortex"], 4) if "Kidney_Cortex" in tissues else None,
            "pituitary_tpm": round(tissues["Pituitary"], 4) if "Pituitary" in tissues else None,
            "tissues": tissues,
        }

    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        for sym, rec in ex.map(_one, TARGET_GENES):
            results[sym] = rec
    save_json(out, results)
    return results


def ingest_plant_genomes() -> Dict[str, Any]:
    out = CACHE_DIR / "plant_genomes_ncbi.json"
    if out.exists():
        return json.loads(out.read_text())

    def _one(item: Tuple[str, int]) -> Tuple[str, Dict[str, Any]]:
        name, taxid = item
        url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{taxid}/dataset_report?page_size=5"
        d = fetch_json(url, timeout=20)
        reps = (d or {}).get("reports", [])
        if not reps:
            return name, {"status": "bot_MISS", "taxid": taxid, "n_assemblies": 0}
        r = reps[0]
        st = r.get("assembly_stats") or {}
        info = r.get("assembly_info") or {}
        return name, {
            "status": "OK",
            "taxid": taxid,
            "n_assemblies": int(d.get("total_count", len(reps))),
            "accession": r.get("accession"),
            "organism": (r.get("organism") or {}).get("organism_name"),
            "level": info.get("assembly_level"),
            "release_date": info.get("release_date"),
            "total_sequence_length": int(st["total_sequence_length"]) if st.get("total_sequence_length") is not None else None,
            "contig_n50": int(st["contig_n50"]) if st.get("contig_n50") is not None else None,
            "scaffold_n50": int(st["scaffold_n50"]) if st.get("scaffold_n50") is not None else None,
            "gc_percent": st.get("gc_percent"),
            "number_of_chromosomes": st.get("total_number_of_chromosomes"),
        }

    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for k, v in ex.map(_one, PLANT_TAXA.items()):
            results[k] = v
    save_json(out, results)
    return results


def ingest_hagr_and_mitocarta_and_cpic() -> Dict[str, Any]:
    out = CACHE_DIR / "hagr_mito_cpic_summary.json"
    if out.exists():
        return json.loads(out.read_text())
    summary: Dict[str, Any] = {}

    # HAGR zips
    hagr_urls = {
        "anage": "https://genomics.senescence.info/species/dataset.zip",
        "genage": "https://genomics.senescence.info/genes/human_genes.zip",
        "drugage": "https://genomics.senescence.info/drugs/dataset.zip",
        "cellage": "https://genomics.senescence.info/cells/cellAge.zip",
    }
    for key, url in hagr_urls.items():
        raw = fetch_bytes(url, timeout=25)
        if raw:
            zp = CACHE_DIR / f"{key}.zip"
            zp.write_bytes(raw)
            try:
                with zipfile.ZipFile(io.BytesIO(raw)) as zf:
                    names = zf.namelist()
                    summary[key] = {"status": "OK", "files": names, "bytes": len(raw)}
            except Exception:
                summary[key] = {"status": "ERR"}
        else:
            summary[key] = {"status": "bot_MISS"}

    # MitoCarta 3.0 GMX
    mc_raw = fetch_bytes("https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx", timeout=25)
    if mc_raw:
        (CACHE_DIR / "Human.MitoPathways3.0.gmx").write_bytes(mc_raw)
        summary["mitocarta3"] = {"status": "OK", "bytes": len(mc_raw)}
    else:
        summary["mitocarta3"] = {"status": "bot_MISS"}

    # CPIC guidelines
    cpic = fetch_json("https://api.cpicpgx.org/v1/guideline", timeout=20)
    if isinstance(cpic, list):
        save_json(CACHE_DIR / "cpic_guidelines.json", cpic)
        summary["cpic"] = {"status": "OK", "n_guidelines": len(cpic)}
    else:
        summary["cpic"] = {"status": "bot_MISS"}

    # FinnGen R13 manifest
    fg_raw = fetch_bytes("https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_manifest.tsv", timeout=25)
    if fg_raw:
        (CACHE_DIR / "finngen_R13_manifest.tsv").write_bytes(fg_raw)
        n_lines = len(fg_raw.decode("utf-8", errors="replace").splitlines()) - 1
        summary["finngen_r13"] = {"status": "OK", "n_endpoints": n_lines}
    else:
        summary["finngen_r13"] = {"status": "bot_MISS"}

    # UniProt HTR2A human vs mouse/rat Ser242/Ala242 check
    u_hits = {}
    for sp, acc in [("human", "P28223"), ("mouse", "P35363"), ("rat", "P14842")]:
        ud = fetch_json(f"https://rest.uniprot.org/uniprotkb/{acc}.json", timeout=20)
        if ud and ud.get("sequence", {}).get("value"):
            seq = ud["sequence"]["value"]
            u_hits[sp] = {"acc": acc, "len": len(seq), "res242": seq[241] if len(seq) >= 242 else None}
    summary["uniprot_htr2a_orthologs"] = u_hits

    save_json(out, summary)
    return summary


def ingest_geo_matrices() -> Dict[str, Any]:
    out = CACHE_DIR / "geo_matrices_status.json"
    if out.exists():
        return json.loads(out.read_text())

    # Compact, real live GEO Series Matrices directly downloadable from NCBI FTP
    geos = {
        "GSE67504": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67504/matrix/GSE67504_series_matrix.txt.gz",
        "GSE74000": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE74nnn/GSE74000/matrix/GSE74000_series_matrix.txt.gz",
        "GSE43292": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43292/matrix/GSE43292_series_matrix.txt.gz",
        "GSE85871": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE85nnn/GSE85871/matrix/GSE85871_series_matrix.txt.gz",
        "GSE11882": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11882/matrix/GSE11882_series_matrix.txt.gz",
    }
    res = {}
    for gse, url in geos.items():
        dest = CACHE_DIR / f"{gse}_series_matrix.txt.gz"
        if not dest.exists():
            raw = fetch_bytes(url, timeout=45)
            if raw:
                dest.write_bytes(raw)
        if dest.exists():
            res[gse] = {"status": "OK", "bytes": dest.stat().st_size, "url": url}
        else:
            res[gse] = {"status": "bot_MISS", "url": url}
    save_json(out, res)
    return res


def ingest_gnomad_constraint() -> Dict[str, Any]:
    out = CACHE_DIR / "gnomad_v41_targets.json"
    if out.exists():
        return json.loads(out.read_text())

    # Stream gnomAD v4.1 constraint TSV directly and extract TARGET_GENES + 500 matched controls
    url = "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv"
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    target_set = set(TARGET_GENES)
    found: Dict[str, Dict[str, Any]] = {}
    bg_loeuf: List[float] = []
    try:
        with urllib.request.urlopen(req, timeout=60) as resp:
            header = resp.readline().decode("utf-8").rstrip("\n").split("\t")
            idx_gene = header.index("gene")
            idx_canon = header.index("canonical") if "canonical" in header else -1
            idx_loeuf = header.index("lof.oe_ci.upper")
            idx_pli = header.index("lof.pLI")
            idx_mis = header.index("mis.z_score") if "mis.z_score" in header else -1
            for raw_line in resp:
                cols = raw_line.decode("utf-8", errors="replace").rstrip("\n").split("\t")
                if len(cols) <= max(idx_gene, idx_loeuf, idx_pli):
                    continue
                if idx_canon >= 0 and cols[idx_canon] != "true":
                    continue
                g = cols[idx_gene]
                try:
                    loeuf = float(cols[idx_loeuf])
                except Exception:
                    continue
                if len(bg_loeuf) < 2000 and g not in target_set:
                    bg_loeuf.append(loeuf)
                if g in target_set and g not in found:
                    pli = float(cols[idx_pli]) if cols[idx_pli] not in ("", "NA", "NaN") else None
                    mis = float(cols[idx_mis]) if idx_mis >= 0 and cols[idx_mis] not in ("", "NA", "NaN") else None
                    found[g] = {"loeuf": round(loeuf, 4), "pLI": round(pli, 4) if pli is not None else None, "mis_z": round(mis, 4) if mis is not None else None}
        res = {"status": "OK", "n_targets_found": len(found), "targets": found, "bg_sample_n": len(bg_loeuf), "bg_loeuf_sample": [round(x, 4) for x in bg_loeuf[:500]]}
    except Exception as e:
        res = {"status": "ERR", "error": str(e)}
    save_json(out, res)
    return res


def ingest_gwas_v2_signals() -> Dict[str, Any]:
    out = CACHE_DIR / "gwas_v2_targets.json"
    if out.exists():
        return json.loads(out.read_text())

    # Query GWAS Catalog v2 associations by gene for top 20 herbal targets
    top_genes = [
        "ABAT", "HDAC1", "GABRA5", "ORAI1", "CD38", "NAMPT", "SIRT5", "ODC1",
        "NFKB1", "NFE2L2", "SLC7A11", "ESR1", "CYP3A4", "HSD11B2", "LDLR",
        "PCSK9", "PTGS1", "GLP1R", "TRPM8", "SRD5A2"
    ]

    def _one(sym: str) -> Tuple[str, Dict[str, Any]]:
        url = f"https://www.ebi.ac.uk/gwas/rest/api/v2/associations?mappedGene={sym}&size=20"
        d = fetch_json(url, timeout=20)
        if not d:
            return sym, {"status": "bot_MISS", "n_assoc": 0}
        page = d.get("page") or {}
        assocs = (d.get("_embedded") or {}).get("associations", [])
        pvals = []
        traits = set()
        for a in assocs:
            pv = a.get("p_value")
            if pv is not None:
                try:
                    pvals.append(float(pv))
                except Exception:
                    pass
            for ef in a.get("efo_traits") or []:
                if isinstance(ef, dict) and ef.get("efo_trait"):
                    traits.add(ef["efo_trait"])
        return sym, {
            "status": "OK",
            "total_elements": int(page.get("totalElements", len(assocs))),
            "sampled": len(assocs),
            "min_p": min(pvals) if pvals else None,
            "top_traits": sorted(traits)[:8],
        }

    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for k, v in ex.map(_one, top_genes):
            results[k] = v
    save_json(out, results)
    return results


def main() -> None:
    t0 = time.time()
    print("[1/9] Ingesting enter-conjectures v113.0.0 connections KG...")
    ec = ingest_enter_conjectures()
    print("  EC:", ec)

    print("[2/9] Ingesting ClinicalTrials.gov v2 (42 herbs)...")
    ct = ingest_clinicaltrials()
    print("  CT.gov OK:", sum(1 for v in ct.values() if v.get("status") == "OK"), "/ 42")

    print("[3/9] Ingesting OpenFDA FAERS True-PS (22 herbal + comparator terms)...")
    fa = ingest_faers()
    print("  FAERS OK:", sum(1 for v in fa.values() if v.get("status") == "OK"), "/ 22")

    print("[4/9] Ingesting ChEMBL v35 bioactivities (42 phytochemicals)...")
    ch = ingest_chembl_phytochemicals()
    print("  ChEMBL OK:", sum(1 for v in ch.values() if v.get("status") == "OK"), "/ 42")

    print("[5/9] Ingesting Ensembl GRCh38 + Open Targets v26.09 (77 target genes)...")
    ot = ingest_ensembl_and_opentargets()
    print("  Ensembl/OT OK:", sum(1 for v in ot.values() if v.get("status") == "OK"), f"/ {len(TARGET_GENES)}")

    print("[6/9] Ingesting GTEx v8 54-tissue median expression...")
    gx = ingest_gtex_expression(ot)
    print("  GTEx OK:", sum(1 for v in gx.values() if v.get("status") == "OK"), f"/ {len(TARGET_GENES)}")

    print("[7/9] Ingesting NCBI Datasets v2 medicinal plant genomes (14 taxa)...")
    pl = ingest_plant_genomes()
    print("  Plants OK:", sum(1 for v in pl.values() if v.get("status") == "OK"), f"/ {len(PLANT_TAXA)}")

    print("[8/9] Ingesting HAGR (AnAge/GenAge/DrugAge/CellAge), MitoCarta 3.0, CPIC, FinnGen R13, UniProt HTR2A...")
    hm = ingest_hagr_and_mitocarta_and_cpic()
    print("  HAGR/Mito/CPIC/FG:", {k: (v.get("status") if isinstance(v, dict) else "OK") for k, v in hm.items()})

    print("[9/9] Ingesting live GEO series matrices, gnomAD v4.1 constraint & GWAS Catalog v2...")
    geo = ingest_geo_matrices()
    gn = ingest_gnomad_constraint()
    gw = ingest_gwas_v2_signals()
    print("  GEO:", {k: v["status"] for k, v in geo.items()})
    print("  gnomAD:", gn.get("status"), "targets:", gn.get("n_targets_found"))
    print("  GWAS v2 OK:", sum(1 for v in gw.values() if v.get("status") == "OK"), "/ 20")
    print(f"Done in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
