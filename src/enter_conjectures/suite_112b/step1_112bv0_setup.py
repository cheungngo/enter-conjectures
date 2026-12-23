"""Study 112Bv0 (R3): Cross-Suite Contract, Public-Data Eligibility, Method Crosswalk & Backbone Lock."""
from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path
from typing import Any, Dict, List

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from common import (
        ANCHOR_MODULES,
        ANCHORS_60,
        CACHE_DIR,
        CGR_V2_MODULE_ROLES,
        COMPOUNDS_7,
        CONFIG_DIR,
        CONTRACT,
        GENE_TO_MODULE,
        HYPOTHESES_16,
        RESULTS_DIR,
        download_file,
        ensure_dirs,
        get_enter_genomics_versions,
        http_get_json,
        utc_now,
        write_strict_json,
    )
else:
    from .common import (
        ANCHOR_MODULES,
        ANCHORS_60,
        CACHE_DIR,
        CGR_V2_MODULE_ROLES,
        COMPOUNDS_7,
        CONFIG_DIR,
        CONTRACT,
        GENE_TO_MODULE,
        HYPOTHESES_16,
        RESULTS_DIR,
        download_file,
        ensure_dirs,
        get_enter_genomics_versions,
        http_get_json,
        utc_now,
        write_strict_json,
    )


def build_enter_conjectures_crosswalk() -> Dict[str, Any]:
    """Fetch live cheungngo/enter-conjectures README.md and generate ENTER_CONJECTURES_METHOD_CROSSWALK_112B_R3.tsv."""
    readme_cache = CACHE_DIR / "enter_conjectures_README.md"
    dl = download_file(
        "https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/README.md",
        readme_cache,
        timeout=30,
    )
    adopted_suites = {
        "108J": ("ADOPTED", "Cardio-renal GWAS, multi-trait convergence & dual-schema SHA256 -> 112BvB, 112BvC, 112BvP"),
        "110E": ("ADOPTED", "Leave-one-driver-out (LODO) sensitivity & driver dominance -> 112BvD, 112BvM"),
        "110D": ("ADOPTED", "Human single-protein pharmacology verification -> 112BvI, 112BvL"),
        "104C": ("ADOPTED", "Experimental structural pocket comparison (mmCIF) -> 112BvI"),
        "104B": ("ADOPTED", "Empirical matched-null & MitoCarta 3.0 specificity -> 112BvD, 112BvE"),
        "087G": ("ADOPTED", "Cross-NCD glycemic-renal-lipid convergence -> 112BvA-112BvC"),
        "082A": ("ADOPTED", "Colocalization (enter_coloc) & bulk-vs-single-cell masking -> 112BvA, 112BvF"),
        "084C": ("ADOPTED", "Cancer specificity, hepatocyte-diff adjustment & driver removal -> 112BvM"),
        "091J": ("ADOPTED", "Donor-resolved pseudobulk & CR2 clustered OLS (enter_cell) -> 112BvE, 112BvF, 112BvH"),
        "091K": ("ADOPTED", "Structural pharmacology & cross-ancestry integration -> 112BvA, 112BvI"),
        "094I": ("ADOPTED", "Cross-cohort generalization & transfer-failure audit -> 112BvE, 112BvF, 112BvM"),
        "107A": ("ADOPTED", "Sex-dependent metabolic expression interactions -> 112BvH"),
        "011C": ("ADOPTED", "Explicit claim adjudication & identifiability boundaries -> 112BvO"),
        "106B": ("ADOPTED", "Small-sample power limits & endpoint-matched controls -> 112BvE, 112BvN"),
        "109B": ("ADAPTED", "Comparative mammalian genomics & oncology pathway contrast -> 112BvJ, 112BvM"),
        "109D": ("ADAPTED", "OpenFDA FAERS/CAERS disproportionality & negative controls -> 112BvN"),
        "110C": ("ADAPTED", "Cryo-EM structural pharmacology & eQTL Catalogue R8 -> 112BvA, 112BvI"),
        "110H": ("ADAPTED", "Multi-track resilience, Open Targets & dual-mode pytest -> 112BvK, 112BvP"),
        "111A": ("ADAPTED", "Sex-by-tissue GTEx & MitoCarta interaction framework -> 112BvH"),
        "111B": ("ADAPTED", "cgr-v2.grok.me multi-axis pharmacology, role & firewall ledger -> 112BvO"),
        "112A": ("ADOPTED", "Upstream 33-study NNS-Endocrine-SGLT-Microbiome atlas (H01-H24) -> 112BvA, 112BvI, 112BvO"),
    }
    rows: List[Dict[str, str]] = []
    seen = set()
    if readme_cache.exists():
        text = readme_cache.read_text(encoding="utf-8", errors="replace")
        matches = re.findall(r"\b((?:0\d\d|1\d\d)[A-Z](?:-R\d+)?|EC-\d{3})\b", text)
        for sid in matches:
            base_id = sid.split("-")[0] if not sid.startswith("EC-") else sid
            if base_id in seen:
                continue
            seen.add(base_id)
            if base_id in adopted_suites:
                status, notes = adopted_suites[base_id]
            elif base_id.startswith("EC-"):
                status, notes = ("ADAPTED", "Core ENTER-SIS 4.4 falsification & SHA256 governance")
            else:
                status, notes = ("NOT_APPLICABLE", "Domain-specific upstream suite outside NNS-cardio-renal scope")
            rows.append({"upstream_suite": base_id, "status": status, "application_in_112B_R3": notes})
    # Ensure 112A is always recorded
    if "112A" not in seen:
        rows.append({"upstream_suite": "112A", "status": "ADOPTED", "application_in_112B_R3": adopted_suites["112A"][1]})

    out_path = RESULTS_DIR / "manifests" / "ENTER_CONJECTURES_METHOD_CROSSWALK_112B_R3.tsv"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["upstream_suite", "status", "application_in_112B_R3"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    counts: Dict[str, int] = {}
    for r in rows:
        counts[r["status"]] = counts.get(r["status"], 0) + 1
    return {
        "readme_fetch_status": dl["status"],
        "total_upstream_suites_audited": len(rows),
        "status_counts": counts,
        "path": str(out_path.relative_to(RESULTS_DIR)),
    }


def verify_compounds_pubchem() -> List[Dict[str, Any]]:
    """Verify exact chemical identity (Formula, MW, InChIKey, SMILES) for all 7 primary compounds via live PubChem."""
    verified: List[Dict[str, Any]] = []
    cids = ",".join(str(c["pubchem_cid"]) for c in COMPOUNDS_7)
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cids}/property/MolecularFormula,MolecularWeight,CanonicalSMILES,InChIKey,IUPACName/JSON"
    props_by_cid: Dict[int, Dict[str, Any]] = {}
    try:
        res = http_get_json(url)
        for p in res.get("PropertyTable", {}).get("Properties", []):
            props_by_cid[int(p["CID"])] = p
    except Exception as e:
        print(f"  [WARN] PubChem batch verify error: {e}")

    for c in COMPOUNDS_7:
        p = props_by_cid.get(int(c["pubchem_cid"]), {})
        row = {
            **c,
            "molecular_formula": p.get("MolecularFormula"),
            "molecular_weight": p.get("MolecularWeight"),
            "inchikey": p.get("InChIKey"),
            "canonical_smiles": p.get("CanonicalSMILES") or p.get("ConnectivitySMILES"),
            "identity_status": "PUBLIC_VERIFIED" if p else "DOWNLOAD_FAILED",
        }
        verified.append(row)

    out_tsv = CONFIG_DIR / "compounds.tsv"
    with open(out_tsv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(verified[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(verified)
    return verified


def verify_anchors_ensembl() -> List[Dict[str, Any]]:
    """Resolve live GRCh38 coordinates and Ensembl IDs for all 60 anchors via Ensembl REST POST."""
    url = "https://rest.ensembl.org/lookup/symbol/homo_sapiens?content-type=application/json"
    payload = json.dumps({"symbols": ANCHORS_60}).encode("utf-8")
    res: Dict[str, Any] = {}
    try:
        res = http_get_json(url, data=payload, timeout=30)
    except Exception as e:
        print(f"  [WARN] Ensembl batch lookup error: {e}")

    rows: List[Dict[str, Any]] = []
    for g in ANCHORS_60:
        info = res.get(g, {})
        mod = GENE_TO_MODULE[g]
        rows.append({
            "gene_symbol": g,
            "module": mod,
            "cgr_role": CGR_V2_MODULE_ROLES[mod]["cgr_role"],
            "cgr_firewall": CGR_V2_MODULE_ROLES[mod]["firewall"],
            "ensembl_id": info.get("id"),
            "chromosome": str(info.get("seq_region_name")) if info.get("seq_region_name") else None,
            "start_grch38": info.get("start"),
            "end_grch38": info.get("end"),
            "strand": info.get("strand"),
            "biotype": info.get("biotype"),
            "status": "PUBLIC_VERIFIED" if info.get("id") else "NOT_AVAILABLE",
        })
    out_tsv = CONFIG_DIR / "anchors_60.tsv"
    with open(out_tsv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return rows


def acquire_core_public_assets() -> Dict[str, Any]:
    """Download core public files (9 RCSB cryo-EM structures incl. 9NOT & 9UTC, PubChem BioAssays, MitoCarta, GTEx/HPA)."""
    registry: Dict[str, Any] = {}
    # 1. RCSB Cryo-EM structures (112BvI) — 9 structures: 9NOW (aspartame), 9NOV & 9UTC (sucralose), 9NOT (apo), SGLT2/1, OAT1
    pdbs = {
        "9NOW": "https://files.rcsb.org/download/9NOW.cif",
        "9NOV": "https://files.rcsb.org/download/9NOV.cif",
        "9UTC": "https://files.rcsb.org/download/9UTC.cif",
        "9NOT": "https://files.rcsb.org/download/9NOT.cif",
        "7VSI": "https://files.rcsb.org/download/7VSI.cif",
        "8HEZ": "https://files.rcsb.org/download/8HEZ.cif",
        "7WMV": "https://files.rcsb.org/download/7WMV.cif",
        "9MAU": "https://files.rcsb.org/download/9MAU.cif",
        "8SDU": "https://files.rcsb.org/download/8SDU.cif",
    }
    for pdb, url in pdbs.items():
        registry[f"rcsb_{pdb}"] = download_file(url, CACHE_DIR / "pdb" / f"{pdb}.cif")

    # 2. PubChem BioAssay summaries (112BvL) — all 7 primary compounds + 2 positive controls
    assay_cids = [
        ("aspartame", 134601),
        ("acesulfame_k", 11074431),
        ("sucralose", 71485),
        ("saccharin", 5143),
        ("rebaudioside_a", 6918840),
        ("sodium_cyclamate", 23665706),
        ("sucralose_6_acetate", 10094747),
        ("rotenone_posctrl", 6758),
        ("benzo_a_pyrene_posctrl", 2336),
    ]
    for name, cid in assay_cids:
        url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/assaysummary/CSV"
        r = download_file(url, CACHE_DIR / "pubchem" / f"{name}_cid{cid}_assays.csv", timeout=35)
        if r["status"] == "DOWNLOAD_FAILED" and r.get("http_code") == 404:
            r["status"] = "PUBLIC_VERIFIED_ZERO_ASSAYS"
            r["note"] = "PubChem PUG-REST returned HTTP 404 (no deposited BioAssays for this CID)"
        registry[f"pubchem_assays_{name}"] = r

    # 3. Broad MitoCarta 3.0 & GTEx v8 Gene Median TPM & HPA Single-Cell & Tissue Consensus
    registry["mitocarta3_gmx"] = download_file(
        "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx",
        CACHE_DIR / "pathways" / "Human.MitoPathways3.0.gmx",
    )
    registry["gtex_v8_median_tpm"] = download_file(
        "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz",
        CACHE_DIR / "gtex" / "GTEx_v8_gene_median_tpm.gct.gz",
    )
    registry["hpa_single_cell"] = download_file(
        "https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip",
        CACHE_DIR / "hpa" / "rna_single_cell_type.tsv.zip",
    )
    registry["hpa_tissue_consensus"] = download_file(
        "https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip",
        CACHE_DIR / "hpa" / "rna_tissue_consensus.tsv.zip",
    )
    return registry


def main() -> Dict[str, Any]:
    ensure_dirs()
    print("=== 112Bv0 (R3): Programme 112B-R3 Contract, Backbone & Core Acquisition ===")
    eg_versions = get_enter_genomics_versions()
    print("  enter-genomics packages:", eg_versions)

    crosswalk = build_enter_conjectures_crosswalk()
    print(f"  enter-conjectures crosswalk: {crosswalk['total_upstream_suites_audited']} suites -> {crosswalk['status_counts']}")

    compounds = verify_compounds_pubchem()
    print(f"  Compounds verified via PubChem: {sum(1 for c in compounds if c['identity_status']=='PUBLIC_VERIFIED')}/{len(compounds)}")

    anchors = verify_anchors_ensembl()
    print(f"  Anchors verified via Ensembl GRCh38: {sum(1 for a in anchors if a['status']=='PUBLIC_VERIFIED')}/{len(anchors)}")

    # Save hypotheses register & CGR-v2 axes config
    hyp_tsv = CONFIG_DIR / "hypotheses.tsv"
    with open(hyp_tsv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["hypothesis_id", "study_id", "primary_proposition"])
        for h in HYPOTHESES_16:
            w.writerow(h)
    write_strict_json(CONFIG_DIR / "cgr_v2_axes.json", {"source_inspiration": "https://cgr-v2.grok.me", "modules": CGR_V2_MODULE_ROLES})

    registry = acquire_core_public_assets()
    ok_n = sum(1 for v in registry.values() if str(v.get("status", "")).startswith("PUBLIC_VERIFIED"))
    print(f"  Core public assets verified: {ok_n}/{len(registry)}")

    summary = {
        "study_id": "112Bv0",
        "revision": "112B-R3",
        "timestamp": utc_now(),
        "contract": CONTRACT,
        "enter_genomics_versions": eg_versions,
        "crosswalk": crosswalk,
        "n_compounds": len(compounds),
        "n_anchors": len(anchors),
        "n_anchors_verified": sum(1 for a in anchors if a["status"] == "PUBLIC_VERIFIED"),
        "n_hypotheses": len(HYPOTHESES_16),
        "core_acquisition_registry": registry,
    }
    write_strict_json(RESULTS_DIR / "acquisition" / "112Bv0_contract_and_acquisition.json", summary)
    print("  Saved 112Bv0_contract_and_acquisition.json")
    return summary


if __name__ == "__main__":
    main()
