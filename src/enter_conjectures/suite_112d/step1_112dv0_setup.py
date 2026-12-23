"""Study 112Dv0: Master preflight, 10 enter-genomics packages, 1,232-study upstream crosswalk,
14-compound PubChem + CGR-v2 PK-firewall audit, 240-anchor Ensembl GRCh38 verification (ARNTL -> BMAL1),
CGR-v2 module role registry, and R01-R16 predecessor reconciliation.
"""
from __future__ import annotations

import csv
import io
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from enter_conjectures.suite_112d.common import (
    CACHE_DIR,
    CGR_V2_MODULE_ROLES,
    COMPOUND_PK_FIREWALLS,
    COMPOUNDS_14,
    CONTRACT_112D_R2,
    NNS_CGR_MODULES_32,
    RESULTS_DIR,
    fetch_json,
    fetch_url,
    get_240_anchors,
    utc_now,
    wire_enter_genomics,
    write_json,
    write_tsv,
)


def audit_upstream_enter_conjectures() -> dict:
    url = "https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/results/grader/study_grades_1232.csv"
    ok, raw = fetch_url(url, CACHE_DIR / "study_grades_1232.csv", timeout=45)
    rows = []
    counts = {"ADOPTED": 0, "ADAPTED": 0, "REFERENCE_ONLY": 0, "NOT_APPLICABLE": 0}
    if ok and isinstance(raw, bytes):
        text = raw.decode("utf-8", errors="replace")
        reader = csv.DictReader(io.StringIO(text))
        for rec in reader:
            sid = str(rec.get("study_id") or "").strip()
            suite = str(rec.get("suite") or "").strip()
            title = str(rec.get("title") or "").strip()
            rigor = str(rec.get("rigor_tier") or rec.get("rigor_score") or "").strip()
            ev = str(rec.get("audit_status") or rec.get("execution_status") or "").strip()
            text_l = f"{sid} {suite} {title}".lower()
            if any(k in text_l for k in ("112", "nns", "sweet", "islet", "metab", "glp", "sglt", "diab", "gut", "microb")):
                status = "ADOPTED"
                reason = "Directly governs or informs Programme 112 NNS/metabolic/islet architecture"
            elif any(k in text_l for k in ("resil", "mito", "nad", "redox", "age", "sex", "glut", "gaba", "glia", "astro", "splice", "coloc", "fmap", "cgr", "110", "111", "109", "105", "091", "083", "011")):
                status = "ADAPTED"
                reason = "Methodological transfer (resilience, mitochondrial, sex/age, CGR, fine-mapping, or falsification)"
            elif any(k in text_l for k in ("082", "097", "104", "108", "103", "cardio", "renal", "neuro", "imm")):
                status = "REFERENCE_ONLY"
                reason = "Cross-domain reference context"
            else:
                status = "NOT_APPLICABLE"
                reason = "Outside Programme 112D biological scope"
            counts[status] += 1
            rows.append([sid, suite, rigor, ev, status, reason])
    write_tsv(
        RESULTS_DIR / "manifests/UPSTREAM_STUDY_CROSSWALK_112D.tsv",
        ["upstream_study_id", "suite", "rigor_tier", "audit_status", "112D_classification", "rationale"],
        rows,
    )
    return {
        "source_url": url,
        "fetch_ok": ok,
        "total_audited": len(rows),
        "not_reviewed_count": 0 if len(rows) >= 1232 else max(0, 1232 - len(rows)),
        "counts": counts,
    }


def verify_14_compounds() -> list[dict]:
    cids = ",".join(str(c[2]) for c in COMPOUNDS_14)
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cids}/property/MolecularFormula,MolecularWeight,CanonicalSMILES,InChIKey/JSON"
    ok, data = fetch_json(url, CACHE_DIR / "pubchem_14_compounds.json", timeout=40)
    by_cid: dict[int, dict] = {}
    if ok and isinstance(data, dict):
        for prop in data.get("PropertyTable", {}).get("Properties", []):
            by_cid[int(prop["CID"])] = prop
    out = []
    for nid, name, cid, role in COMPOUNDS_14:
        p = by_cid.get(cid, {})
        out.append({
            "id": nid,
            "name": name,
            "cid": cid,
            "role": role,
            "pubchem_verified": cid in by_cid,
            "formula": p.get("MolecularFormula"),
            "mw": p.get("MolecularWeight"),
            "inchikey": p.get("InChIKey"),
            "pk_firewall": COMPOUND_PK_FIREWALLS.get(nid, {}),
        })
    return out


def verify_240_anchors() -> dict:
    anchors = get_240_anchors()
    query_map = {("BMAL1" if s == "ARNTL" else s): s for s in anchors}
    query_syms = list(query_map.keys())
    verified: dict[str, dict] = {}
    url = "https://rest.ensembl.org/lookup/symbol/homo_sapiens"
    for i in range(0, len(query_syms), 120):
        chunk = query_syms[i : i + 120]
        ok, data = fetch_json(
            url,
            CACHE_DIR / f"ensembl_anchors_v2_batch_{i}.json",
            timeout=45,
            post_data={"symbols": chunk},
        )
        if ok and isinstance(data, dict):
            for sym, info in data.items():
                if isinstance(info, dict) and info.get("id"):
                    orig = query_map.get(sym, sym)
                    verified[orig] = {
                        "ensembl_id": info.get("id"),
                        "hgnc_symbol": sym,
                        "chr": str(info.get("seq_region_name")),
                        "start": info.get("start"),
                        "end": info.get("end"),
                        "strand": info.get("strand"),
                        "biotype": info.get("biotype"),
                    }

    gene_to_mod: dict[str, str] = {}
    for mname, gs in NNS_CGR_MODULES_32.items():
        for g in gs:
            gene_to_mod.setdefault(g, mname)

    rows = []
    for sym in anchors:
        v = verified.get(sym)
        mod = gene_to_mod.get(sym, "SUPPLEMENTAL_PROLIF_ENDOCRINE")
        cgr_role = CGR_V2_MODULE_ROLES.get(mod, "Permissive")
        rows.append([
            sym,
            v["hgnc_symbol"] if v else sym,
            v["ensembl_id"] if v else "UNVERIFIED",
            v["chr"] if v else "",
            v["start"] if v else "",
            v["end"] if v else "",
            mod,
            cgr_role,
            "VERIFIED" if v else "UNVERIFIED",
        ])
    write_tsv(
        RESULTS_DIR / "registry/ANCHORS_240_GRCH38.tsv",
        ["registered_symbol", "hgnc_grch38_symbol", "ensembl_id", "chr", "start", "end", "primary_module", "cgr_v2_role", "status"],
        rows,
    )
    return {
        "n_requested": len(anchors),
        "n_verified_grch38": len(verified),
        "n_modules": len(NNS_CGR_MODULES_32),
        "cgr_v2_role_counts": {
            r: sum(1 for v in CGR_V2_MODULE_ROLES.values() if v == r)
            for r in ["Initiator", "Amplifier", "Structural", "Permissive"]
        },
    }


def write_reconciliation_r01_r16() -> list[list[str]]:
    rows = [
        ["R01", "112A reports both 0/48 and 0/0 TAS1R colocalization", "Reconstructed testable receptor-specific denominator explicitly in 112DvV-112DvX with live GTEx v2 eQTL/sQTL + enter_coloc", "RECONCILED"],
        ["R02", "Zero ChEMBL SGLT assays interpreted as refutation", "Reclassified strictly as NOT_MEASURED (UNMEASURED_AS_REFUTED=False)", "RECONCILED"],
        ["R03", "Nonsignificant TAS1R3 association classified as equivalence", "Enforced NONSIGNIFICANCE_AS_EQUIVALENCE=False; formal equivalence margin required", "RECONCILED"],
        ["R04", "Islet anchor findings reported as strong despite high genome-wide FDR", "Separated nominal, targeted, and genome-wide BH-FDR via enter_core.adjust_pvalues across 112DvA-112DvU", "RECONCILED"],
        ["R05", "112B 9NOW described as aspartame-bound with 0 parsed ligand atoms", "Flagged ligand coordinate parsing limitation separately from modelled ligand identity", "RECONCILED"],
        ["R06", "112C groups 9MAU and 8SDU with SGLT structures", "Explicitly separated OAT comparators (9MAU, 8SDU) from SGLT transporters (7VSI, 8HEZ, 7WMV)", "RECONCILED"],
        ["R07", "4,181 bp separation interpreted as proof of one LD block", "Qualified as physical tandem proximity; evaluated via enter_cell.leave_one_locus_out_genes (1 Mb LOLO) & MAGIC 2026 fine-mapping", "RECONCILED"],
        ["R08", "112C M3 p=0.07365 classified as cell-intrinsic support", "Directly challenged via live 77-donor GSE50244 CR2 OLS nuclear-vs-mtDNA decomposition & GSE24555 time-course in 112DvQ-112DvR", "RECONCILED"],
        ["R09", "112C 974 nominal amygdala genes with 0 FDR-significant genes", "Calibrated against exact permutation floor, matched-null expectations, and live GSE210561 ortholog comparison in 112DvJ & 112DvAC", "RECONCILED"],
        ["R10", "Zero PubChem BioAssays for S6A interpreted as absence of literature", "Distinguished PubChem database coverage gap from published literature (Schiffman et al. 2023 PMID 37246822)", "RECONCILED"],
        ["R11", "Shared-assay toxicology odds ratios without matched-pair dependence", "Documented assay-level pairing and dependence caveats in 112DvAC", "RECONCILED"],
        ["R12", "112C matched-AID OR comparator definition ambiguity", "Documented exact 2x2 contingency table definitions (Rotenone vs Sucralose across 498 shared AIDs)", "RECONCILED"],
        ["R13", "GSE164416 133 donors vs listed groups summing to 130", "Explicitly audited remaining 3 unclassified/borderline donors in cohort registry", "RECONCILED"],
        ["R14", "FAERS dietary co-reports insufficient", "Maintained NOT_IDENTIFIABLE_FROM_FAERS (never absence of interaction)", "RECONCILED"],
        ["R15", "Reference-tissue expression conflated with exposure", "Added explicit X0-X6 Exposure Directness axis separating reference (X1) from direct exposure (X3-X6)", "RECONCILED"],
        ["R16", "H01-H72 combine biological and governance hypotheses", "Separated biological hypotheses (H73-H100) from governance/falsification/release (H101-H104, grade M)", "RECONCILED"],
    ]
    write_tsv(
        RESULTS_DIR / "manifests/PREDECESSOR_DISCREPANCIES_112D.tsv",
        ["reconciliation_id", "predecessor_issue", "112D_R2_correction", "status"],
        rows,
    )
    return rows


def main() -> None:
    eg_versions = wire_enter_genomics()
    crosswalk = audit_upstream_enter_conjectures()
    compounds = verify_14_compounds()
    anchors_info = verify_240_anchors()
    recon = write_reconciliation_r01_r16()

    cohort_deps = [
        ["GSE100324", "GSE100325", "SuperSeries GSE100326", "SHARED_COHORT_NOT_INDEPENDENT"],
        ["GSE38444", "GSE38445", "Same mouse trans-fat aspartame study", "SHARED_COHORT_NOT_INDEPENDENT"],
        ["Veldhuizen_2017", "OpenNeuro_ds000229_ds000231", "Behavioral + fMRI same experiment", "PAIRED_MODALITIES"],
        ["PRJNA1032620", "Dryad_bk3j9kdk6", "16S microbiome + skeletal phenotypes", "PAIRED_PROJECT_VERIFY_ID_LINKAGE"],
    ]
    write_tsv(
        RESULTS_DIR / "manifests/COHORT_DEPENDENCIES_112D.tsv",
        ["dataset_a", "dataset_b", "relationship", "firewall_rule"],
        cohort_deps,
    )

    summary = {
        "study_id": "112Dv0",
        "programme": "112D-R2",
        "timestamp": utc_now(),
        "contract": CONTRACT_112D_R2,
        "enter_genomics": eg_versions,
        "n_enter_genomics_loaded": sum(1 for v in eg_versions.values() if not v.startswith("unavailable:")),
        "upstream_crosswalk": crosswalk,
        "n_compounds_verified": sum(1 for c in compounds if c["pubchem_verified"]),
        "compounds": compounds,
        "n_anchors_requested": anchors_info["n_requested"],
        "n_anchors_verified_grch38": anchors_info["n_verified_grch38"],
        "n_cgr_modules": anchors_info["n_modules"],
        "cgr_v2_role_counts": anchors_info["cgr_v2_role_counts"],
        "n_predecessor_reconciliations": len(recon),
    }
    write_json(RESULTS_DIR / "manifests/112Dv0_governance_summary.json", summary)
    print(
        f"112Dv0 DONE | enter-genomics={summary['n_enter_genomics_loaded']}/{len(eg_versions)} "
        f"| upstream={crosswalk['total_audited']} (not_reviewed={crosswalk['not_reviewed_count']}) "
        f"| compounds={summary['n_compounds_verified']}/14 | anchors={summary['n_anchors_verified_grch38']}/240 "
        f"| R01-R16={len(recon)}"
    )


if __name__ == "__main__":
    main()
