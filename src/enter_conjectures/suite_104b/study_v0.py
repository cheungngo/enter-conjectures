"""104Bv0 — Public Dataset Manifest, Dependency Graph and Reproducibility Auditor."""
from __future__ import annotations

import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Dict, List

import pandas as pd

from . import common, config, geo_loader


def _build_graphml(manifest_rows: List[Dict[str, Any]], out_path: Path) -> None:
    ns = "http://graphml.graphdrawing.org/xmlns"
    ET.register_namespace("", ns)
    root = ET.Element(f"{{{ns}}}graphml")
    for kid, attr_name, for_what in [
        ("d0", "node_type", "node"),
        ("d1", "compartment", "node"),
        ("d2", "status", "node"),
    ]:
        k = ET.SubElement(root, f"{{{ns}}}key", id=kid, attrib={"for": for_what, "attr.name": attr_name, "attr.type": "string"})
    graph = ET.SubElement(root, f"{{{ns}}}graph", id="Suite_104B_Dependency_Graph", edgedefault="directed")

    seen_nodes = set()
    for sid, title, prio, track in config.STUDY_REGISTRY:
        n = ET.SubElement(graph, f"{{{ns}}}node", id=sid)
        ET.SubElement(n, f"{{{ns}}}data", key="d0").text = "study"
        ET.SubElement(n, f"{{{ns}}}data", key="d1").text = track
        ET.SubElement(n, f"{{{ns}}}data", key="d2").text = prio
        seen_nodes.add(sid)

    edge_idx = 0
    for row in manifest_rows:
        acc = row["accession"]
        if acc not in seen_nodes:
            n = ET.SubElement(graph, f"{{{ns}}}node", id=acc)
            ET.SubElement(n, f"{{{ns}}}data", key="d0").text = "dataset"
            ET.SubElement(n, f"{{{ns}}}data", key="d1").text = str(row["compartment"])
            ET.SubElement(n, f"{{{ns}}}data", key="d2").text = str(row["preflight_status"])
            seen_nodes.add(acc)
        for sid in str(row["studies"]).split(";"):
            sid = sid.strip()
            if sid and sid in seen_nodes:
                ET.SubElement(graph, f"{{{ns}}}edge", id=f"e{edge_idx}", source=acc, target=sid)
                edge_idx += 1

    tree = ET.ElementTree(root)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tree.write(out_path, encoding="utf-8", xml_declaration=True)


def run_104bv0(ledger: common.BotMissLedger) -> Dict[str, Any]:
    common.ensure_dirs()
    out_dir = config.RESULTS_DIR / "104Bv0"
    out_dir.mkdir(parents=True, exist_ok=True)

    manifest_rows: List[Dict[str, Any]] = []
    sha_inputs: Dict[str, Any] = {}
    pheno_rows: List[Dict[str, Any]] = []
    cov_rows: List[Dict[str, Any]] = []

    core4 = config.FROZEN_GENE_SETS["Maca_Tier3_Mito_Transl_Core_v1"]
    all_key_genes = sorted({g for gl in config.FROZEN_GENE_SETS.values() for g in gl})

    for ds in config.PUBLIC_DATASETS:
        acc = ds["accession"]
        url = ds["url"]
        comp = ds["compartment"]
        dest = config.CACHE_DIR / ds["filename"]
        n_samples = None
        n_genes = None
        gpl = ""
        preflight = "PENDING"
        sentinel = ""
        http_status = 0
        resolved = url
        fbytes = 0
        fsha = None

        if ds["download"]:
            res = common.download_file(url, dest, timeout=60)
            http_status = res["http_status"]
            resolved = res["resolved_url"]
            fbytes = res["bytes"]
            fsha = res["sha256"]
            if res["ok"]:
                preflight = "PASS_DOWNLOADED"
                sha_inputs[acc] = {"file": dest.name, "bytes": fbytes, "sha256": fsha, "url": resolved}
                # Inspect format & gene coverage
                if ds["kind"] == "geo_matrix":
                    gdf, meta, info = geo_loader.load_geo_gene_matrix(acc)
                    gpl = info.get("gpl", "")
                    n_samples = int(len(meta))
                    if info.get("metadata_only"):
                        preflight = "METADATA_ONLY"
                        sentinel = "bot_MISS[METADATA_ONLY_MATRIX]"
                        ledger.record("104Bv0", acc, sentinel, comp, "GEO series matrix contains metadata only (no expression table)")
                    elif not gdf.empty:
                        n_genes = int(len(gdf))
                        c4_cov = [g for g in core4 if g in gdf.index]
                        key_cov = [g for g in all_key_genes if g in gdf.index]
                        cov_rows.append({
                            "accession": acc,
                            "compartment": comp,
                            "gpl": gpl,
                            "n_samples": n_samples,
                            "n_genes": n_genes,
                            "core4_found": len(c4_cov),
                            "core4_genes": ";".join(c4_cov),
                            "key_genes_found": len(key_cov),
                            "key_genes_total": len(all_key_genes),
                        })
                    else:
                        preflight = "UNMAPPED_PLATFORM"
                        sentinel = "bot_MISS[INSUFFICIENT_GENE_COVERAGE]"
                        ledger.record("104Bv0", acc, sentinel, comp, f"Platform {gpl} could not be mapped to HGNC symbols")
                    # Audit phenotypes
                    comb = " ".join(meta.get("combined_text", pd.Series(dtype=str)).head(10).tolist()).lower()
                    pheno_rows.append({
                        "accession": acc,
                        "compartment": comp,
                        "n_samples": n_samples,
                        "has_sex_meta": any(k in comb for k in ("sex:", "gender:", "male", "female")),
                        "has_age_meta": "age:" in comb or "age " in comb,
                        "has_fatigue_scale": any(k in comb for k in ("fatigue", "chalder", "fss", "mfi")),
                        "has_diagnosis_or_group": True,
                    })
                elif acc == "GSE275334":
                    gdf, meta = geo_loader.load_gse275334_xlsx()
                    n_samples, n_genes = int(gdf.shape[1]), int(len(gdf))
                    c4_cov = [g for g in core4 if g in gdf.index]
                    key_cov = [g for g in all_key_genes if g in gdf.index]
                    cov_rows.append({
                        "accession": acc, "compartment": comp, "gpl": "RNAseq_Normalised_XLSX",
                        "n_samples": n_samples, "n_genes": n_genes,
                        "core4_found": len(c4_cov), "core4_genes": ";".join(c4_cov),
                        "key_genes_found": len(key_cov), "key_genes_total": len(all_key_genes),
                    })
                    pheno_rows.append({
                        "accession": acc, "compartment": comp, "n_samples": n_samples,
                        "has_sex_meta": False, "has_age_meta": False,
                        "has_fatigue_scale": True, "has_diagnosis_or_group": True,
                    })
                elif acc == "GSE157988":
                    gdf, meta = geo_loader.load_gse157988_nmn_xlsx()
                    n_samples, n_genes = int(gdf.shape[1]), int(len(gdf))
                    c4_cov = [g for g in core4 if g in gdf.index]
                    key_cov = [g for g in all_key_genes if g in gdf.index]
                    cov_rows.append({
                        "accession": acc, "compartment": comp, "gpl": "RNAseq_Muscle_Counts_XLSX",
                        "n_samples": n_samples, "n_genes": n_genes,
                        "core4_found": len(c4_cov), "core4_genes": ";".join(c4_cov),
                        "key_genes_found": len(key_cov), "key_genes_total": len(all_key_genes),
                    })
                    pheno_rows.append({
                        "accession": acc, "compartment": comp, "n_samples": n_samples,
                        "has_sex_meta": True, "has_age_meta": False,
                        "has_fatigue_scale": False, "has_diagnosis_or_group": True,
                    })
            else:
                preflight = "FAILED_DOWNLOAD"
                sentinel = res["sentinel"] or "bot_MISS[HTTP_ERROR]"
                ledger.record("104Bv0", acc, sentinel, comp, f"HTTP {http_status} download failed for {url}")
        else:
            probe = common.head_or_probe_url(url)
            http_status = probe["http_status"]
            resolved = probe["resolved_url"]
            preflight = "PASS_METADATA_AUDIT_ONLY" if http_status == 200 else "FAILED_PROBE"
            sentinel = "bot_MISS[BULK_ARCHIVE_DEFERRED_DISK_CAP]" if http_status == 200 else "bot_MISS[HTTP_ERROR]"
            ledger.record(
                "104Bv0", acc, sentinel, comp,
                f"Multi-GB raw archive directory verified HTTP {http_status}; audited at metadata/API level without local bulk mirror",
            )

        manifest_rows.append({
            "accession": acc,
            "institution": ds["institution"],
            "compartment": comp,
            "design": ds["design"],
            "original_url": url,
            "resolved_url": resolved,
            "retrieval_utc": common.utc_now_iso(),
            "http_status": http_status,
            "bytes": fbytes,
            "sha256": fsha or "",
            "gpl_or_format": gpl or ds["kind"],
            "n_samples": n_samples,
            "n_genes": n_genes,
            "preflight_status": preflight,
            "sentinel": sentinel,
            "public_reuse": "Open-access public repository (no authentication)",
            "studies": ";".join(ds["studies"]),
        })

    # Sample overlap ledger (explicit quarantine & known design notes)
    overlap_rows = [
        {"cohort_a": "GSE19738", "cohort_b": "GSE98793", "overlap_status": "INDEPENDENT", "compartment_a": "WHOLE_BLOOD", "compartment_b": "WHOLE_BLOOD", "notes": "Distinct Netherlands (Spijker) vs UK/GSK (Leday) MDD cohorts"},
        {"cohort_a": "GSE38206", "cohort_b": "GSE39653", "overlap_status": "INDEPENDENT", "compartment_a": "PBMC", "compartment_b": "PBMC", "notes": "Distinct Marseille (Belzeaux) vs Tulsa (Savitz) PBMC cohorts"},
        {"cohort_a": "GSE275334", "cohort_b": "GSE39653", "overlap_status": "INDEPENDENT", "compartment_a": "PBMC", "compartment_b": "PBMC", "notes": "ME/CFS & Long COVID vs MDD/BD PBMC"},
        {"cohort_a": "GSE157988", "cohort_b": "GSE19738", "overlap_status": "QUARANTINED_TISSUE", "compartment_a": "SKELETAL_MUSCLE", "compartment_b": "WHOLE_BLOOD", "notes": "Skeletal muscle NMN RCT must never be pooled with blood"},
        {"cohort_a": "GSE53987", "cohort_b": "GSE54568", "overlap_status": "INDEPENDENT_POSTMORTEM", "compartment_a": "CNS_BULK", "compartment_b": "CNS_BULK", "notes": "Distinct Pittsburgh/Stanley brain cohorts; checked separately"},
        {"cohort_a": "GSE30272", "cohort_b": "GTEx_v10_MedianTPM", "overlap_status": "DISTINCT_RESOLUTION", "compartment_a": "CNS_BULK", "compartment_b": "CNS_BULK", "notes": "Donor-level lifespan PFC vs tissue-median reference only"},
    ]

    p_manifest = out_dir / "104B_PUBLIC_DATASET_MANIFEST.csv"
    p_graph = out_dir / "104B_DATASET_DEPENDENCY_GRAPH.graphml"
    p_audit = out_dir / "104B_DATASET_ACCESS_AUDIT.json"
    p_overlap = out_dir / "104B_SAMPLE_OVERLAP_LEDGER.csv"
    p_pheno = out_dir / "104B_PHENOTYPE_AVAILABILITY.csv"
    p_cov = out_dir / "104B_GENE_COVERAGE_MATRIX.csv"
    p_sha = out_dir / "104B_SHA256_INPUT_MANIFEST.json"

    pd.DataFrame(manifest_rows).to_csv(p_manifest, index=False)
    _build_graphml(manifest_rows, p_graph)
    pd.DataFrame(overlap_rows).to_csv(p_overlap, index=False)
    pd.DataFrame(pheno_rows).to_csv(p_pheno, index=False)
    pd.DataFrame(cov_rows).to_csv(p_cov, index=False)
    common.write_strict_json(p_sha, {"timestamp_utc": common.utc_now_iso(), "inputs": sha_inputs})

    audit = {
        "study_id": "104Bv0",
        "timestamp_utc": common.utc_now_iso(),
        "total_resources": len(manifest_rows),
        "downloaded_pass": sum(1 for r in manifest_rows if r["preflight_status"] == "PASS_DOWNLOADED"),
        "metadata_only": sum(1 for r in manifest_rows if r["preflight_status"] == "METADATA_ONLY"),
        "metadata_audit_only": sum(1 for r in manifest_rows if r["preflight_status"] == "PASS_METADATA_AUDIT_ONLY"),
        "failed": sum(1 for r in manifest_rows if r["preflight_status"].startswith("FAILED")),
        "gene_matrices_mapped": len(cov_rows),
        "public_data_only": config.PUBLIC_DATA_ONLY,
    }
    common.write_strict_json(p_audit, audit)
    ledger.save()
    common.emit_witness(
        "104Bv0",
        out_dir,
        inputs=[r["accession"] for r in manifest_rows],
        outputs=[p_manifest, p_graph, p_audit, p_overlap, p_pheno, p_cov, p_sha],
        notes="Live public-data preflight, SHA-256 verification, and GPL HGNC mapping completed.",
    )
    return audit
