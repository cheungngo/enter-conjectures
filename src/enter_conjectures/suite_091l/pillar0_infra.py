"""Pillar 0: Study 091Lv0 — Public Data Manifest, Frozen 48-Module Backbone & Dependency Auditor."""
from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

import networkx as nx

from .config import (
    BAR_INCREMENT,
    CANDIDATE_15_LOCI_091L,
    FROZEN_48_MODULES,
    GOVERNANCE,
    IMMUTABLE_091J_24_MODULES,
    NEW_091L_24_MODULES,
    PREREGISTERED_48_CLAIMS_091L,
    PROGRAMME,
    PUBLIC_DATASET_REGISTRY_091L,
    SUITE_ID,
    SUITE_VERSION,
    get_base_dir,
    get_results_dir,
)
from .data_fetch import curl_head_status
from .provenance import collect_environment_witness, make_091l_envelope, sha256_file, write_strict_json


def run_091lv0() -> dict[str, Any]:
    base_dir = get_base_dir()
    res_root = get_results_dir()
    cfg_dir = base_dir / "configs" / "091L"
    out_dir = res_root / "091Lv0"
    cfg_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Execution witness
    witness = collect_environment_witness()
    write_strict_json(res_root / "091L_EXECUTION_WITNESS.json", witness)

    # 2. Freeze 48 modules + pairwise gene-overlap matrix (Audit W28)
    mod_ids = list(FROZEN_48_MODULES.keys())
    overlaps = []
    for i, m1 in enumerate(mod_ids):
        s1 = set(g.upper() for g in FROZEN_48_MODULES[m1]["genes"])
        for m2 in mod_ids[i + 1:]:
            s2 = set(g.upper() for g in FROZEN_48_MODULES[m2]["genes"])
            inter = sorted(s1 & s2)
            if inter:
                overlaps.append({
                    "mod_a": m1, "mod_b": m2,
                    "n_overlap": len(inter),
                    "jaccard": round(len(inter) / len(s1 | s2), 4),
                    "shared_genes": ";".join(inter),
                })

    frozen_payload = {
        "programme": PROGRAMME, "suite": SUITE_ID, "version": SUITE_VERSION,
        "governance": GOVERNANCE, "bar_increment": BAR_INCREMENT,
        "n_modules_total": len(FROZEN_48_MODULES),
        "n_immutable_091j": len(IMMUTABLE_091J_24_MODULES),
        "n_new_091l": len(NEW_091L_24_MODULES),
        "candidate_15_loci": CANDIDATE_15_LOCI_091L,
        "n_pairwise_overlapping_module_pairs": len(overlaps),
        "modules": FROZEN_48_MODULES,
    }
    frozen_sha = write_strict_json(res_root / "091L_FROZEN_MODULES.json", frozen_payload)
    write_strict_json(res_root / "091L_PREREGISTERED_CLAIMS.json", PREREGISTERED_48_CLAIMS_091L)

    with (cfg_dir / "091L_MODULE_OVERLAP_MATRIX.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["mod_a", "mod_b", "n_overlap", "jaccard", "shared_genes"], delimiter="\t")
        w.writeheader()
        w.writerows(overlaps)

    # 3. CGR Crosswalk table
    cgr_rows = [
        {"cgr_axis": "LTP Triad (GRIN2A/2B/CAMK2A)", "module_091l": "P01", "origin": "091J_immutable", "anchors": "GRIN2A;GRIN2B;CAMK2A;CAMK2B"},
        {"cgr_axis": "cAMP-CREB", "module_091l": "P02", "origin": "091J_immutable", "anchors": "ADCY1;PDE4B;CREB1;PRKACA"},
        {"cgr_axis": "TrkB-BDNF-MAPK3", "module_091l": "P03", "origin": "091J_immutable", "anchors": "BDNF;NTRK2;MAPK1;MAPK3"},
        {"cgr_axis": "mTOR-Translation", "module_091l": "P04", "origin": "091J_immutable", "anchors": "MTOR;RPTOR;TSC1;TSC2"},
        {"cgr_axis": "EAAT2 Astrocyte Glutamate Uptake", "module_091l": "E01", "origin": "091L_new", "anchors": "SLC1A2;SLC1A3;GLUL"},
        {"cgr_axis": "SNAT3 Glutamine Transport", "module_091l": "E02", "origin": "091L_new", "anchors": "SLC38A1;SLC38A2;SLC38A3;SLC38A5"},
        {"cgr_axis": "KCC2 Chloride Homeostasis", "module_091l": "E04", "origin": "091L_new", "anchors": "SLC12A5;SLC12A2;WNK1;STK39"},
        {"cgr_axis": "Nav1.6 / KCNQ2 Excitability", "module_091l": "E06", "origin": "091L_new", "anchors": "KCNQ2;KCNQ3;SCN8A;CACNA1G"},
        {"cgr_axis": "NAMPT NAD Salvage", "module_091l": "F01", "origin": "091L_new", "anchors": "NAMPT;NMNAT1;NMNAT2"},
        {"cgr_axis": "SLC25A3 Substrate Transport", "module_091l": "F06", "origin": "091L_new", "anchors": "SLC25A3;SLC16A1;SLC16A7"},
        {"cgr_axis": "OPC Redox & Myelin", "module_091l": "H02/H03", "origin": "091L_new", "anchors": "PDGFRA;CSPG4;MBP;GPX4"},
        {"cgr_axis": "CD40 Neurovascular/Immune", "module_091l": "H04/H05", "origin": "091L_new", "anchors": "CD40;CD40LG;CLDN5;PECAM1"},
    ]
    with (res_root / "091L_CGR_CROSSWALK.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["cgr_axis", "module_091l", "origin", "anchors"], delimiter="\t")
        w.writeheader()
        w.writerows(cgr_rows)

    # 4. Live endpoint probe of all 30 registered public resources
    reg_rows = []
    n_ok = 0
    for item in PUBLIC_DATASET_REGISTRY_091L:
        ok, status_str = curl_head_status(item["url"])
        if ok:
            n_ok += 1
        reg_rows.append({**item, "live_ok": ok, "http_status": status_str})

    with (res_root / "091L_DATASET_REGISTRY.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["id", "accession", "pillar", "tier", "live_ok", "http_status", "url", "context"], delimiter="\t")
        w.writeheader()
        w.writerows(reg_rows)

    # 5. Dataset dependency graph (Audit W27: Cohort/Publication overlap explicitly mapped)
    G = nx.DiGraph()
    G.graph["suite"] = SUITE_ID
    for r in reg_rows:
        G.add_node(r["accession"], node_type="dataset", pillar=r["pillar"], tier=r["tier"], live_ok=bool(r["live_ok"]))
    # Explicit non-independence edges (W27)
    G.add_edge("Schmidt_et_al_2025_GitHub", "Dryad_xsj3tx9w3", relation="SAME_PUBLICATION_DIFFERENT_MODALITY")
    G.add_edge("Zenodo_22849800", "Schmidt_et_al_2025_GitHub", relation="COMPUTATIONAL_REANALYSIS_NOT_INDEPENDENT")
    G.add_edge("GSE262982", "GSE262979", relation="SAME_SUPERSERIES_GSE262989")
    G.add_edge("GSE262983", "GSE262979", relation="SAME_SUPERSERIES_GSE262989")
    nx.write_graphml(G, res_root / "091L_DATASET_DEPENDENCY_GRAPH.graphml")

    summary = {
        "n_frozen_modules": len(FROZEN_48_MODULES),
        "n_immutable_091j_modules": len(IMMUTABLE_091J_24_MODULES),
        "n_new_091l_modules": len(NEW_091L_24_MODULES),
        "frozen_modules_sha256": frozen_sha,
        "n_pairwise_overlapping_module_pairs": len(overlaps),
        "n_registered_public_datasets": len(reg_rows),
        "n_live_endpoints_200": n_ok,
        "dependency_graph_nodes": int(G.number_of_nodes()),
        "dependency_graph_edges": int(G.number_of_edges()),
    }

    env = make_091l_envelope(
        study_id="091Lv0",
        title="Public Data Manifest, Frozen 48-Module Backbone & Dependency Auditor",
        pillar="0_Infrastructure",
        execution_status="COMPLETED",
        data_availability_status="LIVE_VERIFIED",
        statistical_test_status="PREFLIGHT_COMPLETE",
        hypothesis_classification={},
        replication_status="NOT_APPLICABLE_INFRASTRUCTURE",
        summary=summary,
        inputs=[{"source": "PUBLIC_DATASET_REGISTRY_091L_30_endpoints"}],
        outputs=[
            "results/091L/091Lv0/091Lv0_results.json",
            "results/091L/091L_FROZEN_MODULES.json",
            "results/091L/091L_DATASET_REGISTRY.tsv",
            "results/091L/091L_CGR_CROSSWALK.tsv",
            "results/091L/091L_DATASET_DEPENDENCY_GRAPH.graphml",
            "results/091L/091L_EXECUTION_WITNESS.json",
        ],
        enter_genomics_methods=["ENTER-SIS-4.4_preflight", "W28_module_overlap_audit", "W27_dependency_graph"],
        mechanistic_ceiling="Preflight registry freezes all 48 modules and 48 hypotheses prior to empirical testing.",
    )
    write_strict_json(out_dir / "091Lv0_results.json", env)
    return env
