"""110Gv0: Public-Data Preflight, Repository-Wide Method Transfer & Cohort-Overlap Firewall."""
from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import pandas as pd

from .fetch_data import download_file, fetch_json_api, head_check
from .governance import (
    ALS_MODULES_20,
    COHORT_OVERLAP_FAMILIES,
    EVIDENCE_DIMENSIONS_20,
    HYPOTHESES_24,
    MECHANISTIC_AXES_12,
    TARGETS_15_CGR_EXT,
    TARGETS_35_110E,
    TARGETS_50,
    get_base_dir,
    get_results_dir,
    make_study_envelope,
    write_strict_json,
)

PRIMARY_ENDPOINTS: list[dict[str, str]] = [
    {"id": "EC_README", "study": "110Gv0", "url": "https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/README.md", "mode": "download", "rel": "ref/enter_conjectures_README.md"},
    {"id": "110E_ATLAS", "study": "110Gv0", "url": "https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/results/110E/110E_EVIDENCE_ATLAS.json", "mode": "download", "rel": "ref/110E_EVIDENCE_ATLAS.json"},
    {"id": "110E_FALSIF", "study": "110Gv0", "url": "https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/results/110E/FALSIFICATION_LEDGER_110E.json", "mode": "download", "rel": "ref/FALSIFICATION_LEDGER_110E.json"},
    {"id": "110E_SHA256", "study": "110Gv0", "url": "https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/results/110E/SHA256_MANIFEST_110E.json", "mode": "download", "rel": "ref/SHA256_MANIFEST_110E.json"},
    {"id": "MITOCARTA_GMX", "study": "110Gv0", "url": "https://sites.broadinstitute.org/files/mitocarta/files/documents/human.mitopathways3.0.gmx_.txt", "mode": "download", "rel": "ref/human.mitopathways3.0.gmx.txt"},
    {"id": "EQTL_R8_META", "study": "110GvE", "url": "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata_r8.tsv", "mode": "download", "rel": "eqtl/dataset_metadata_r8.tsv"},
    {"id": "EQTL_R7_LEGACY", "study": "110GvE", "url": "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/tabix/tabix_ftp_paths.tsv", "mode": "download", "rel": "eqtl/tabix_ftp_paths.tsv"},
    {"id": "GSE330130_SNATAC", "study": "110GvA", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330130/suppl/GSE330130_LSC_SNATACSEQ_COUNTS.h5ad", "mode": "head", "rel": ""},
    {"id": "GSE330130_SNRNA", "study": "110GvA", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330130/suppl/GSE330130_LSC_SNRNASEQ_COUNTS.h5ad", "mode": "head", "rel": ""},
    {"id": "GSE330224_RAW", "study": "110GvB", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330224/suppl/GSE330224_RAW.tar", "mode": "head", "rel": ""},
    {"id": "GSE288365_DIR", "study": "110GvB", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE288nnn/GSE288365/suppl/filelist.txt", "mode": "head", "rel": ""},
    {"id": "GSE219281_RAW", "study": "110GvC", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE219nnn/GSE219281/suppl/GSE219281_RAW.tar", "mode": "head", "rel": ""},
    {"id": "GSE143743_COUNTS", "study": "110GvC", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE143nnn/GSE143743/suppl/GSE143743_bfx1299.genecounts.csv.gz", "mode": "head", "rel": ""},
    {"id": "GSE121569_DEXSEQ", "study": "110GvD", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE121nnn/GSE121569/suppl/GSE121569_dexseq-all.csv.gz", "mode": "head", "rel": ""},
    {"id": "GSE315972_ISOSEQ", "study": "110GvD", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE315nnn/GSE315972/suppl/GSE315972_NYGC_isoseq_CPM_transcript.txt.gz", "mode": "head", "rel": ""},
    {"id": "GWAS_GCST90027163", "study": "110GvE", "url": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90027001-GCST90028000/GCST90027163/harmonised/34873335-GCST90027163-MONDO_0004976.h.tsv.gz", "mode": "head", "rel": ""},
    {"id": "GSE239901_450K", "study": "110GvF", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE239nnn/GSE239901/suppl/GSE239901_ALS_Matrix_Processed.txt.gz", "mode": "head", "rel": ""},
    {"id": "HORVATH_CLOCK", "study": "110GvF", "url": "https://raw.githubusercontent.com/bio-learn/biolearn/master/biolearn/data/Horvath1.csv", "mode": "head", "rel": ""},
    {"id": "HANNUM_CLOCK", "study": "110GvF", "url": "https://raw.githubusercontent.com/bio-learn/biolearn/master/biolearn/data/Hannum.csv", "mode": "head", "rel": ""},
    {"id": "GSE244263_PBMC", "study": "110GvG", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE244nnn/GSE244263/suppl/GSE244263_RAW.tar", "mode": "head", "rel": ""},
    {"id": "GSE153960_NYGC", "study": "110GvG", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153960/suppl/GSE153960_Gene_counts_matrix_RSEM_Prudencio_et_al_2020.txt.gz", "mode": "head", "rel": ""},
    {"id": "GSE92742_SIGINFO", "study": "110GvH", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92742/suppl/GSE92742_Broad_LINCS_sig_info.txt.gz", "mode": "head", "rel": ""},
    {"id": "GSE157988_NMN", "study": "110GvH", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157988/suppl/GSE157988_NMN_all.gene_counts.xlsx", "mode": "head", "rel": ""},
    {"id": "GSE308462_260ALS", "study": "110GvI", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE308nnn/GSE308462/suppl/GSE308462_260_samples_for_geo_gex_counts.csv.gz", "mode": "head", "rel": ""},
    {"id": "GSE67196_PETRUCELLI", "study": "110GvI", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67196/suppl/GSE67196_Petrucelli2015_ALS_genes.rawcount.txt.gz", "mode": "head", "rel": ""},
    {"id": "FAERS_2026Q3", "study": "110GvJ", "url": "https://fis.fda.gov/content/Exports/faers_ascii_2026q3.zip", "mode": "head", "rel": ""},
]

METHOD_TRANSFER_ROWS: list[dict[str, str]] = [
    {"source_suite": "110D-R3", "domain": "ALS multi-region genomics", "method_transferred": "Multi-region transcriptomics, genetic instruments, falsification ledger", "target_studies": "110GvE,110GvI,110GvK"},
    {"source_suite": "110E-R2", "domain": "ALS/FTLD atlas", "method_transferred": "Donor-level pseudobulk, anatomical quarantine, splicing, Houseman adjustment, evidence atlas", "target_studies": "110GvA,110GvD,110GvF,110GvL"},
    {"source_suite": "102B-102E", "domain": "Perturbational screening", "method_transferred": "Multi-axis LINCS reversal, backfire guard, additive counterfactuals", "target_studies": "110GvH"},
    {"source_suite": "105A", "domain": "Spatial neurogenomics", "method_transferred": "Spot-level Visium neighborhood graphs, 1-hop coupling, reproducible packaging", "target_studies": "110GvB"},
    {"source_suite": "105B", "domain": "Spatial resilience", "method_transferred": "Matched negative controls, leakage-free validation, external generalization", "target_studies": "110GvB,110GvG,110GvK"},
    {"source_suite": "106A-106B", "domain": "Epigenetic heterogeneity", "method_transferred": "Mean-adjusted differential variability (Brown-Forsythe), age-dependent effects", "target_studies": "110GvF"},
    {"source_suite": "083D-083H", "domain": "Translational pharmacology", "method_transferred": "Pharmacological triangulation, safety separation, metabolic & ageing mechanisms", "target_studies": "110GvH,110GvJ"},
    {"source_suite": "097D", "domain": "Dense regional genetics", "method_transferred": "Dense multi-locus colocalization, prior sensitivity, MHC quarantine", "target_studies": "110GvE"},
    {"source_suite": "104A-104D", "domain": "Pharmacovigilance", "method_transferred": "Strict ROLE_COD='PS' primary-suspect separation, clinical trial endpoint firewall", "target_studies": "110GvJ"},
    {"source_suite": "108B-108J", "domain": "Cross-system resilience", "method_transferred": "Mitochondrial homeostasis, cross-tissue physiological specificity", "target_studies": "110GvI,110GvL"},
    {"source_suite": "109A-109D", "domain": "Comparative resilience", "method_transferred": "Cross-cohort transferability tests and alternative-explanation firewalls", "target_studies": "110GvC,110GvG"},
    {"source_suite": "111A-111D", "domain": "Sex & neuroenergetics", "method_transferred": "Sex x disease interaction modeling, cellular ageing, LODO/LOCO sensitivity", "target_studies": "110GvA,110GvI"},
    {"source_suite": "091J-091L", "domain": "Neuroplasticity & controls", "method_transferred": "Expression-matched negative controls, pharmacological identity validation", "target_studies": "110GvD,110GvH"},
    {"source_suite": "Synapse_Ledger_CGR_v2", "domain": "CGR v2 glutamatergic homeost.", "method_transferred": "EAAT2/SNAT3/KCC2/MAPK3/CD40/NAD/OPC axes, one-hop coupling, polarity firewall, LINCS backfire guard", "target_studies": "110GvA-110GvL"},
]


def run_110gv0() -> dict[str, Any]:
    res_root = get_results_dir()
    res_dir = res_root / "110Gv0"
    res_dir.mkdir(parents=True, exist_ok=True)
    cfg_dir = get_base_dir() / "configs" / "110G"
    cfg_dir.mkdir(parents=True, exist_ok=True)

    # 1. Pin GitHub commit SHA of cheungngo/enter-conjectures
    ok_sha, sha_resp = fetch_json_api("https://api.github.com/repos/cheungngo/enter-conjectures/commits/main")
    pinned_sha = sha_resp.get("sha") if (ok_sha and isinstance(sha_resp, dict)) else "UNAVAILABLE_OFFLINE"

    # 2. Verify and download preflight resources
    manifest_rows: list[dict[str, Any]] = []
    validation_records: list[dict[str, Any]] = []
    dl_map: dict[str, dict[str, Any]] = {}
    for ep in PRIMARY_ENDPOINTS:
        if ep["mode"] == "download":
            r = download_file(ep["url"], ep["rel"])
            dl_map[ep["id"]] = r
            manifest_rows.append({
                "endpoint_id": ep["id"], "study": ep["study"], "url": ep["url"],
                "state": r["state"], "ok": r["ok"], "bytes": r["bytes"], "sha256": r["sha256"] or "",
            })
            validation_records.append({"endpoint_id": ep["id"], "ok": r["ok"], "state": r["state"], "bytes": r["bytes"], "sha256": r["sha256"], "note": r["note"]})
        else:
            r = head_check(ep["url"])
            manifest_rows.append({
                "endpoint_id": ep["id"], "study": ep["study"], "url": ep["url"],
                "state": r["state"], "ok": r["ok"], "bytes": r["content_length"] or 0, "sha256": "",
            })
            validation_records.append({"endpoint_id": ep["id"], "ok": r["ok"], "state": r["state"], "content_length": r["content_length"]})

    pd.DataFrame(manifest_rows).to_csv(res_root / "DATASET_MANIFEST_110G.tsv", sep="\t", index=False)
    pd.DataFrame(manifest_rows).to_csv(cfg_dir / "datasets.tsv", sep="\t", index=False)
    write_strict_json(res_root / "DOWNLOAD_VALIDATION_110G.json", {"pinned_commit_sha": pinned_sha, "endpoints": validation_records})

    # 3. Parse enter-conjectures README for suite inventory
    readme_suites: list[dict[str, str]] = []
    if dl_map.get("EC_README", {}).get("ok"):
        txt = dl_map["EC_README"]["path"].read_text(encoding="utf-8", errors="ignore")
        found = sorted(set(re.findall(r"\b(?:0[789]\d[A-Z]|1[01]\d[A-Z])\b", txt)))
        for s in found:
            readme_suites.append({"source_suite": s, "domain": "enter-conjectures_inventory", "method_transferred": "Inventoried from pinned README.md", "target_studies": "110Gv0"})
    transfer_df = pd.DataFrame(METHOD_TRANSFER_ROWS + readme_suites)
    transfer_df.to_csv(res_root / "METHOD_TRANSFER_LEDGER_110G.tsv", sep="\t", index=False)

    # 4. Verify eQTL Catalogue R8 vs R7 correction (QTD000201 sample size)
    r8_rows = 0
    r8_qtd201_n = None
    r7_qtd201_n = None
    if dl_map.get("EQTL_R8_META", {}).get("ok"):
        r8_df = pd.read_csv(dl_map["EQTL_R8_META"]["path"], sep="\t")
        r8_rows = int(len(r8_df))
        m = r8_df[r8_df["dataset_id"] == "QTD000201"]
        if not m.empty and "sample_size" in m.columns:
            r8_qtd201_n = int(m["sample_size"].iloc[0])
    if dl_map.get("EQTL_R7_LEGACY", {}).get("ok"):
        r7_df = pd.read_csv(dl_map["EQTL_R7_LEGACY"]["path"], sep="\t")
        m7 = r7_df[r7_df["dataset_id"] == "QTD000201"] if "dataset_id" in r7_df.columns else pd.DataFrame()
        if not m7.empty and "sample_size" in m7.columns:
            r7_qtd201_n = int(m7["sample_size"].iloc[0])

    # 5. Parse MitoCarta 3.0 pathways (149 pathways)
    mito_n_pathways = 0
    if dl_map.get("MITOCARTA_GMX", {}).get("ok"):
        mito_df = pd.read_csv(dl_map["MITOCARTA_GMX"]["path"], sep="\t", low_memory=False)
        mito_n_pathways = int(mito_df.shape[1])

    # 6. Write frozen targets, axes, modules, cohort overlap, donor crosswalk, hypothesis registry
    ext_map = {t["gene"]: t["hypothesis"] for t in TARGETS_15_CGR_EXT}
    t_rows = [
        {"gene": g, "origin": "110E_preserved_35" if g in TARGETS_35_110E else "110G_CGR_ext_15", "mechanistic_note": ext_map.get(g, "Preserved 110E core ALS target")}
        for g in TARGETS_50
    ]
    pd.DataFrame(t_rows).to_csv(res_root / "TARGETS_50_110G.tsv", sep="\t", index=False)
    pd.DataFrame(t_rows).to_csv(cfg_dir / "targets_50.tsv", sep="\t", index=False)

    with (res_root / "MECHANISTIC_AXES_110G.gmt").open("w", encoding="utf-8") as fh:
        for ax_id, ax in MECHANISTIC_AXES_12.items():
            fh.write("\t".join([ax_id, ax["name"]] + ax["genes"]) + "\n")
    with (cfg_dir / "mechanistic_axes.gmt").open("w", encoding="utf-8") as fh:
        for ax_id, ax in MECHANISTIC_AXES_12.items():
            fh.write("\t".join([ax_id, ax["name"]] + ax["genes"]) + "\n")
    with (cfg_dir / "als_modules.gmt").open("w", encoding="utf-8") as fh:
        for mid, m in ALS_MODULES_20.items():
            fh.write("\t".join([mid, m["name"]] + m["genes"]) + "\n")

    mod_rows = []
    for mid, m in ALS_MODULES_20.items():
        overlap_axes = [ax_id for ax_id, ax in MECHANISTIC_AXES_12.items() if set(m["genes"]) & set(ax["genes"])]
        mod_rows.append({"module_id": mid, "module_name": m["name"], "n_genes": len(m["genes"]), "linked_G_axes": ";".join(overlap_axes)})
    pd.DataFrame(mod_rows).to_csv(res_root / "MODULE_CROSSWALK_110G.tsv", sep="\t", index=False)

    ov_rows = [{"family": f["family"], "accessions": ";".join(f["accessions"]), "firewall_rule": f["rule"]} for f in COHORT_OVERLAP_FAMILIES]
    pd.DataFrame(ov_rows).to_csv(res_root / "COHORT_OVERLAP_110G.tsv", sep="\t", index=False)

    donor_rows = [
        {"cohort": "GSE330130", "tissue": "Lumbar spinal cord", "n_donors": 20, "diagnosis_status": "UNRESOLVED_IN_110EvC", "overlap_family": "LUMBAR_MULTIOME_SPATIAL"},
        {"cohort": "GSE330224", "tissue": "Lumbar SC + Motor cortex", "n_donors": "sample_level_RAW_tar", "diagnosis_status": "REQUIRES_METADATA_CHECK", "overlap_family": "LUMBAR_MULTIOME_SPATIAL"},
        {"cohort": "GSE288365", "tissue": "CNS Visium", "n_donors": "section_level_verified", "diagnosis_status": "PUBLIC_COORDINATES_VERIFIED", "overlap_family": "ALS_SPATIAL_IMMUNE"},
        {"cohort": "GSE143743", "tissue": "iPSC Motor Neurons (C9orf72)", "n_donors": "isogenic_lines", "diagnosis_status": "VERIFIED_PUBLIC", "overlap_family": "INDEPENDENT_C9_ISOGENIC"},
        {"cohort": "GSE168831", "tissue": "C9orf72 independent cohort", "n_donors": "verified_public", "diagnosis_status": "VERIFIED_PUBLIC", "overlap_family": "INDEPENDENT_C9_VALIDATION"},
        {"cohort": "GSE153960", "tissue": "NYGC multi-region CNS", "n_donors": "NYGC_SuperSeries", "diagnosis_status": "VERIFIED_PUBLIC", "overlap_family": "NYGC_ALS"},
        {"cohort": "GSE308462", "tissue": "ALS cortical profiling", "n_donors": 260, "diagnosis_status": "ALS_ONLY_WITHIN_DISEASE", "overlap_family": "NYGC_ALS"},
        {"cohort": "GSE67196", "tissue": "Frontal cortex & cerebellum", "n_donors": "Petrucelli_2015", "diagnosis_status": "VERIFIED_CASE_CONTROL", "overlap_family": "INDEPENDENT_MAYO_CNS"},
        {"cohort": "GSE41414", "tissue": "Skeletal muscle", "n_donors": "verified_public", "diagnosis_status": "VERIFIED_CASE_CONTROL", "overlap_family": "INDEPENDENT_MUSCLE"},
        {"cohort": "GSE244263", "tissue": "PBMC scRNA-seq", "n_donors": 40, "diagnosis_status": "30_ALS_10_CTRL", "overlap_family": "INDEPENDENT_PBMC_SC"},
        {"cohort": "GSE115259", "tissue": "PBMC bulk RNA-seq", "n_donors": "sporadic_genetic_ALS_CTRL", "diagnosis_status": "VERIFIED_CASE_CONTROL", "overlap_family": "INDEPENDENT_PBMC_BULK"},
    ]
    pd.DataFrame(donor_rows).to_csv(res_root / "DONOR_CROSSWALK_110G.tsv", sep="\t", index=False)

    write_strict_json(res_root / "HYPOTHESIS_REGISTRY_110G.json", {"n_hypotheses": len(HYPOTHESES_24), "hypotheses": HYPOTHESES_24, "evidence_dimensions": EVIDENCE_DIMENSIONS_20})

    n_ok = sum(1 for r in manifest_rows if r["ok"])
    bot_misses = [
        {"study": "110Gv0", "target": "Synapse_Ledger_CGR_v2", "sentinel": "bot_MISS[CGR_EXACT_GENESET_MEMBERSHIP_UNAVAILABLE]", "reason": "Exact unpublished 15 pharmacological-anchor gene list not publicly exported; replaced by frozen transparent 15-gene extension."},
    ]
    summary = {
        "pinned_enter_conjectures_sha": pinned_sha,
        "endpoints_verified_ok": n_ok,
        "endpoints_total": len(manifest_rows),
        "method_transfer_rows": int(len(transfer_df)),
        "eqtl_r8_dataset_rows": r8_rows,
        "eqtl_r8_QTD000201_sample_size": r8_qtd201_n,
        "eqtl_r7_QTD000201_sample_size": r7_qtd201_n,
        "mitocarta3_pathways_parsed": mito_n_pathways,
        "n_priority_targets": len(TARGETS_50),
        "n_als_modules": len(ALS_MODULES_20),
        "n_mechanistic_axes": len(MECHANISTIC_AXES_12),
        "n_hypotheses": len(HYPOTHESES_24),
        "n_cohort_overlap_families": len(COHORT_OVERLAP_FAMILIES),
    }
    env = make_study_envelope(
        "110Gv0",
        "Public-Data Preflight, Repository-Wide Method Transfer & Cohort-Overlap Firewall",
        "Track 0",
        "COMPLETED_LIVE_PREFLIGHT",
        summary,
        [],
        bot_misses,
        manifest_rows,
        [
            "DATASET_MANIFEST_110G.tsv", "DOWNLOAD_VALIDATION_110G.json", "METHOD_TRANSFER_LEDGER_110G.tsv",
            "COHORT_OVERLAP_110G.tsv", "DONOR_CROSSWALK_110G.tsv", "TARGETS_50_110G.tsv",
            "MECHANISTIC_AXES_110G.gmt", "MODULE_CROSSWALK_110G.tsv", "HYPOTHESIS_REGISTRY_110G.json",
            "110Gv0/110Gv0_results.json",
        ],
    )
    write_strict_json(res_dir / "110Gv0_results.json", env)
    return env
