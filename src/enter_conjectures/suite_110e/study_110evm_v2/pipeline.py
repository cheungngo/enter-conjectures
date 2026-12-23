"""End-to-end orchestration, RFC 8259 JSON sealing, and SHA-256 verification for Study 110EvM v2.0.0."""

from __future__ import annotations

import datetime as dt
import hashlib
import json
from pathlib import Path
from typing import Any, Dict, Tuple

from .config import (
    DEFAULT_DATA_DIR,
    DEFAULT_ENTER_GENOMICS_ROOT,
    ENTER_SIS,
    FIGURES_DIR,
    GOVERNANCE,
    RESULTS_DIR,
    SCHEMA,
    STUDY_ID,
    SUITE_ID,
    SUITE_REVISION,
    VERSION,
)
from .enter_genomics_bridge import wire_enter_genomics
from .io_loaders import load_gse116622, load_gse67196, verify_input_files
from .analysis import build_ledgers, run_gse116622_forensics, run_gse67196_analysis
from .plotting import generate_all_figures


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _write_strict_json(path: Path, obj: Any) -> None:
    text = json.dumps(obj, indent=2, allow_nan=False)
    path.write_text(text + "\n", encoding="utf-8")


def run_pipeline(
    data_dir: Path | None = None,
    enter_genomics_root: Path | None = None,
    results_dir: Path | None = None,
) -> Dict[str, Any]:
    d_dir = Path(data_dir) if data_dir is not None else DEFAULT_DATA_DIR
    r_dir = Path(results_dir) if results_dir is not None else RESULTS_DIR
    f_dir = r_dir / "figures"
    r_dir.mkdir(parents=True, exist_ok=True)
    f_dir.mkdir(parents=True, exist_ok=True)

    eg = wire_enter_genomics(enter_genomics_root or DEFAULT_ENTER_GENOMICS_ROOT)
    eg_funcs = eg["functions"]

    input_witnesses = verify_input_files(d_dir)
    gse116_raw = load_gse116622(d_dir)
    gse67_raw = load_gse67196(d_dir)

    gse116_res = run_gse116622_forensics(gse116_raw, eg_funcs)
    gse67_res = run_gse67196_analysis(gse67_raw, gse116_res["gene_splice_summary"], eg_funcs)
    falsification_ledger, missingness_ledger = build_ledgers(gse116_raw, gse116_res, gse67_raw, gse67_res)

    figs = generate_all_figures(gse116_res, gse67_res, f_dir)

    # Write TSV tables
    tsv_outputs = {
        "GSE116622_SAMPLE_MANIFEST_110EvM_v2.tsv": gse116_res["sample_manifest"],
        "GSE116622_SIGNFLIP_CONCORDANCE_110EvM_v2.tsv": gse116_res["concordance_table"],
        "GSE116622_SDI_GROUP_TESTS_110EvM_v2.tsv": gse116_res["sdi_group_table"],
        "GSE116622_MODULE_SPLICING_110EvM_v2.tsv": gse116_res["module_splicing_table"],
        "GSE116622_TOP_ALS_CGR_JUNCTIONS_110EvM_v2.tsv": gse116_res["top_junctions_table"],
        "GSE67196_SAMPLE_MANIFEST_110EvM_v2.tsv": gse67_raw["meta"],
        "GSE67196_MODULE_DE_110EvM_v2.tsv": gse67_res["module_de_table"],
        "GSE67196_PAIRED_FCX_CER_110EvM_v2.tsv": gse67_res["paired_fcx_cer_table"],
        "GSE67196_TARGET35_ATLAS_110EvM_v2.tsv": gse67_res["target35_table"],
        "GSE67196_LODO15_SENSITIVITY_110EvM_v2.tsv": gse67_res["lodo_15_table"],
    }
    for fname, df in tsv_outputs.items():
        df.to_csv(r_dir / fname, sep="\t", index=False)

    # Master structured result JSON
    master_result = {
        "schema": SCHEMA,
        "study_id": STUDY_ID,
        "version": VERSION,
        "suite_id": SUITE_ID,
        "suite_revision": SUITE_REVISION,
        "enter_sis": ENTER_SIS,
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "governance": GOVERNANCE,
        "enter_genomics_wiring": {
            "versions": eg["versions"],
            "functions_invoked": [
                "cgr_enter.singlecell_audit.audit_expression_scale",
                "enter_cell.scoring.compute_gene_universe_certificate",
                "enter_cell.inference.donor_clustered_ols",
                "enter_cell.inference.paired_donor_contrast",
                "cgr_enter.donor_inference.exact_donor_signflip_test",
                "cgr_enter.donor_inference.donor_cluster_interval",
            ],
        },
        "input_witnesses": input_witnesses,
        "gse116622_summary": {
            "n_samples": int(len(gse116_raw["meta"])),
            "group_counts": gse116_raw["meta"]["sample_group"].value_counts().to_dict(),
            "total_leafcutter_junctions": gse116_raw["total_leafcutter_junctions"],
            "n_published_sig_junctions": int(len(gse116_raw["sig_junctions"])),
            "n_matched_raw_sig_junctions": gse116_raw["n_matched_sig_junctions"],
            "n_top_consensus_sdi_junctions": gse116_res["n_top_consensus_junctions"],
            "signflip_audit": gse116_res["signflip_audit"],
        },
        "gse67196_summary": {
            "n_samples": int(len(gse67_raw["meta"])),
            "n_fcx": int((gse67_raw["meta"]["region"] == "FCX").sum()),
            "n_cer": int((gse67_raw["meta"]["region"] == "CER").sum()),
            "n_paired_donors": gse67_res["n_paired_donors"],
            "unpaired_donors": gse67_res["unpaired_donors"],
            "fcx_genotype_counts": gse67_raw["meta"][gse67_raw["meta"]["region"] == "FCX"]["genotype"].value_counts().to_dict(),
            "cer_genotype_counts": gse67_raw["meta"][gse67_raw["meta"]["region"] == "CER"]["genotype"].value_counts().to_dict(),
            "scale_audit": gse67_res["scale_audit"],
            "gene_universe_certificates": gse67_res["gene_universe_certificates"],
            "regional_concordance": gse67_res["regional_concordance"],
            "splicing_expression_convergence": gse67_res["splicing_expression_convergence"],
        },
        "verdict_distribution": falsification_ledger["verdict_distribution"],
        "figures_generated": figs,
    }

    _write_strict_json(r_dir / "110EvM_v2_result.json", master_result)
    _write_strict_json(r_dir / "FALSIFICATION_LEDGER_110EvM_v2.json", falsification_ledger)
    _write_strict_json(r_dir / "MISSINGNESS_LEDGER_110EvM_v2.json", missingness_ledger)

    # Seal all result artifacts with SHA-256
    sealed_files = sorted(
        list(tsv_outputs.keys())
        + [
            "110EvM_v2_result.json",
            "FALSIFICATION_LEDGER_110EvM_v2.json",
            "MISSINGNESS_LEDGER_110EvM_v2.json",
        ]
        + figs
    )
    sha_map = {rel: _sha256(r_dir / rel) for rel in sealed_files}
    manifest = {
        "study_id": STUDY_ID,
        "version": VERSION,
        "revision": SUITE_REVISION,
        "n_sealed_artifacts": len(sha_map),
        "sha256": sha_map,
    }
    _write_strict_json(r_dir / "SHA256_MANIFEST_110EvM_v2.json", manifest)
    return master_result


def verify_sha256_manifest(results_dir: Path | None = None) -> Tuple[int, int]:
    r_dir = Path(results_dir) if results_dir is not None else RESULTS_DIR
    manifest = json.loads((r_dir / "SHA256_MANIFEST_110EvM_v2.json").read_text(encoding="utf-8"))
    ok, failed = 0, 0
    for rel, expected in manifest["sha256"].items():
        fpath = r_dir / rel
        if fpath.exists() and _sha256(fpath) == expected:
            ok += 1
        else:
            failed += 1
    return ok, failed
