"""End-to-end execution pipeline for Study 110EvC v2.0 (Revision 110E-R3)."""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict

import pandas as pd

from enter_conjectures.suite_110e.study_110evc_v2 import ENTER_SIS_VERSION, REVISION, STUDY_ID, __version__
from enter_conjectures.suite_110e.study_110evc_v2.analysis import run_all_analyses
from enter_conjectures.suite_110e.study_110evc_v2.config import (
    DEFAULT_DATA_DIR,
    DEFAULT_RESULTS_DIR,
    EXPECTED_H5AD_SHA256,
    GOVERNANCE_FLAGS,
)
from enter_conjectures.suite_110e.study_110evc_v2.enter_genomics_bridge import get_wiring_metadata
from enter_conjectures.suite_110e.study_110evc_v2.io_stream import (
    ensure_public_datasets,
    sha256_file,
    stream_gse330130_pseudobulk,
)
from enter_conjectures.suite_110e.study_110evc_v2.modules import get_all_panel_genes
from enter_conjectures.suite_110e.study_110evc_v2.plotting import generate_all_figures


def _write_strict_json(path: Path, payload: Any) -> None:
    """Write strict RFC 8259 JSON (allow_nan=False)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False)
    path.write_text(text + "\n", encoding="utf-8")


def run_pipeline(
    data_dir: Path = DEFAULT_DATA_DIR,
    results_dir: Path = DEFAULT_RESULTS_DIR,
) -> Dict[str, Any]:
    """Run full upgraded 110EvC v2.0 live pipeline and seal all output artifacts."""
    results_dir.mkdir(parents=True, exist_ok=True)
    figures_dir = results_dir / "figures"

    h5_path, mat_path = ensure_public_datasets(data_dir)
    panel_genes = get_all_panel_genes()
    atlas = stream_gse330130_pseudobulk(h5_path=h5_path, panel_genes=panel_genes)

    analysis_out = run_all_analyses(atlas)
    fig_paths = generate_all_figures(atlas=atlas, results=analysis_out, figures_dir=figures_dir)

    # Save tabular outputs
    atlas.donor_manifest.to_csv(results_dir / "DONOR_MANIFEST_110EvC_v2.tsv", sep="\t", index=False)
    pd.DataFrame(analysis_out["compositional_shifts"]).to_csv(
        results_dir / "COMPOSITIONAL_SHIFTS_110EvC_v2.tsv", sep="\t", index=False
    )
    pd.DataFrame(analysis_out["kitagawa_decomposition"]).to_csv(
        results_dir / "KITAGAWA_DECOMPOSITION_110EvC_v2.tsv", sep="\t", index=False
    )
    pd.DataFrame(analysis_out["pseudobulk_modules"]).to_csv(
        results_dir / "PSEUDOBULK_MODULES_110EvC_v2.tsv", sep="\t", index=False
    )
    pd.DataFrame(analysis_out["paired_niche_contrasts"]).to_csv(
        results_dir / "PAIRED_NICHE_CONTRASTS_110EvC_v2.tsv", sep="\t", index=False
    )
    pd.DataFrame(analysis_out["target35_atlas"]).to_csv(
        results_dir / "TARGET35_CELLTYPE_ATLAS_110EvC_v2.tsv", sep="\t", index=False
    )

    # Save Falsification & Missingness Ledgers
    _write_strict_json(
        results_dir / "FALSIFICATION_LEDGER_110EvC_v2.json",
        {
            "study_id": STUDY_ID,
            "version": __version__,
            "revision": REVISION,
            "enter_sis": ENTER_SIS_VERSION,
            "verdict_distribution": analysis_out["verdict_distribution"],
            "hypotheses": analysis_out["hypotheses"],
        },
    )
    _write_strict_json(
        results_dir / "MISSINGNESS_LEDGER_110EvC_v2.json",
        {
            "study_id": STUDY_ID,
            "version": __version__,
            "zero_missing_as_zero_imputation": True,
            "witnesses": analysis_out["missingness_witnesses"],
        },
    )

    # Master result JSON
    master_result = {
        "schema": "ENTER-110E-STUDY/2.0",
        "study_id": STUDY_ID,
        "version": __version__,
        "suite_id": "110E",
        "suite_revision": REVISION,
        "enter_sis": ENTER_SIS_VERSION,
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "governance": GOVERNANCE_FLAGS,
        "enter_genomics_wiring": get_wiring_metadata(),
        "dataset_witness": {
            "gse_accession": "GSE330130",
            "h5ad_filename": h5_path.name,
            "h5ad_size_bytes": atlas.h5_size_bytes,
            "h5ad_sha256": atlas.h5_sha256,
            "sha256_matches_110e_r2": atlas.h5_sha256 == EXPECTED_H5AD_SHA256,
            "series_matrix_sha256": sha256_file(mat_path),
            "n_nuclei": atlas.n_nuclei,
            "n_genes": atlas.n_genes,
            "n_panel_genes_extracted": len(atlas.panel_genes),
            "reference_cohort_note": "GSE190442 (Yadav et al. 2023 adult human lumbar spinal cord snRNA-seq, 55,289 nuclei) cited as anatomical reference; cervical GSE287257 remains strictly quarantined.",
        },
        "scale_audit": analysis_out["scale_audit"],
        "covariate_balance": analysis_out["covariate_balance"],
        "cell_type_dominance": analysis_out["cell_type_dominance"],
        "claim_ceiling_cards": analysis_out["claim_ceiling_cards"],
        "gene_universe_certificates": analysis_out["gene_universe_certificates"],
        "ambient_soup_audit": analysis_out["ambient_soup_audit"],
        "lodo_15_sensitivity": analysis_out["lodo_15_sensitivity"],
        "sex_stratification": analysis_out["sex_stratification"],
        "verdict_distribution": analysis_out["verdict_distribution"],
        "figures_generated": [p.name for p in fig_paths],
    }
    _write_strict_json(results_dir / "110EvC_v2_result.json", master_result)

    # Seal all artifacts in results_dir with SHA-256
    manifest_map: Dict[str, str] = {}
    for fp in sorted(results_dir.rglob("*")):
        if fp.is_file() and fp.name != "SHA256_MANIFEST_110EvC_v2.json":
            rel = fp.relative_to(results_dir).as_posix()
            manifest_map[rel] = sha256_file(fp)
    _write_strict_json(
        results_dir / "SHA256_MANIFEST_110EvC_v2.json",
        {
            "study_id": STUDY_ID,
            "version": __version__,
            "revision": REVISION,
            "n_sealed_artifacts": len(manifest_map),
            "sha256": manifest_map,
        },
    )
    return master_result
