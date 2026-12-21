#!/usr/bin/env python3
"""
Study 103EvB v4.0 (Upgraded from v3.0) — ENTER-SIS 4.4 / cheungngo/enter-genomics v0.10.0
Tension-1 Forensic Audit: PDE4C Ensembl/GENCODE ID-Split & GPL570 206792_x_at
Cross-Hybridization (CIST1///PDE4C) + Live Ensembl/MyGene/GTEx v2 Verification +
Molecular Distinguishability Audit + Cross-Cohort PDE4B Dominance Meta-Audit.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any, Dict

import numpy as np
import pandas as pd
import enter_genomics as eg

_SCRIPT_DIR = Path(globals().get("__file__", ".")).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from enter_103e_common import (
    BAR_INCREMENT,
    build_execution_witness_and_manifest,
    enforce_bar_zero,
    find_input_file,
    resolve_dirs,
    safe_get_json,
    write_strict_json,
)

ARM_ID = "103EvB"
ARM_VERSION = "v4.0"


def run_live_forensic_checks() -> Dict[str, Any]:
    """Live Ensembl GRCh38, MyGene.info, and GTEx Portal v2 forensic checks."""
    out: Dict[str, Any] = {}
    for sym in ("PDE4C", "PDE4B", "PDE4A", "PDE4D", "CIST1"):
        d, m = safe_get_json(
            f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{sym}?content-type=application/json"
        )
        out[f"ensembl_{sym}"] = {
            "status": m["status"],
            "id": d.get("id") if isinstance(d, dict) else None,
            "chr": d.get("seq_region_name") if isinstance(d, dict) else None,
            "start": d.get("start") if isinstance(d, dict) else None,
            "end": d.get("end") if isinstance(d, dict) else None,
        }

    for probe in ("206792_x_at", "206791_s_at", "211302_s_at", "203708_at"):
        d, m = safe_get_json(
            f"https://mygene.info/v3/query?q=reporter:{probe}&species=human&fields=symbol,ensembl.gene,name"
        )
        hits = d.get("hits", []) if isinstance(d, dict) else []
        syms = sorted({h.get("symbol") for h in hits if h.get("symbol")})
        out[f"mygene_{probe}"] = {
            "status": m["status"],
            "n_hits": len(hits),
            "mapped_symbols": syms,
            "cross_hybridizing": len(syms) > 1,
        }

    d, m = safe_get_json("https://gtexportal.org/api/v2/reference/gene?geneId=PDE4C")
    out["gtex_v2_PDE4C"] = {
        "status": m["status"],
        "gencode_ids": [x.get("gencodeId") for x in (d.get("data", []) if isinstance(d, dict) else [])],
    }
    return out


def run_103EvB_v4(data_dir: Path, out_dir: Path, skip_live_api: bool = False) -> Dict[str, Any]:
    enforce_bar_zero()
    p_hyp = find_input_file(data_dir, "103EvB_v3_tension1_hypothesis_ledger.csv", "103EvB_v3_results")
    p_dup = find_input_file(data_dir, "103EvB_v3_gpl570_probe_dupilumab_audit.csv", "103EvB_v3_results")
    p_gtex = find_input_file(data_dir, "103EvB_v3_gtex_gene_expression.csv", "103EvB_v3_results")
    p_iso = find_input_file(data_dir, "103EvB_v3_gtex_pde4c_isoforms.csv", "103EvB_v3_results")
    p_bulk = find_input_file(data_dir, "103EvB_v3_bulk_rnaseq_gse121212_pde4.csv", "103EvB_v3_results")
    p_coll = find_input_file(data_dir, "103EvB_v3_ensembl_gencode_collision.csv", "103EvB_v3_results")
    p_spec = find_input_file(data_dir, "103EvB_v3_gpl570_probe_specificity.csv", "103EvB_v3_results")
    p_exon = find_input_file(data_dir, "103EvB_v3_gtex_exon_3p_dropout.csv", "103EvB_v3_results")

    df_hyp = pd.read_csv(p_hyp)
    df_dup = pd.read_csv(p_dup)
    df_gtex = pd.read_csv(p_gtex)
    df_iso = pd.read_csv(p_iso)
    df_bulk = pd.read_csv(p_bulk)

    live_checks = {"status": "SKIPPED_SELFTEST"} if skip_live_api else run_live_forensic_checks()

    pde4_bulk = df_bulk[df_bulk["gene"].isin(["PDE4A", "PDE4B", "PDE4C", "PDE4D"])].copy()
    pde4b_cpm = float(pde4_bulk.loc[pde4_bulk["gene"] == "PDE4B", "median_CPM_AD_LS"].iloc[0])
    pde4c_cpm = float(pde4_bulk.loc[pde4_bulk["gene"] == "PDE4C", "median_CPM_AD_LS"].iloc[0])
    pde4b_over_4c_ratio = pde4b_cpm / max(pde4c_cpm, 1e-6)

    gtex_skin = df_gtex[df_gtex["tissue"].str.contains("Skin", case=False, na=False)]
    gtex_piv = gtex_skin.pivot_table(index="tissue", columns="gene", values="median_tpm", aggfunc="median")
    genes_4 = ["PDE4A", "PDE4B", "PDE4C", "PDE4D"]
    mat_rows = []
    for col in ("median_CPM_AD_LS", "median_CPM_AD_NL", "median_CPM_HC"):
        mat_rows.append([float(pde4_bulk.loc[pde4_bulk["gene"] == g, col].iloc[0]) for g in genes_4])
    for t in gtex_piv.index:
        mat_rows.append([float(gtex_piv.loc[t, g]) if g in gtex_piv.columns else 0.0 for g in genes_4])
    B_x = np.asarray(mat_rows, dtype=float)
    dist_audit = eg.audit_molecular_distinguishability(B_x, condition_threshold=15.0)
    cond_num = float(getattr(dist_audit, "condition_number", np.linalg.cond(B_x)))
    is_dist = bool(getattr(dist_audit, "is_distinguishable", getattr(dist_audit, "distinguishable", cond_num <= 15.0)))

    probe_audit = df_dup[df_dup["gene"].isin(["PDE4C", "PDE4B", "PDE4A", "PDE4D"])][
        ["gse", "probeset_id", "gene", "audit_role", "floor_clamped",
         "lfc_LS_vs_HC", "p_LS_vs_HC", "lfc_DupW16_vs_W0", "p_DupW16_vs_W0",
         "spearman_r_vs_206792_x_at", "spearman_r_vs_SCORAD"]
    ].copy()

    obs_cert = eg.ObservationCertificate(
        latent_target="PDE4C_catalytic_activity_skin",
        observed_entity="Affymetrix_GPL570_206792_x_at",
        measurement_platform="Affymetrix_HG_U133_Plus_2",
        observation_unit="bulk_skin_biopsy_probe_intensity",
        independence_unit="patient_biopsy",
        sampling_design=eg.TemporalDesignKind.LONGITUDINAL_MEASUREMENT,
        functional_activity_measured=False,
        longitudinal_change_measured=True,
        interpretation_limit="CROSS_HYBRIDIZING_PROBE_CIST1_PDE4C",
        bar_increment=BAR_INCREMENT,
    )

    out_probe = out_dir / "103EvB_v4_pde4_probe_dupilumab_audit.csv"
    out_bulk = out_dir / "103EvB_v4_bulk_rnaseq_pde4_dominance.csv"
    out_hyp = out_dir / "103EvB_v4_hypothesis_ledger.csv"
    out_live = out_dir / "103EvB_v4_live_forensic_verification.json"

    probe_audit.to_csv(out_probe, index=False)
    pde4_bulk.to_csv(out_bulk, index=False)
    df_hyp.to_csv(out_hyp, index=False)
    write_strict_json(out_live, live_checks)

    summary = {
        "arm": f"{ARM_ID}_{ARM_VERSION}",
        "pde4b_median_cpm_ad_ls": round(pde4b_cpm, 4),
        "pde4c_median_cpm_ad_ls": round(pde4c_cpm, 4),
        "pde4b_to_pde4c_ratio_ad_ls": round(pde4b_over_4c_ratio, 2),
        "n_pde4c_gtex_isoforms": int(len(df_iso)),
        "distinguishability_condition_number": round(cond_num, 3),
        "distinguishability_is_distinguishable": is_dist,
        "observation_certificate_limit": obs_cert.interpretation_limit,
        "live_206792_x_at_symbols": (
            live_checks.get("mygene_206792_x_at", {}).get("mapped_symbols")
            if isinstance(live_checks, dict) else None
        ),
        "n_hypotheses_confirmed": int((df_hyp["empirical_tier"] == "H1_CONFIRMED_MECHANISM").sum()),
        "bar_increment": BAR_INCREMENT,
    }
    out_sum = out_dir / "103EvB_v4_summary.json"
    write_strict_json(out_sum, summary)

    build_execution_witness_and_manifest(
        arm_id=ARM_ID,
        arm_version=ARM_VERSION,
        script_name="103EvB_v4.py",
        requested_method="Tension1_PDE4C_Forensic_Audit_Live_Ensembl_MyGene_GTEx_Distinguishability",
        executed_method="Tension1_PDE4C_Forensic_Audit_Live_Ensembl_MyGene_GTEx_Distinguishability",
        input_files=[p_hyp, p_dup, p_gtex, p_iso, p_bulk, p_coll, p_spec, p_exon],
        output_files=[out_probe, out_bulk, out_hyp, out_live, out_sum],
        parameters={"condition_threshold": 15.0, "skip_live_api": skip_live_api},
        summary_metrics=summary,
        out_dir=out_dir,
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Study 103EvB v4.0 (ENTER-SIS 4.4)")
    parser.add_argument("--data-dir", type=str, default=None)
    parser.add_argument("--out-dir", type=str, default=None)
    parser.add_argument("--self-test", action="store_true")
    args, _ = parser.parse_known_args()
    data_dir, out_dir = resolve_dirs(f"{ARM_ID}_v4", args.data_dir, args.out_dir)
    res = run_103EvB_v4(data_dir, out_dir, skip_live_api=args.self_test)
    print(f"[{ARM_ID} {ARM_VERSION}] DONE:", res)


if __name__ == "__main__":
    main()
