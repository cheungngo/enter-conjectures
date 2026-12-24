#!/usr/bin/env python3
"""Unified CLI runner & verifier for Suite CONN01B-R2 (Tri-Axis Polyamine-OXPHOS-ORAI1 v2.0.0)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from enter_conjectures.suite_conn01b_r2 import (  # noqa: E402
    stage1_v0_vA_vB_vC,
    stage2_vD_vE_vF_vG,
    stage3_vH_figs_manifest,
    stage4_vI_orai1_finemap_ld,
    stage5_vJ_aorta_scrna_oxphos,
    stage6_vK_pharma_faers_ot,
    stage7_v2_synthesis_figs_manifest,
    verify_artifacts,
)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run or verify Programme EC-2026 Suite CONN01B-R2 (v2.0.0)"
    )
    parser.add_argument(
        "--verify",
        action="store_true",
        help="Verify all 13 strict RFC-8259 study JSONs and 74 SHA-256 manifest entries offline.",
    )
    parser.add_argument(
        "--summary",
        action="store_true",
        help="Print a concise summary of CONN01B-R2 Wave-3 results.",
    )
    parser.add_argument(
        "--wave",
        choices=["r1", "r2", "all"],
        default=None,
        help="Execute live stages: r1 (v0-vH), r2 (vI-vK + R2 synthesis), or all.",
    )
    args = parser.parse_args()

    if args.wave in ("r1", "all"):
        stage1_v0_vA_vB_vC.main()
        stage2_vD_vE_vF_vG.main()
        stage3_vH_figs_manifest.main()
    if args.wave in ("r2", "all"):
        stage4_vI_orai1_finemap_ld.main()
        stage5_vJ_aorta_scrna_oxphos.main()
        stage6_vK_pharma_faers_ot.main()
        stage7_v2_synthesis_figs_manifest.main()

    if args.verify or (args.wave is None and not args.summary):
        res = verify_artifacts(ROOT)
        print(
            f"Verified {res['studies_verified']} studies and "
            f"{res['manifest_files_verified']} SHA-256 manifest entries "
            f"({res['schema']})."
        )

    if args.summary:
        syn_p = ROOT / "results" / "CONN01B_R2" / "studies" / "CONN01BvH_R2.json"
        syn = json.loads(syn_p.read_text(encoding="utf-8"))
        print(
            json.dumps(
                {
                    "suite": syn.get("suite"),
                    "version": syn.get("version"),
                    "n_studies_total": syn.get("n_studies_total"),
                    "n_studies_r1_preserved": syn.get("n_studies_r1_preserved"),
                    "n_studies_r2_expanded": syn.get("n_studies_r2_expanded"),
                    "status": syn.get("status"),
                },
                indent=2,
            )
        )


if __name__ == "__main__":
    main()
