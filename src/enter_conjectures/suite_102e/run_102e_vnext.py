"""Master runner for Study 102E vNext (102EvA v3.0 + 102EvB v9.0) under ENTER-SIS 4.4."""

from __future__ import annotations

import os
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from enter_conjectures.suite_102e.arm_a import run_102eva_v3
from enter_conjectures.suite_102e.arm_b import run_102evb_v9
from enter_conjectures.suite_102e.figures import generate_all_figures
from enter_conjectures.suite_102e.governance import (
    BAR_INCREMENT,
    ENTER_SIS_VERSION,
    GOVERNANCE_FLAGS,
    build_sha256_manifest,
    write_strict_json,
)


def main() -> None:
    out_dir = ROOT / "results"
    fig_dir = out_dir / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    downloads_dir = Path(os.environ.get("SUITE_102E_DOWNLOADS_DIR", str(Path(tempfile.gettempdir()) / "102E_work" / "downloads")))
    cache_102e = Path(os.environ.get("SUITE_102E_CACHE_DIR", str(Path(tempfile.gettempdir()) / "102E_work" / "cache")))
    cache_102b = Path(os.environ.get("SUITE_102B_CACHE_DIR", str(Path(tempfile.gettempdir()) / "102B_work" / "cache")))
    cache_102c = Path(os.environ.get("SUITE_102C_CACHE_DIR", str(Path(tempfile.gettempdir()) / "102C_work" / "cache")))

    print("[1/4] Running 102EvA v3.0 (4-region SEA-AD re-audit + live 6-region psych replication)...")
    res_a = run_102eva_v3(
        out_dir=out_dir,
        downloads_dir=downloads_dir,
        cache_102b=cache_102b,
        cache_102c=cache_102c,
    )

    print("[2/4] Running 102EvB v9.0 (live 14-section Visium + ENTER M1 + 27-donor MERFISH + LIBD SCZ)...")
    res_b = run_102evb_v9(
        gse220442_dir=cache_102e / "GSE220442_extracted",
        gse220442_meta=cache_102e / "GSE220442_metadata.csv.gz",
        gse226663_dir=cache_102e / "GSE226663_extracted",
        downloads_dir=downloads_dir,
        libd_dir=cache_102e / "libd_scz",
        out_dir=out_dir,
        n_perms=500,
    )

    print("[3/4] Generating 300-DPI publication figures...")
    figs = generate_all_figures(out_dir, fig_dir)

    print("[4/4] Writing master JSON and SHA-256 manifest...")
    master = {
        "study": "Study_102E_vNext",
        "arms": ["102EvA_v3.0", "102EvB_v9.0"],
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "enter_sis_version": ENTER_SIS_VERSION,
        "evidentiary_tier_lock": GOVERNANCE_FLAGS["EVIDENTIARY_TIER_LOCK"],
        "bar_increment": BAR_INCREMENT,
        "governance_flags": GOVERNANCE_FLAGS,
        "figures": figs,
        "arm_a": res_a,
        "arm_b": res_b,
    }
    write_strict_json(out_dir / "102E_vNext_master_results.json", master)

    all_files = sorted([f for f in out_dir.rglob('*') if f.is_file() and f.name != '102E_vNext_sha256_manifest.json'])
    manifest = build_sha256_manifest(out_dir, all_files)
    write_strict_json(out_dir / "102E_vNext_sha256_manifest.json", manifest)
    print(f"Done. Generated {len(figs)} figures and {len(manifest)} tracked result files.")


if __name__ == "__main__":
    main()
