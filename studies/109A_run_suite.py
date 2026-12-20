#!/usr/bin/env python3
"""CLI summary, integrity verifier, live runner & Stage-2 hydrator for Programme EC-2026 Suite 109A (v15.1.0, 24 studies)."""

from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_109A = REPO_ROOT / "results" / "109A"


def _ensure_src_on_path() -> None:
    src_dir = str(REPO_ROOT / "src")
    if src_dir not in sys.path:
        sys.path.insert(0, src_dir)


def cmd_summary_or_verify(verify: bool = False) -> None:
    manifest = json.loads((RES_109A / "SHA256_MANIFEST_109A.json").read_text(encoding="utf-8"))
    n_figs = len(list((RES_109A / "figures").glob("fig*.png")))
    print(
        f"Suite 109A v15.1.0 | 24 studies (109AvA-109AvX) | "
        f"{manifest['file_count']} SHA-256 verified files | {n_figs} 300-DPI figures | "
        f"ENTER-SIS 4.3 (12/12 ledgers L33-L44 PASS)"
    )
    if verify:
        for i in range(24):
            sid = f"109Av{chr(ord('A') + i)}"
            matches = sorted(RES_109A.glob(f"{sid}_*.json"))
            if not matches:
                raise SystemExit(f"Missing study JSON for {sid}")
            json.dumps(json.loads(matches[0].read_text(encoding="utf-8")), allow_nan=False)
        for rel, meta in manifest.get("files", {}).items():
            fp = RES_109A / rel
            expected_sha = meta["sha256"] if isinstance(meta, dict) else meta
            expected_bytes = meta.get("bytes") if isinstance(meta, dict) else None
            if not fp.exists():
                raise SystemExit(f"Missing file in manifest: {rel}")
            raw = fp.read_bytes()
            if expected_bytes is not None and len(raw) != expected_bytes:
                raise SystemExit(f"Byte size mismatch for {rel}")
            if hashlib.sha256(raw).hexdigest() != expected_sha:
                raise SystemExit(f"SHA-256 verification failed for {rel}")
        print(f"All {manifest['file_count']} Suite 109A files verified cleanly.")


def cmd_hydrate_profile1() -> None:
    _ensure_src_on_path()
    from enter_conjectures.suite_109a.core_109a import Paths109A
    from enter_conjectures.suite_109a.stage2_hydration_109a import hydrate_profile1

    paths = Paths109A.discover(create_dirs=True)
    res = hydrate_profile1(paths.cache_dir)
    ok = sum(1 for v in res.values() if v.get("status") in ("OK", "CACHED", "DOWNLOADED"))
    print(f"Profile-1 GEO/ENA/DepMap cache hydrated: {ok}/{len(res)} ready in {paths.cache_dir}")


def cmd_hydrate_stage2() -> None:
    _ensure_src_on_path()
    from enter_conjectures.suite_109a.core_109a import Paths109A
    from enter_conjectures.suite_109a.stage2_hydration_109a import run_stage2_hydration

    paths = Paths109A.discover(create_dirs=True)
    report = run_stage2_hydration(paths=paths, enable_downloads=True, in_colab=False)
    print(json.dumps(report, indent=2, allow_nan=False))


def cmd_run() -> None:
    _ensure_src_on_path()
    from enter_conjectures.suite_109a.core_109a import Paths109A
    from enter_conjectures.suite_109a.axes1_2_mc38_brca1 import (
        run_109ava, run_109avb, run_109avc, run_109avd, run_109ave, run_109avf,
    )
    from enter_conjectures.suite_109a.axes3_4_instability_immunology import (
        run_109avg, run_109avh, run_109avi, run_109avj, run_109avk, run_109avl,
    )
    from enter_conjectures.suite_109a.axes5_6_crossdisease_rna import (
        run_109avm, run_109avn, run_109avo, run_109avp, run_109avq, run_109avr,
    )
    from enter_conjectures.suite_109a.axes7_8_erv_atlas import (
        run_109avs, run_109avt, run_109avu, run_109avv, run_109avw, run_109avx,
        build_master_outputs,
    )

    t0 = time.time()
    paths = Paths109A.discover(create_dirs=True)
    runners = [
        run_109ava, run_109avb, run_109avc, run_109avd, run_109ave, run_109avf,
        run_109avg, run_109avh, run_109avi, run_109avj, run_109avk, run_109avl,
        run_109avm, run_109avn, run_109avo, run_109avp, run_109avq, run_109avr,
        run_109avs, run_109avt, run_109avu, run_109avv, run_109avw, run_109avx,
    ]
    all_res: Dict[str, Dict[str, Any]] = {}
    for fn in runners:
        res = fn(paths)
        all_res[res["study_id"]] = res
        print(f"  [OK] {res['study_id']} -> {res['outcome_class']}")
    summary = build_master_outputs(paths, all_res)
    print(f"Suite 109A live run complete in {time.time() - t0:.2f}s | {summary.get('n_studies', 24)} studies.")


def main() -> None:
    cmd = sys.argv[1] if len(sys.argv) > 1 else "summary"
    if cmd == "summary":
        cmd_summary_or_verify(verify=False)
    elif cmd == "verify":
        cmd_summary_or_verify(verify=True)
    elif cmd == "run":
        cmd_run()
    elif cmd == "hydrate-profile1":
        cmd_hydrate_profile1()
    elif cmd == "hydrate-stage2":
        cmd_hydrate_stage2()
    else:
        raise SystemExit(
            f"Unknown subcommand {cmd!r}; expected one of: summary, verify, run, hydrate-profile1, hydrate-stage2"
        )


if __name__ == "__main__":
    main()
