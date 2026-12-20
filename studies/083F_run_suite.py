#!/usr/bin/env python3
"""CLI summary, integrity verifier & live runner for Programme EC-2026 Suite 083F (v12.0.0, 20 studies)."""

from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_083F = REPO_ROOT / "results" / "083F"


def cmd_summary_or_verify(verify: bool = False) -> None:
    manifest = json.loads((RES_083F / "SHA256_MANIFEST.json").read_text(encoding="utf-8"))
    atlas = json.loads((RES_083F / "083FvL_integrative_evidence_atlas.json").read_text(encoding="utf-8"))
    l20 = atlas.get("l20_audit_detail", {})
    n_figs = len(list((RES_083F / "figures").glob("*.png")))
    print(
        f"Suite 083F v12.0.0 | 20 studies (083FvA-083FvT) | "
        f"{manifest['n_files']} SHA-256 verified files | {n_figs} 300-DPI figures | "
        f"L20={l20.get('status')} (violations={l20.get('n_violations')})"
    )
    if verify:
        for prefix in [f"083Fv{c}" for c in "ABCDEFGHIJKLMNOPQRST"]:
            matches = sorted(RES_083F.glob(f"{prefix}_*.json"))
            if not matches:
                raise SystemExit(f"Missing study JSON for {prefix}")
            data = json.loads(matches[0].read_text(encoding="utf-8"))
            json.dumps(data, allow_nan=False)
        files_map = manifest.get("files", {})
        for rel, expected in files_map.items():
            fp = RES_083F / rel
            if not fp.exists() or hashlib.sha256(fp.read_bytes()).hexdigest() != expected:
                raise SystemExit(f"SHA-256 verification failed for {rel}")
        print(f"All {manifest['n_files']} Suite 083F files verified cleanly.")


def cmd_run() -> None:
    src_dir = str(REPO_ROOT / "src")
    if src_dir not in sys.path:
        sys.path.insert(0, src_dir)
    from enter_conjectures.suite_083f.core_083f import Paths083F
    from enter_conjectures.suite_083f.phase1_core_studies import (
        run_083fva, run_083fvb, run_083fvd, run_083fve, run_083fvf,
        run_083fvh, run_083fvj, run_083fvq, run_083fvs,
    )
    from enter_conjectures.suite_083f.phase2_tissue_comparative import (
        run_083fvc, run_083fvg, run_083fvi, run_083fvn, run_083fvo, run_083fvp,
    )
    from enter_conjectures.suite_083f.phase3_4_predictive_atlas import (
        run_083fvk, run_083fvl, run_083fvm, run_083fvr, run_083fvt,
    )

    t0 = time.time()
    paths = Paths083F.discover()
    studies = [
        ("083FvA", run_083fva), ("083FvB", run_083fvb), ("083FvD", run_083fvd),
        ("083FvE", run_083fve), ("083FvF", run_083fvf), ("083FvH", run_083fvh),
        ("083FvJ", run_083fvj), ("083FvQ", run_083fvq), ("083FvS", run_083fvs),
        ("083FvC", run_083fvc), ("083FvG", run_083fvg), ("083FvI", run_083fvi),
        ("083FvN", run_083fvn), ("083FvO", run_083fvo), ("083FvP", run_083fvp),
        ("083FvK", run_083fvk), ("083FvM", run_083fvm), ("083FvR", run_083fvr),
        ("083FvT", run_083fvt),
    ]
    results: Dict[str, Dict[str, Any]] = {}
    for sid, fn in studies:
        ts = time.time()
        res = fn(paths)
        results[sid] = res
        print(f"[{sid}] {res.get('status')} ({time.time() - ts:.2f}s) | bot_MISS={len(res.get('bot_miss_witnesses', []))}")
    ts = time.time()
    atlas = run_083fvl(paths, results)
    print(f"[083FvL] {atlas.get('status')} ({time.time() - ts:.2f}s) | figs={len(atlas.get('figures_300dpi', []))} | total_elapsed={time.time() - t0:.2f}s")


def main() -> None:
    cmd = sys.argv[1] if len(sys.argv) > 1 else "summary"
    if cmd == "summary":
        cmd_summary_or_verify(verify=False)
    elif cmd == "verify":
        cmd_summary_or_verify(verify=True)
    elif cmd == "run":
        cmd_run()
    else:
        raise SystemExit(f"Unknown command: {cmd!r}. Use: summary | verify | run")


if __name__ == "__main__":
    main()
