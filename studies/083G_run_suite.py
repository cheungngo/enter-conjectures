#!/usr/bin/env python3
"""CLI summary, integrity verifier & live runner for Programme EC-2026 Suite 083G (v13.0.0, 20 studies)."""

from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_083G = REPO_ROOT / "results" / "083G"


def cmd_summary_or_verify(verify: bool = False) -> None:
    manifest = json.loads((RES_083G / "SHA256_MANIFEST.json").read_text(encoding="utf-8"))
    atlas = json.loads((RES_083G / "083GvT_dynamic_resilience_atlas.json").read_text(encoding="utf-8"))
    n_figs = len(list((RES_083G / "figures").glob("*.png")))
    eff_rank = atlas.get("effective_dimensionality_shannon_rank")
    print(
        f"Suite 083G v13.0.0 | 20 studies (083GvA-083GvT) | "
        f"{manifest['file_count']} SHA-256 verified files | {n_figs} 300-DPI figures | "
        f"SVD_eff_rank={eff_rank:.3f}"
    )
    if verify:
        for prefix in [f"083Gv{c}" for c in "ABCDEFGHIJKLMNOPQRST"]:
            matches = sorted(RES_083G.glob(f"{prefix}_*.json"))
            if not matches:
                raise SystemExit(f"Missing study JSON for {prefix}")
            data = json.loads(matches[0].read_text(encoding="utf-8"))
            json.dumps(data, allow_nan=False)
        for rel, meta in manifest.get("files", {}).items():
            fp = RES_083G / rel
            expected_sha = meta["sha256"] if isinstance(meta, dict) else meta
            expected_bytes = meta.get("bytes") if isinstance(meta, dict) else None
            if not fp.exists():
                raise SystemExit(f"Missing file in manifest: {rel}")
            raw = fp.read_bytes()
            if expected_bytes is not None and len(raw) != expected_bytes:
                raise SystemExit(f"Byte size mismatch for {rel}")
            if hashlib.sha256(raw).hexdigest() != expected_sha:
                raise SystemExit(f"SHA-256 verification failed for {rel}")
        print(f"All {manifest['file_count']} Suite 083G files verified cleanly.")


def cmd_run() -> None:
    src_dir = str(REPO_ROOT / "src")
    if src_dir not in sys.path:
        sys.path.insert(0, src_dir)
    from enter_conjectures.suite_083g.core_083g import Paths083G
    from enter_conjectures.suite_083g.axis1_2_muscle_epigenomics import (
        run_083gva, run_083gvb, run_083gvc, run_083gvd,
        run_083gve, run_083gvf, run_083gvg, run_083gvh,
    )
    from enter_conjectures.suite_083g.axis3_4_metabolic_genetics import (
        run_083gvi, run_083gvj, run_083gvk, run_083gvl,
        run_083gvm, run_083gvn, run_083gvo,
    )
    from enter_conjectures.suite_083g.axis5_6_evolution_atlas import (
        run_083gvp, run_083gvq, run_083gvr, run_083gvs, run_083gvt,
    )

    t0 = time.time()
    paths = Paths083G.discover()
    studies = [
        ("083GvA", run_083gva), ("083GvB", run_083gvb), ("083GvC", run_083gvc), ("083GvD", run_083gvd),
        ("083GvE", run_083gve), ("083GvF", run_083gvf), ("083GvG", run_083gvg), ("083GvH", run_083gvh),
        ("083GvI", run_083gvi), ("083GvJ", run_083gvj), ("083GvK", run_083gvk), ("083GvL", run_083gvl),
        ("083GvM", run_083gvm), ("083GvN", run_083gvn), ("083GvO", run_083gvo),
        ("083GvP", run_083gvp), ("083GvQ", run_083gvq), ("083GvR", run_083gvr), ("083GvS", run_083gvs),
    ]
    results: Dict[str, Dict[str, Any]] = {}
    for sid, fn in studies:
        ts = time.time()
        res = fn(paths)
        results[sid] = res
        print(f"[{sid}] {res.get('status')} | {res.get('outcome_class')} ({time.time() - ts:.2f}s) | bot_MISS={len(res.get('bot_miss_witnesses', []))}")
    ts = time.time()
    atlas = run_083gvt(paths, results)
    print(f"[083GvT] {atlas.get('status')} ({time.time() - ts:.2f}s) | eff_rank={atlas.get('effective_dimensionality_shannon_rank'):.3f} | figs={len(atlas.get('figures_300dpi', []))} | total={time.time() - t0:.2f}s")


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
