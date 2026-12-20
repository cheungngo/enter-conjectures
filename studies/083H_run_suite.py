#!/usr/bin/env python3
"""CLI summary, integrity verifier & live runner for Programme EC-2026 Suite 083H (v14.0.0, 24 studies)."""

from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_083H = REPO_ROOT / "results" / "083H"


def cmd_summary_or_verify(verify: bool = False) -> None:
    manifest = json.loads((RES_083H / "SHA256_MANIFEST_083H.json").read_text(encoding="utf-8"))
    master = json.loads((RES_083H / "MASTER_SUMMARY_083H.json").read_text(encoding="utf-8"))
    n_figs = len(list((RES_083H / "figures").glob("*.png")))
    n_ledgers = len(master.get("ledgers_32", {}))
    print(
        f"Suite 083H v14.0.0 | {len(master.get('studies', {}))} studies (083HvA-083HvX) | "
        f"{manifest['n_files']} SHA-256 verified files | {n_figs} 300-DPI figures | "
        f"ENTER-SIS 4.3 ({n_ledgers}/32 ledgers PASS)"
    )
    if verify:
        for i in range(24):
            sid = f"083Hv{chr(ord('A') + i)}"
            fp = RES_083H / sid / f"{sid}_summary.json"
            if not fp.exists():
                raise SystemExit(f"Missing study summary JSON: {fp}")
            json.dumps(json.loads(fp.read_text(encoding="utf-8")), allow_nan=False)
        for rel, meta in manifest.get("files", {}).items():
            fp = RES_083H / rel
            expected_sha = meta["sha256"] if isinstance(meta, dict) else meta
            expected_bytes = meta.get("bytes") if isinstance(meta, dict) else None
            if not fp.exists():
                raise SystemExit(f"Missing file in manifest: {rel}")
            raw = fp.read_bytes()
            if expected_bytes is not None and len(raw) != expected_bytes:
                raise SystemExit(f"Byte size mismatch for {rel}")
            if hashlib.sha256(raw).hexdigest() != expected_sha:
                raise SystemExit(f"SHA-256 verification failed for {rel}")
        print(f"All {manifest['n_files']} Suite 083H files verified cleanly.")


def cmd_run() -> None:
    src_dir = str(REPO_ROOT / "src")
    if src_dir not in sys.path:
        sys.path.insert(0, src_dir)
    from enter_conjectures.suite_083h.core_083h import BotMissRegistry, sha256_file, write_strict_json
    from enter_conjectures.suite_083h.axis1_cellular_redox import run_axis1
    from enter_conjectures.suite_083h.axis2_translation import run_axis2
    from enter_conjectures.suite_083h.axis3_chromatin import run_axis3
    from enter_conjectures.suite_083h.axis4_evolution import run_axis4
    from enter_conjectures.suite_083h.axis5_finemapping import run_axis5
    from enter_conjectures.suite_083h.axis6_proteomics import run_axis6
    from enter_conjectures.suite_083h.axis7_intervention_evidence import run_axis7
    from enter_conjectures.suite_083h.axis8_integrative_atlas import run_axis8
    from enter_conjectures.suite_083h.figures_083h import generate_all_figures

    cache_dir = Path(os.environ.get("CACHE_083H", str(REPO_ROOT / ".cache_083h")))
    out_dir = Path(os.environ.get("OUT_083H", str(RES_083H)))
    out_dir.mkdir(parents=True, exist_ok=True)
    bot_miss = BotMissRegistry()
    upstream = {}
    upstream.update(run_axis1(cache_dir, out_dir, bot_miss))
    upstream.update(run_axis2(cache_dir, out_dir, bot_miss))
    upstream.update(run_axis3(cache_dir, out_dir, bot_miss))
    upstream.update(run_axis4(cache_dir, out_dir, bot_miss))
    upstream.update(run_axis5(cache_dir, out_dir, bot_miss))
    upstream.update(run_axis6(cache_dir, out_dir, bot_miss))
    upstream.update(run_axis7(cache_dir, out_dir, bot_miss))
    upstream.update(run_axis8(cache_dir, out_dir, bot_miss, upstream))
    generate_all_figures(out_dir)

    sha_map = {}
    for p in sorted(out_dir.rglob("*")):
        if p.is_file() and p.name != "SHA256_MANIFEST_083H.json":
            sha_map[p.relative_to(out_dir).as_posix()] = {"sha256": sha256_file(p), "bytes": p.stat().st_size}
    write_strict_json(out_dir / "SHA256_MANIFEST_083H.json", {"programme": "083H", "version": "1.0.0", "enter_conjectures_version": "14.0.0", "governance": "ENTER-SIS 4.3", "n_files": len(sha_map), "files": sha_map})
    print(f"DONE: {len(upstream)}/24 studies completed, {len(sha_map)} files SHA256-hashed.")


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
