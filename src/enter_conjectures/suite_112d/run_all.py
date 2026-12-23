"""Unified CLI runner and SHA-256 manifest verifier for Programme 112D-R2."""
from __future__ import annotations

import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from suite_112d import (
    step1_112dv0_setup,
    step2_track1_intestinal,
    step3_tracks2_4_exp,
    step4_tracks5_7_islets_genetics,
    step5_track8_ledger_figs_tests,
)
from enter_conjectures.suite_112d.common import RESULTS_DIR, sha256_file


def run_all() -> None:
    step1_112dv0_setup.main()
    step2_track1_intestinal.main()
    step3_tracks2_4_exp.main()
    step4_tracks5_7_islets_genetics.main()
    step5_track8_ledger_figs_tests.main()


def verify_manifest() -> None:
    mpath = RESULTS_DIR / "SHA256_MANIFEST_112D_R2.json"
    if not mpath.exists():
        raise SystemExit(f"Missing manifest: {mpath}")
    m = json.loads(mpath.read_text(encoding="utf-8"))
    ok = 0
    for entry in m["files"]:
        fp = RESULTS_DIR / entry["path"]
        if not fp.exists():
            raise SystemExit(f"Missing sealed file: {entry['path']}")
        actual = sha256_file(fp)
        if actual != entry["sha256"]:
            raise SystemExit(f"SHA256 mismatch for {entry['path']}: {actual} != {entry['sha256']}")
        ok += 1
    print(f"[VERIFY] {ok}/{len(m['files'])} files matched SHA256_MANIFEST_112D_R2.json")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    if cmd == "verify":
        verify_manifest()
    elif cmd == "run":
        run_all()
    else:
        raise SystemExit(f"Unknown command: {cmd}. Use 'run' or 'verify'.")
