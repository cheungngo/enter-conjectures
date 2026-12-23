"""CLI entrypoint for Programme 112B-R3 (run | verify | summary)."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import common
    import step1_112bv0_setup as s1
    import step2_track1_genetics as s2
    import step3_track2_sc_exposure as s3
    import step4_track3_struct_evo as s4
    import step5_track4_tox_onco_pv as s5
    import step6_track5_ledger_figs_tests as s6
else:
    from . import common
    from . import step1_112bv0_setup as s1
    from . import step2_track1_genetics as s2
    from . import step3_track2_sc_exposure as s3
    from . import step4_track3_struct_evo as s4
    from . import step5_track4_tox_onco_pv as s5
    from . import step6_track5_ledger_figs_tests as s6


def verify_manifest() -> int:
    mpath = common.RESULTS_DIR / "SHA256_MANIFEST_112B_R3.json"
    if not mpath.exists():
        print("[FAIL] Manifest missing:", mpath)
        return 1
    m = json.loads(mpath.read_text(encoding="utf-8"))
    ok, fail = 0, 0
    for rel, meta in m.get("files", {}).items():
        fp = common.RESULTS_DIR / rel
        if not fp.exists() or common.sha256_file(fp) != meta["sha256"]:
            print(f"[FAIL] Hash mismatch or missing: {rel}")
            fail += 1
        else:
            ok += 1
    print(f"[VERIFY] {ok}/{ok + fail} files matched SHA256_MANIFEST_112B_R3.json")
    return 0 if fail == 0 else 1


def print_summary() -> int:
    gpath = common.RESULTS_DIR / "grader" / "112BvO_adjudication_and_grader_R3.json"
    if not gpath.exists():
        print("[WARN] Grader output not found. Run --run first.")
        return 1
    g = json.loads(gpath.read_text(encoding="utf-8"))
    print(f"Programme 112B-R3 | Slots: {g['ledger_total_slots']:,} | Verdict H40: {g['verdict_H40']}")
    for row in g.get("study_grades_17", []):
        print(f"  {row['study']:6s} | {row['hypothesis']:10s} | {str(row['verdict']):24s} | {row['rigor']:2s}/{row['evidence']:2s} | {row['metric']}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Programme 112B-R3 runner")
    ap.add_argument("mode", nargs="?", default="summary", choices=["run", "verify", "summary"])
    args = ap.parse_args()
    if args.mode == "run":
        s1.main()
        s2.main()
        s3.main()
        s4.main()
        s5.main()
        s6.main()
        return verify_manifest()
    if args.mode == "verify":
        return verify_manifest()
    return print_summary()


if __name__ == "__main__":
    raise SystemExit(main())
