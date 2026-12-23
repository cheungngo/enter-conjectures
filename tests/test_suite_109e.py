"""Dual-mode zero-bare-assert pytest suite for Programme EC-2026 Suite 109E (v1.0.0, 24 live studies)."""
from __future__ import annotations

import ast
import csv
import hashlib
import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "109E"
PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_109e"
NB_PATH = REPO_ROOT / "notebooks" / "Programme_109E_24Studies.ipynb"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def _strict_json(path: Path):
    def _reject(c: str):
        raise ValueError(f"Non-RFC8259 token {c} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_01_all_24_studies_present_and_strict_json() -> None:
    expected = [f"109Ev{chr(c)}" for c in range(ord("A"), ord("X") + 1)]
    live_n = 0
    partial_n = 0
    for sid in expected:
        p = RES_DIR / "study_results" / f"{sid}.json"
        _check(p.is_file(), f"Missing {p}")
        d = _strict_json(p)
        _check(d.get("study_id") == sid, f"study_id mismatch in {p}")
        st = d.get("status")
        if st == "LIVE_COMPLETED":
            live_n += 1
        elif st == "PARTIAL_LIVE_WITH_BOT_MISS":
            partial_n += 1
        else:
            raise AssertionError(f"Unexpected status {st} in {sid}")
    _check(live_n == 17 and partial_n == 7, f"Expected 17 LIVE + 7 PARTIAL, got {live_n}+{partial_n}")


def test_02_conjectures_and_20_ledgers_pass() -> None:
    with (RES_DIR / "ledgers" / "109E_CONJECTURES_H01_H24.csv").open(encoding="utf-8") as fh:
        conjs = list(csv.DictReader(fh))
    _check(len(conjs) == 24, f"Expected 24 conjectures, got {len(conjs)}")

    with (RES_DIR / "ledgers" / "109E_20LEDGER_AUDIT.csv").open(encoding="utf-8") as fh:
        ledgers = list(csv.DictReader(fh))
    _check(len(ledgers) == 20, f"Expected 20 ledgers, got {len(ledgers)}")
    for row in ledgers:
        st = str(row.get("status", row.get("result", ""))).upper()
        _check("PASS" in st, f"Ledger failed: {row}")


def test_03_bot_miss_registry_zero_imputation() -> None:
    with (RES_DIR / "bot_miss" / "109E_BOT_MISS_REGISTRY.csv").open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    _check(len(rows) == 7, f"Expected 7 bot_MISS witnesses, got {len(rows)}")
    for r in rows:
        raw = json.dumps(r).lower()
        _check("bot_miss[" in raw, f"Missing typed bot_MISS[...] token in {r}")


def test_04_key_empirical_findings_109eva_to_109evw() -> None:
    b = _strict_json(RES_DIR / "study_results" / "109EvB.json")
    _check(abs(float(b["steiger_p"]) - 0.174) < 0.02, f"Unexpected 109EvB steiger_p: {b.get('steiger_p')}")

    d = _strict_json(RES_DIR / "study_results" / "109EvD.json")
    _check(float(d["median_attenuation_pct"]) > 55.0, f"Unexpected 109EvD attenuation: {d.get('median_attenuation_pct')}")
    _check(int(d["n_tost_equivalent"]) == 6, f"Expected 6/6 TOST equivalent in 109EvD, got {d.get('n_tost_equivalent')}")

    m = _strict_json(RES_DIR / "study_results" / "109EvM.json")
    _check(m.get("status") == "LIVE_COMPLETED", "109EvM must be LIVE_COMPLETED")

    w = _strict_json(RES_DIR / "study_results" / "109EvW.json")
    _check(w.get("status") == "LIVE_COMPLETED", "109EvW must be LIVE_COMPLETED")


def test_05_locked_panel_and_master_summary() -> None:
    panel = _strict_json(RES_DIR / "panel" / "ENTER_EPIRES_24_v1.0.json")
    ms = _strict_json(RES_DIR / "109E_MASTER_SUMMARY.json")
    _check(ms.get("governance", {}).get("PUBLIC_DATA_ONLY") is True, "PUBLIC_DATA_ONLY must be True")
    _check(ms.get("governance", {}).get("MISSING_AS_ZERO") is False, "MISSING_AS_ZERO must be False")
    _check(ms.get("governance", {}).get("BAR_INCREMENT") == 0, "BAR_INCREMENT must be 0")
    _check(len(ms.get("studies", {})) == 24, "Master summary must contain 24 studies")
    _check(bool(panel), "Locked panel JSON must be non-empty")


def test_06_figures_and_interactive_dashboard() -> None:
    figs = sorted((RES_DIR / "figures").glob("Fig*.png"))
    _check(len(figs) == 6, f"Expected 6 publication figures, got {len(figs)}")
    for fp in figs:
        _check(fp.stat().st_size > 20_000, f"Figure too small: {fp.name}")
    dash = RES_DIR / "109E_Interactive_Dashboard.html"
    _check(dash.is_file() and dash.stat().st_size > 5_000, "Missing or empty 109E_Interactive_Dashboard.html")


def test_07_dual_schema_sha256_manifest_56_files() -> None:
    mp = RES_DIR / "SHA256_MANIFEST_109E.json"
    m = _strict_json(mp)
    _check(m.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Wrong manifest schema: {m.get('schema')}")
    files_map = m.get("files", {})
    entries = m.get("entries", [])
    sha_map = m.get("sha256", {})
    _check(len(files_map) == 56 and len(entries) == 56 and len(sha_map) == 56, "Manifest must hold 56 entries across all 3 views")
    for rel, expected in files_map.items():
        fp = RES_DIR / rel
        _check(fp.is_file(), f"Missing manifest file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == expected, f"SHA-256 mismatch on {rel}")


def test_08_all_json_strict_rfc8259() -> None:
    jsons = sorted(RES_DIR.rglob("*.json"))
    _check(len(jsons) >= 27, f"Expected >=27 JSON files in results/109E, got {len(jsons)}")
    for jf in jsons:
        _strict_json(jf)


def test_09_portability_ast_and_zero_bare_asserts() -> None:
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) >= 2, "Expected suite_109e package files")
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        asserts = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        _check(asserts == 0, f"Bare assert found in {pf.name}")
        for tok in ("/tmp/", "/content/", "/working_dir/"):
            _check(tok not in src, f"Forbidden path {tok} found in {pf.name}")

    nb = _strict_json(NB_PATH)
    cells = nb.get("cells", [])
    _check(len(cells) == 9, f"Expected 9 cells in {NB_PATH.name}, got {len(cells)}")
    for idx, c in enumerate(cells):
        src = "".join(c.get("source", []))
        for tok in ("/tmp/", "/working_dir/"):
            _check(tok not in src, f"Forbidden path {tok} in notebook cell {idx}")
        if c.get("cell_type") == "code":
            cleaned = "\n".join(l for l in src.splitlines() if not l.lstrip().startswith(("!", "%")))
            ast.parse(cleaned)


def test_10_grader_v260_and_drift_70() -> None:
    import enter_conjectures
    import enter_conjectures_grader

    _check("109E" in enter_conjectures.__suites__, "109E must be registered in __suites__")
    _check(enter_conjectures.__version__ == "77.0.0", f"Expected v77.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures_grader.__version__ == "2.61.0", f"Expected grader v2.60.0, got {enter_conjectures_grader.__version__}")

    grades_p = REPO_ROOT / "results" / "grader" / "study_grades_1488.json"
    _check(grades_p.is_file(), "Missing study_grades_1488.json")
    g = _strict_json(grades_p)
    studies = g.get("studies", g if isinstance(g, list) else [])
    s109e = [r for r in studies if r.get("suite") == "109E"]
    _check(len(s109e) == 24, f"Expected 24 graded 109E studies, got {len(s109e)}")

    drift_p = REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json"
    drifts = _strict_json(drift_p)
    dlist = drifts.get("issues", drifts if isinstance(drifts, list) else [])
    ids = {r.get("issue_id") for r in dlist}
    _check("DRIFT-70" in ids, "DRIFT-70 missing from legacy_drift_audit.json")
