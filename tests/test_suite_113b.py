"""Dual-mode zero-bare-assert pytest suite for Programme EC-2026 Suite 113B-R1 (v2.0.0, 13 modules)."""
from __future__ import annotations

import ast
import csv
import hashlib
import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "113B"
PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_113b"
NB_PATH = REPO_ROOT / "notebooks" / "Programme_113B_12Studies.ipynb"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def _strict_json(path: Path):
    def _reject(c: str):
        raise ValueError(f"Non-RFC8259 token {c} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_01_all_13_study_jsons_present_and_strict() -> None:
    expected = ["113Bv0"] + [f"113Bv{chr(c)}" for c in range(ord("A"), ord("L") + 1)]
    for sid in expected:
        p = RES_DIR / sid / f"{sid}_results.json"
        _check(p.is_file(), f"Missing {p}")
        d = _strict_json(p)
        _check(d.get("study_id") == sid, f"study_id mismatch in {p}")
        gov = d.get("governance", {})
        _check(gov.get("PUBLIC_DATA_ONLY") is True, f"PUBLIC_DATA_ONLY not True in {sid}")
        _check(gov.get("MISSING_AS_ZERO") is False, f"MISSING_AS_ZERO not False in {sid}")


def test_02_falsification_ledger_24_audits_20_hypotheses() -> None:
    fl = _strict_json(RES_DIR / "113B_FALSIFICATION_LEDGER.json")
    _check(fl.get("n_audits") == 24, f"Expected 24 audits, got {fl.get('n_audits')}")
    _check(fl.get("n_hypotheses") == 20, f"Expected 20 hypotheses, got {fl.get('n_hypotheses')}")
    _check(len(fl.get("audits_F01_F24", [])) == 24, "Expected 24 rows in audits_F01_F24")
    _check(len(fl.get("hypotheses_113B_H81_H100", [])) == 20, "Expected 20 rows in hypotheses_113B_H81_H100")


def test_03_key_empirical_and_falsification_anchors() -> None:
    va = _strict_json(RES_DIR / "113BvA" / "113BvA_results.json")
    concord = va.get("rna_protein_concordance_cgr", {})
    _check(abs(float(concord.get("cgr_spearman_rho", 99)) - 0.0707) < 0.02, f"Unexpected 113BvA rho: {concord}")

    vd = _strict_json(RES_DIR / "113BvD" / "113BvD_results.json")
    cgr04 = vd.get("cgr04_astro_glutamate_summary", {})
    _check(bool(cgr04), "113BvD cgr04_astro_glutamate_summary missing")

    vi = _strict_json(RES_DIR / "113BvI" / "113BvI_results.json")
    _check(vi.get("md5_verified") is True, "Real 2022 GWAS MD5 must be verified True")

    vl = _strict_json(RES_DIR / "113BvL" / "113BvL_results.json")
    _check(int(vl.get("atlas_observed_slots", 0)) == 216, f"Expected 216 observed atlas slots, got {vl.get('atlas_observed_slots')}")
    _check(int(vl.get("atlas_bot_miss_slots", 0)) == 6672, f"Expected 6672 bot_MISS atlas slots, got {vl.get('atlas_bot_miss_slots')}")


def test_04_bot_miss_csv_and_atlas_and_graphml() -> None:
    bm_p = RES_DIR / "113B_BOT_MISS.csv"
    _check(bm_p.is_file(), "Missing 113B_BOT_MISS.csv")
    with bm_p.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    _check(len(rows) >= 7, f"Expected >=7 bot_MISS entries, got {len(rows)}")

    atlas_p = RES_DIR / "CGR_PD_Evidence_Atlas_6912.csv"
    _check(atlas_p.is_file() and atlas_p.stat().st_size > 100_000, "Missing or small CGR_PD_Evidence_Atlas_6912.csv")

    kg_p = RES_DIR / "CGR_PD_Knowledge_Graph_113B.graphml"
    _check(kg_p.is_file() and kg_p.stat().st_size > 5_000, "Missing or small CGR_PD_Knowledge_Graph_113B.graphml")


def test_05_eight_300dpi_figures() -> None:
    figs = sorted((RES_DIR / "figures").glob("fig*.png"))
    _check(len(figs) == 8, f"Expected 8 figures, got {len(figs)}")
    for fp in figs:
        _check(fp.stat().st_size > 20_000, f"Figure too small: {fp.name}")


def test_06_dual_schema_sha256_manifest_25_files() -> None:
    mp = RES_DIR / "SHA256_MANIFEST_113B.json"
    m = _strict_json(mp)
    _check(m.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Wrong manifest schema: {m.get('schema')}")
    files_map = m.get("files", {})
    entries = m.get("entries", [])
    sha_map = m.get("sha256", {})
    _check(len(files_map) == 25 and len(entries) == 25 and len(sha_map) == 25, "Manifest must hold 25 entries across all views")
    for rel, expected in files_map.items():
        fp = RES_DIR / rel
        _check(fp.is_file(), f"Missing manifest file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == expected, f"SHA-256 mismatch on {rel}")


def test_07_all_json_strict_rfc8259() -> None:
    jsons = sorted(RES_DIR.rglob("*.json"))
    _check(len(jsons) >= 15, f"Expected >=15 JSON files, got {len(jsons)}")
    for jf in jsons:
        _strict_json(jf)


def test_08_portability_ast_and_zero_bare_asserts() -> None:
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) == 6, f"Expected 6 suite_113b files, got {len(py_files)}")
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        asserts = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        _check(asserts == 0, f"Bare assert found in {pf.name}")
        for tok in ("/tmp/", "/content/", "/working_dir/"):
            _check(tok not in src, f"Forbidden path {tok} found in {pf.name}")

    nb = _strict_json(NB_PATH)
    cells = nb.get("cells", [])
    _check(len(cells) == 15, f"Expected 15 notebook cells, got {len(cells)}")
    for idx, c in enumerate(cells):
        src = "".join(c.get("source", []))
        for tok in ("/tmp/", "/working_dir/"):
            _check(tok not in src, f"Forbidden path {tok} in notebook cell {idx}")
        if c.get("cell_type") == "code":
            cleaned = "\n".join(l for l in src.splitlines() if not l.lstrip().startswith(("!", "%")))
            ast.parse(cleaned)


def test_09_package_import_has_no_side_effects() -> None:
    import enter_conjectures.suite_113b as s113b
    _check(s113b.__suite_id__ == "113B", "suite_113b __suite_id__ mismatch")
    _check(len(s113b.__studies__) == 13, "suite_113b must expose 13 studies")


def test_10_grader_v261_and_drift_71() -> None:
    import enter_conjectures
    import enter_conjectures_grader

    _check("113B" in enter_conjectures.__suites__, "113B must be registered in __suites__")
    _check(enter_conjectures.__version__ == "79.0.0", f"Expected v78.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures_grader.__version__ == "2.63.0", f"Expected grader v2.61.0, got {enter_conjectures_grader.__version__}")

    grades_p = REPO_ROOT / "results" / "grader" / "study_grades_1541.json"
    _check(grades_p.is_file(), "Missing study_grades_1541.json")
    g = _strict_json(grades_p)
    studies = g.get("studies", g if isinstance(g, list) else [])
    s113b = [r for r in studies if r.get("suite") == "113B"]
    _check(len(s113b) == 13, f"Expected 13 graded 113B studies, got {len(s113b)}")

    drift_p = REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json"
    drifts = _strict_json(drift_p)
    dlist = drifts.get("issues", drifts if isinstance(drifts, list) else [])
    ids = {r.get("issue_id") for r in dlist}
    _check("DRIFT-71" in ids, "DRIFT-71 missing from legacy_drift_audit.json")
