"""
Suite 110F-R1 — Dual-Mode Verification Test Suite (ENTER-SIS 4.4)
Zero bare `assert` statements so `pytest -q` and `python3 -O -m pytest -q` execute identically.
"""

from __future__ import annotations

import ast
import csv
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONFIGS_DIR = ROOT / "configs" / "110F"
RESULTS_DIR = ROOT / "results" / "110F"
NOTEBOOK_PATH = ROOT / "notebooks" / "Programme_110F_33Studies.ipynb"

EXPECTED_ARMS = [
    "110Fv0",
    "110FvA", "110FvB", "110FvC", "110FvD", "110FvE",
    "110FvF", "110FvG", "110FvH", "110FvI",
    "110FvJ", "110FvK", "110FvL", "110FvM",
    "110FvN", "110FvO", "110FvP", "110FvQ", "110FvR",
    "110FvS", "110FvT", "110FvU", "110FvV",
    "110FvW", "110FvX", "110FvY", "110FvZ",
    "110FvAA", "110FvAB", "110FvAC", "110FvAD",
    "110FvAE", "110FvAF",
]

PERMITTED_VERDICTS = {
    "SUPPORTED",
    "PARTIALLY_SUPPORTED",
    "CONTRADICTED",
    "CONTEXT_DEPENDENT",
    "INCONCLUSIVE",
    "NOT_IDENTIFIABLE",
    "UNSUPPORTED",
    "DISCONFIRMED",
}

PERMITTED_ATLAS_STATES = {
    "OBSERVED_POSITIVE",
    "OBSERVED_NEGATIVE",
    "OBSERVED_NULL",
    "MISSING_BOT_MISS",
    "INAPPLICABLE",
    "INCONCLUSIVE",
}


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _check_strict_json(path: Path):
    raw = path.read_text(encoding="utf-8")

    def _reject_const(token: str):
        raise ValueError(f"Non-RFC-8259 JSON token {token} in {path}")

    obj = json.loads(raw, parse_constant=_reject_const)

    def _walk(node, loc="$"):
        if isinstance(node, float):
            _require(not (math.isnan(node) or math.isinf(node)), f"Non-finite float at {path}:{loc}")
        elif isinstance(node, dict):
            for k, v in node.items():
                _walk(v, f"{loc}.{k}")
        elif isinstance(node, list):
            for i, v in enumerate(node):
                _walk(v, f"{loc}[{i}]")

    _walk(obj)
    return obj


def test_enter_genomics_imports() -> None:
    import enter_core
    import enter_coloc
    import enter_cell

    _require(hasattr(enter_core, "__version__"), "enter_core missing __version__")
    _require(hasattr(enter_coloc, "__version__"), "enter_coloc missing __version__")
    _require(hasattr(enter_cell, "__version__"), "enter_cell missing __version__")


def test_zero_bare_asserts_in_this_test_file() -> None:
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"))
    bare_asserts = [node.lineno for node in ast.walk(tree) if isinstance(node, ast.Assert)]
    _require(len(bare_asserts) == 0, f"Bare assert statements found on lines: {bare_asserts}")


def test_all_33_arm_summaries_exist_and_strict_rfc8259_json() -> None:
    for arm in EXPECTED_ARMS:
        p = RESULTS_DIR / arm / f"{arm}_summary.json"
        _require(p.exists(), f"Missing arm summary: {p}")
        data = _check_strict_json(p)
        _require(isinstance(data, dict) and len(data) > 0, f"Empty summary dict in {p}")


def test_reference_layer_separation_and_cgr_exact_boundary() -> None:
    als20 = _check_strict_json(CONFIGS_DIR / "ALS20_frozen.json")
    cgr_pub = _check_strict_json(CONFIGS_DIR / "CGR_PUBLIC24_frozen.json")
    cgr_exact = _check_strict_json(CONFIGS_DIR / "CGR_EXACT_status.json")

    _require(len(als20.get("modules", als20)) >= 20, "ALS20 frozen registry incomplete")
    _require(len(cgr_pub.get("modules", cgr_pub)) == 24, "CGR-PUBLIC24 must contain exactly 24 modules")
    _require(
        cgr_exact.get("status") == "bot_MISS[CGR_EXACT_GENESET_MEMBERSHIP_UNAVAILABLE]",
        f"CGR-EXACT boundary violated: {cgr_exact}",
    )


def test_60_hypotheses_and_claim_regressions() -> None:
    fl = _check_strict_json(RESULTS_DIR / "FALSIFICATION_LEDGER_110F.json")
    hyps = fl.get("hypotheses", [])
    _require(len(hyps) == 60, f"Expected 60 hypotheses, got {len(hyps)}")
    for h in hyps:
        _require(h.get("verdict") in PERMITTED_VERDICTS, f"Invalid verdict {h.get('verdict')} for {h.get('id')}")
        _require(bool(h.get("empirical_evidence")), f"Empty empirical_evidence for {h.get('id')}")

    with (RESULTS_DIR / "CLAIM_REGRESSION_075_MND.tsv").open(encoding="utf-8") as fh:
        rows_075 = list(csv.DictReader(fh, delimiter="\t"))
    _require(len(rows_075) == 14, f"Expected 14 075_MND claims, got {len(rows_075)}")

    with (RESULTS_DIR / "CLAIM_REGRESSION_110E.tsv").open(encoding="utf-8") as fh:
        rows_110e = list(csv.DictReader(fh, delimiter="\t"))
    _require(len(rows_110e) == 30, f"Expected 30 110E hypotheses, got {len(rows_110e)}")


def test_evidence_atlas_1920_cells_no_missing_as_zero() -> None:
    ea = _check_strict_json(RESULTS_DIR / "110F_EVIDENCE_ATLAS.json")
    _require(ea.get("n_targets") == 60, f"Expected 60 targets, got {ea.get('n_targets')}")
    _require(ea.get("n_dimensions") == 32, f"Expected 32 dimensions, got {ea.get('n_dimensions')}")
    _require(ea.get("n_total_cells") == 1920, f"Expected 1920 cells, got {ea.get('n_total_cells')}")
    counts = ea.get("cell_status_counts", {})
    _require(sum(counts.values()) == 1920, f"Cell status counts do not sum to 1920: {counts}")
    for st in counts:
        _require(st in PERMITTED_ATLAS_STATES, f"Unexpected atlas cell state: {st}")
    _require(counts.get("MISSING_BOT_MISS", 0) > 0, "Expected explicit MISSING_BOT_MISS cells (no missing-as-zero)")


def test_24_publication_figures_present_and_nonempty() -> None:
    figs = sorted((RESULTS_DIR / "figures").glob("Fig*.png"))
    _require(len(figs) == 24, f"Expected 24 figures, got {len(figs)}")
    for fig in figs:
        _require(fig.stat().st_size >= 15_000, f"Figure too small: {fig.name} ({fig.stat().st_size} bytes)")


def test_sha256_manifest_dual_schema_and_digests() -> None:
    manifest = _check_strict_json(RESULTS_DIR / "SHA256_MANIFEST_110F.json")
    files_map = manifest.get("files", {})
    entries = manifest.get("entries", [])
    _require(len(files_map) >= 100, f"Expected >=100 sealed artifacts, got {len(files_map)}")
    _require(len(files_map) == len(entries), f"Dual-schema count mismatch: {len(files_map)} vs {len(entries)}")
    for rel, expected in files_map.items():
        full = ROOT / rel
        _require(full.exists(), f"Sealed file missing: {rel}")
        actual = _sha256_file(full)
        _require(actual == expected, f"SHA-256 mismatch on {rel}")


def test_unified_notebook_valid_json_and_ast_parseable() -> None:
    _require(NOTEBOOK_PATH.exists(), f"Notebook missing: {NOTEBOOK_PATH}")
    nb = _check_strict_json(NOTEBOOK_PATH)
    cells = nb.get("cells", [])
    _require(len(cells) >= 10, f"Notebook has too few cells: {len(cells)}")
    code_cells = [c for c in cells if c.get("cell_type") == "code"]
    _require(len(code_cells) >= 8, f"Notebook has too few code cells: {len(code_cells)}")
    for idx, cell in enumerate(code_cells):
        src = "".join(cell.get("source", []))
        # Strip IPython magics/shell lines before AST parse
        clean_lines = [ln for ln in src.splitlines() if not ln.lstrip().startswith(("!", "%"))]
        ast.parse("\n".join(clean_lines), filename=f"notebook_cell_{idx}.py")


def test_portability_zero_tmp_paths_and_schema_tag() -> None:
    import re
    repo_root = Path(__file__).resolve().parents[1]
    mf = json.loads((repo_root / "results" / "110F" / "SHA256_MANIFEST_110F.json").read_text(encoding="utf-8"))
    if mf.get("schema") != "ENTER-SHA256-MANIFEST/2.0":
        raise AssertionError(f"Expected ENTER-SHA256-MANIFEST/2.0, got {mf.get('schema')}")
    for pyf in (repo_root / "src" / "enter_conjectures" / "suite_110f").glob("*.py"):
        txt = pyf.read_text(encoding="utf-8")
        if re.search(r"(/tmp/|/content/drive|/working_dir/)", txt):
            raise AssertionError(f"Hardcoded path in {pyf.name}")
    nb = json.loads((repo_root / "notebooks" / "Programme_110F_33Studies.ipynb").read_text(encoding="utf-8"))
    for idx, cell in enumerate(nb.get("cells", [])):
        if re.search(r"(/tmp/|/content/drive|/working_dir/)", "".join(cell.get("source", []))):
            raise AssertionError(f"Hardcoded path in notebook cell {idx}")


def test_grader_v247_ingests_suite_110f_and_drift57() -> None:
    import enter_conjectures as ec
    import enter_conjectures_grader as ecg
    from enter_conjectures_grader.atlas_adjudicator import audit_legacy_drift
    from enter_conjectures_grader.extractors import _extract_110f

    repo_root = Path(__file__).resolve().parents[1]
    if ec.__version__ != "76.0.0":
        raise AssertionError(f"Expected ec version 62.0.0, got {ec.__version__}")
    if ecg.__version__ != "2.60.0":
        raise AssertionError(f"Expected grader version 2.47.0, got {ecg.__version__}")
    if "110F" not in ec.__suites__:
        raise AssertionError("110F missing from __suites__")
    recs = _extract_110f(repo_root)
    if len(recs) != 33:
        raise AssertionError(f"Expected 33 Suite 110F records, got {len(recs)}")
    drifts = {d.issue_id for d in audit_legacy_drift(repo_root)}
    if "DRIFT-57" not in drifts:
        raise AssertionError("DRIFT-57 missing from audit_legacy_drift")
