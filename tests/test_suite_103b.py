"""Dual-mode (python3 & python3 -O) zero-bare-assert tests for Programme EC-2026 Suite 103B (v5.0.0)."""

from __future__ import annotations

import ast
import csv
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

from enter_conjectures.suite_103b.core_103b import (
    GOVERNANCE_103B,
    resolve_true_patient_donor_col_v32,
)
from enter_conjectures.suite_103b.study_103BvH_upgraded import get_103bvh_spec
from enter_conjectures_grader import ExecutionStatus, FindingTier, RigorTier, __version__ as GRADER_VERSION
from enter_conjectures_grader.atlas_adjudicator import audit_legacy_drift
from enter_conjectures_grader.extractors import extract_all_studies
from enter_conjectures_grader.rubric import grade_finding, grade_study

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "103B"
CFG_PATH = REPO_ROOT / "configs" / "103B" / "103B_suite_registry_v5.json"
PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_103b"
NB_PATH = REPO_ROOT / "notebooks" / "Programme_103B_7Studies.ipynb"
CLI_PATH = REPO_ROOT / "studies" / "103B_run_suite.py"
EXPECTED_STUDY_IDS = ["103BvA", "103BvD", "103BvE", "103BvF", "103BvG", "103BvH", "103BvI"]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def test_103b_registry_and_governance_contract() -> None:
    _check(CFG_PATH.is_file(), f"Missing {CFG_PATH}")
    cfg = json.loads(CFG_PATH.read_text(encoding="utf-8"))
    _check(cfg.get("n_studies") == 7, f"Expected 7 studies, got {cfg.get('n_studies')}")
    ids = [s["study_id"] for s in cfg.get("studies", [])]
    _check(ids == EXPECTED_STUDY_IDS, f"Unexpected study IDs: {ids}")
    _check(GOVERNANCE_103B["PUBLIC_DATA_ONLY"] is True, "PUBLIC_DATA_ONLY must be True")
    _check(GOVERNANCE_103B["SYNTHETIC_BIOLOGICAL_OBSERVATIONS"] is False, "No synthetic data allowed")
    _check(GOVERNANCE_103B["MISSING_AS_ZERO"] is False, "MISSING_AS_ZERO must be False")
    _check(GOVERNANCE_103B["HARDCODED_API_KEYS_REMOVED"] is True, "Hardcoded API keys must be removed")
    spec_h = get_103bvh_spec()
    _check(spec_h["study_id"] == "103BvH", "103BvH spec mismatch")


def test_103b_master_summary_and_all_7_study_summaries() -> None:
    master_path = RES_DIR / "103B_MASTER_SUMMARY.json"
    _check(master_path.is_file(), "Missing 103B_MASTER_SUMMARY.json")
    master = json.loads(master_path.read_text(encoding="utf-8"))
    _check(len(master.get("studies", [])) == 7, f"Expected 7 studies in master summary, got {len(master.get('studies', []))}")
    _check(master.get("suite") == "103B", f"Expected suite 103B in master summary, got {master.get('suite')}")
    for sid in EXPECTED_STUDY_IDS:
        sp = RES_DIR / sid / f"{sid}_summary.json"
        _check(sp.is_file(), f"Missing summary for {sid}")
        data = json.loads(sp.read_text(encoding="utf-8"))
        _check(data.get("study_id") == sid, f"study_id mismatch in {sp}")
        _check(
            data.get("status") == "PREFLIGHT_READY_FOR_COLAB_EXECUTION",
            f"Unexpected status for {sid}: {data.get('status')}",
        )
        _check(len(data.get("bot_miss_codes", [])) >= 1, f"Missing bot_miss_codes for {sid}")


def test_103b_bot_miss_ledger_integrity() -> None:
    ledger = RES_DIR / "103B_BOT_MISS_LEDGER.csv"
    _check(ledger.is_file(), "Missing 103B_BOT_MISS_LEDGER.csv")
    with ledger.open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    _check(len(rows) == 10, f"Expected 10 bot_MISS rows, got {len(rows)}")
    studies_covered = {r["study_id"] for r in rows}
    _check(studies_covered == set(EXPECTED_STUDY_IDS), f"bot_MISS ledger missing studies: {set(EXPECTED_STUDY_IDS) - studies_covered}")
    for r in rows:
        _check(r["bot_miss_code"].startswith("bot_MISS["), f"Malformed bot_MISS code: {r['bot_miss_code']}")


def test_103b_sha256_manifest_dual_schema_and_real_digests() -> None:
    mpath = RES_DIR / "SHA256_MANIFEST_103B.json"
    _check(mpath.is_file(), "Missing SHA256_MANIFEST_103B.json")
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    _check(manifest.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Unexpected schema: {manifest.get('schema')}")
    files_map = manifest.get("files", {})
    sha_map = manifest.get("sha256", {})
    entries = manifest.get("entries", [])
    _check(files_map == sha_map, "files and sha256 maps must match")
    _check(len(entries) == len(files_map) == 9, f"Expected 9 sealed files, got {len(entries)}")
    for rel, expected in files_map.items():
        fp = RES_DIR / rel
        _check(fp.is_file(), f"Missing sealed file: {rel}")
        actual = _sha256(fp)
        _check(actual == expected, f"SHA-256 mismatch for {rel}: {actual} != {expected}")


def test_103b_resolve_true_patient_donor_col_v32_excludes_enrichment() -> None:
    df = pd.DataFrame(
        {
            "Enrichment": ["CD45+", "CD45-", "Live", "Myeloid", "CD45+", "CD45-", "Live", "Myeloid"],
            "FACS": ["g1", "g2", "g3", "g4", "g1", "g2", "g3", "g4"],
            "donor_id": ["P01", "P02", "P03", "P04", "P01", "P02", "P03", "P04"],
            "condition_std": [
                "AD_Lesional", "AD_Lesional", "AD_Lesional", "AD_Lesional",
                "AD_NonLesional", "AD_NonLesional", "AD_NonLesional", "AD_NonLesional",
            ],
        }
    )
    col, uniq = resolve_true_patient_donor_col_v32(df)
    _check(col == "donor_id", f"Expected donor_id, got {col}")
    _check(col.lower() != "enrichment", "Enrichment FACS column must never be selected as donor column")
    _check(uniq == ["P01", "P02", "P03", "P04"], f"Unexpected paired donors: {uniq}")


def test_103b_scripts_ast_portability_allow_nan_and_no_hardcoded_api_keys() -> None:
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) == 10, f"Expected 10 modules in suite_103b/, got {len(py_files)}")
    for pyf in py_files:
        txt = pyf.read_text(encoding="utf-8")
        ast.parse(txt, filename=str(pyf))
        _check("/content/drive" not in txt, f"Hardcoded /content/drive found in {pyf.name}")
        _check("/working_dir/" not in txt, f"Hardcoded /working_dir/ found in {pyf.name}")
        for m in re.finditer(r"json\.dump\([^)]+\)", txt):
            _check("allow_nan" in m.group(0), f"Missing allow_nan=False in {pyf.name}: {m.group(0)}")
        # Check no hardcoded 40-char OpenFDA API key literal
        _check(
            not re.search(r"OPENFDA_API_KEY\s*=\s*['\"][A-Za-z0-9]{20,}['\"]", txt),
            f"Hardcoded OpenFDA API key found in {pyf.name}",
        )


def test_103b_notebook_valid_json_ast_and_zero_bare_asserts() -> None:
    _check(NB_PATH.is_file(), f"Missing {NB_PATH}")
    nb = json.loads(NB_PATH.read_text(encoding="utf-8"))
    cells = nb.get("cells", [])
    _check(len(cells) == 22, f"Expected 22 notebook cells, got {len(cells)}")
    code_count = 0
    for idx, cell in enumerate(cells):
        src = "".join(cell["source"]) if isinstance(cell["source"], list) else cell["source"]
        _check("/content/drive" not in src, f"Hardcoded /content/drive in cell {idx}")
        if cell.get("cell_type") == "code":
            code_count += 1
            _check(not re.search(r"(?m)^\s*assert", src), f"Bare assert in notebook cell {idx}")
            lines = [ln for ln in src.splitlines() if not ln.lstrip().startswith(("!", "%"))]
            ast.parse("\n".join(lines), filename=f"cell_{idx}")
    _check(code_count == 13, f"Expected 13 code cells, got {code_count}")


def test_103b_cli_verify_and_summary_subprocess() -> None:
    for subcmd in ("verify", "summary", "preflight"):
        proc = subprocess.run(
            [sys.executable, str(CLI_PATH), subcmd],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
        )
        _check(proc.returncode == 0, f"CLI {subcmd} failed: {proc.stderr}")
        payload = json.loads(proc.stdout)
        _check(payload.get("suite") == "103B", f"Unexpected CLI {subcmd} payload: {payload}")
        if subcmd == "verify":
            _check(payload.get("status") == "PASS", f"CLI verify did not PASS: {payload}")
            _check(payload.get("verified_files") == 9, f"Expected 9 verified files, got {payload.get('verified_files')}")


def test_103b_grader_v218_honest_staged_colab_and_drift28() -> None:
    _check(GRADER_VERSION == "2.61.0", f"Expected grader 2.18.0, got {GRADER_VERSION}")
    all_studies = extract_all_studies(REPO_ROOT)
    _check(len(all_studies) == 1488, f"Expected 659 total studies, got {len(all_studies)}")
    s103b = [s for s in all_studies if s.suite == "103B"]
    _check(len(s103b) == 7, f"Expected 7 Suite 103B studies, got {len(s103b)}")
    for s in s103b:
        sg = grade_study(s)
        fg = grade_finding(s, sg)
        _check(sg.execution_status == ExecutionStatus.STAGED_COLAB, f"{s.study_id} must be STAGED_COLAB")
        _check(sg.rigor_tier == RigorTier.S5_STAGED_ONLY, f"{s.study_id} rigor must be S5_STAGED_ONLY")
        _check(fg.finding_tier == FindingTier.M, f"{s.study_id} finding tier must be M (zero grade inflation)")

    drifts = audit_legacy_drift(REPO_ROOT)
    drift_ids = {d.issue_id for d in drifts}
    _check("DRIFT-28" in drift_ids, "DRIFT-28 missing from legacy drift audit")


def test_103b_docs_present_and_nonempty() -> None:
    for rel in ("docs/Programme_103B_Master_Summary.md", "docs/AUDIT_103B_v33.md"):
        p = REPO_ROOT / rel
        _check(p.is_file() and p.stat().st_size > 500, f"Missing or empty doc: {rel}")
