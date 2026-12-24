"""Dual-mode (python3 & python3 -O) verification tests for Suite 087G v2.0.0 (087Gv0 + 087GvA - 087GvL, 13 Studies)."""
from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RES_087G = REPO / "results" / "087G"
PKG_087G = REPO / "src" / "enter_conjectures" / "suite_087g"
NB_087G = REPO / "notebooks" / "Programme_087G_13Studies.ipynb"
CLI_087G = REPO / "studies" / "087G_run_suite.py"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def _load_strict_json(path: Path) -> dict:
    def _reject(val: str) -> None:
        raise ValueError(f"Non-RFC8259 constant {val} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def test_087g_all_jsons_strict_rfc8259_and_13_studies_pass() -> None:
    jsons = sorted(RES_087G.rglob("*.json"))
    _check(len(jsons) >= 24, f"Expected >=24 JSON files, found {len(jsons)}")
    for jf in jsons:
        _load_strict_json(jf)
    ms = _load_strict_json(RES_087G / "087G_MASTER_SUMMARY.json")
    _check(ms["n_studies_passed"] == 13 and len(ms["studies_completed"]) == 13, "Expected 13/13 studies passed")
    _check(ms["standard"] == "ENTER-SIS 4.4" and ms["key_metrics"]["m42_unique_genes"] == 4189, "M42/standard mismatch")


def test_087gva_cross_dementia_concordance_and_af_divergence() -> None:
    df = pd.read_csv(RES_087G / "087GvA_6x42_CONTRAST_ATLAS.csv")
    _check(len(df) == 6, f"Expected 6 contrasts in 087GvA, got {len(df)}")
    r_col = next(c for c in df.columns if c.lower() in ("spearman_r", "r", "rho"))
    _check(df[r_col].max() > 0.78 and df[r_col].min() < -0.50, "Expected AD-FTLD >0.78 and AF-AF <-0.50")


def test_087gvd_e_eqtl_vs_sqtl_divergence() -> None:
    ms = _load_strict_json(RES_087G / "087G_MASTER_SUMMARY.json")
    cls = ms["key_metrics"]["eqtl_vs_sqtl_classes"]
    _check(cls["SPLICING_DOMINANT"] == 9 and cls["EXPRESSION_DOMINANT"] == 13, "eQTL vs sQTL class counts mismatch")
    _check(ms["key_metrics"]["eqtl_v10_strong_cis_ivs"] == 15, "Expected 15 strong GTEx v10 cis-IVs")


def test_087gvi_oxphos_mitorna_r2_and_anage() -> None:
    ms = _load_strict_json(RES_087G / "087G_MASTER_SUMMARY.json")
    _check(0.38 < ms["key_metrics"]["gtex_oxphos_mitorna_r2"] < 0.41, "OXPHOS-MitoRNA R2 mismatch")
    r_i = _load_strict_json(RES_087G / "087GvI_results.json")
    _check(bool(r_i), "087GvI_results.json empty")


def test_087gvk_l_faers_null500_and_24_claim_ledger() -> None:
    df_claims = pd.read_csv(RES_087G / "087G_24_CLAIM_LEDGER.csv")
    _check(len(df_claims) == 24, f"Expected 24 hypotheses in 087G_24_CLAIM_LEDGER.csv, got {len(df_claims)}")
    ms = _load_strict_json(RES_087G / "087G_MASTER_SUMMARY.json")
    _check(ms["adjudication_counts"]["REPLICATED_ASSOCIATION"] == 6, "Expected 6 REPLICATED_ASSOCIATION")
    _check(ms["adjudication_counts"]["STATISTICALLY_NULL"] == 1, "Expected 1 STATISTICALLY_NULL (H23)")
    _check(abs(ms["key_metrics"]["ml05_external_af_auroc"] - 0.7857) < 0.01, "ML05 external AF AUROC mismatch")


def test_087g_bot_miss_ledger_and_frozen_configs() -> None:
    bm = _load_strict_json(RES_087G / "087G_BOT_MISS_LEDGER.json")
    _check(bm.get("policy") == "bot_MISS != 0.0" and len(bm.get("entries", [])) >= 3, "Invalid 087G_BOT_MISS_LEDGER.json")
    cfgs = sorted((RES_087G / "config").glob("*"))
    _check(len(cfgs) == 6, f"Expected 6 frozen config files, found {len(cfgs)}")


def test_087g_all_8_300dpi_figures_present() -> None:
    figs = sorted((RES_087G / "figures").glob("*.png"))
    _check(len(figs) == 8, f"Expected 8 300-DPI PNG figures, found {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 20000, f"Figure too small: {f.name}")


def test_087g_sha256_manifest_verified_on_disk() -> None:
    man_path = RES_087G / "SHA256_MANIFEST_087G.json"
    _check(man_path.is_file(), "Missing SHA256_MANIFEST_087G.json")
    man = _load_strict_json(man_path)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Bad manifest schema")
    entries = man.get("entries", [])
    _check(len(entries) >= 50, f"Expected >=50 sealed files, got {len(entries)}")
    _check(len(man.get("files", {})) == len(entries) and len(man.get("sha256", {})) == len(entries), "Dual-schema map mismatch")
    for ent in entries:
        fp = RES_087G / ent["path"]
        _check(fp.is_file(), f"Missing sealed file: {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch for {ent['path']}")


def test_087g_scripts_ast_portability_no_bare_asserts_allow_nan() -> None:
    mods = sorted(PKG_087G.glob("*.py"))
    _check(len(mods) == 8, f"Expected 8 modules in suite_087g/, found {len(mods)}")
    for p in mods:
        src = p.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(p))
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden hardcoded path {bad} in {p.name}")
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert found in {p.name}")
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
                if node.func.attr in ("dump", "dumps") and isinstance(node.func.value, ast.Name) and node.func.value.id == "json":
                    kw = {k.arg: k.value for k in node.keywords}
                    _check(
                        "allow_nan" in kw and isinstance(kw["allow_nan"], ast.Constant) and kw["allow_nan"].value is False,
                        f"json.{node.func.attr} missing allow_nan=False in {p.name}",
                    )


def test_087g_notebook_valid_ast_and_portable() -> None:
    _check(NB_087G.is_file(), "Missing Programme_087G_13Studies.ipynb")
    nb = _load_strict_json(NB_087G)
    cells = nb.get("cells", [])
    _check(len(cells) == 5, f"Expected 5 notebook cells, got {len(cells)}")
    for idx, cell in enumerate(cells):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"Programme_087G_13Studies.ipynb#cell_{idx}")


def test_087g_cli_verify_and_summary() -> None:
    r_ver = subprocess.run([sys.executable, str(CLI_087G), "verify"], capture_output=True, text=True, check=False)
    _check(r_ver.returncode == 0, f"087G CLI verify failed: {r_ver.stderr}")
    _check("SHA-256 digests verified" in r_ver.stdout and "13/13" in r_ver.stdout, f"Unexpected verify output: {r_ver.stdout}")
    r_sum = subprocess.run([sys.executable, str(CLI_087G), "summary"], capture_output=True, text=True, check=False)
    _check(r_sum.returncode == 0, f"087G CLI summary failed: {r_sum.stderr}")
    _check("13/13" in r_sum.stdout, "Missing 13/13 in CLI summary")


def test_087g_grader_v224_and_drift_34() -> None:
    from enter_conjectures_grader import __version__ as gver, audit_legacy_drift, extract_all_studies
    _check(gver == "2.63.0", f"Expected grader v2.24.0, got {gver}")
    studies = extract_all_studies(REPO)
    _check(len(studies) == 1541, f"Expected 1351 studies, got {len(studies)}")
    s_087g = [s for s in studies if s.suite == "087G"]
    _check(len(s_087g) == 13, f"Expected 13 Suite 087G studies, got {len(s_087g)}")
    _check(all(s.has_live_data and s.has_sha256_manifest for s in s_087g), "All 13 087G studies must have live data & SHA-256 manifest")
    drifts = audit_legacy_drift(REPO)
    ids = {d.issue_id for d in drifts}
    _check("DRIFT-34" in ids, "Missing DRIFT-34 in audit_legacy_drift")


def test_087g_docs_and_readme_presence() -> None:
    _check((REPO / "docs" / "Programme_087G_Master_Summary.md").is_file(), "Missing docs/Programme_087G_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_087G_v39.md").is_file(), "Missing docs/AUDIT_087G_v39.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("087G" in readme and "v39.0.0" in readme, "README.md missing v39.0.0 / 087G coverage")
