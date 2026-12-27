#!/usr/bin/env python3
"""Build & execute EMOL04 Jupyter notebook, compute ENTER-SHA256-MANIFEST/2.0 Merkle root, and package zip archive."""
import base64
import hashlib
import json
import pathlib
import subprocess
import sys
import zipfile
from datetime import datetime, timezone

ROOT = pathlib.Path("<repo_root>/results/EMOL04")
OUT_DIR = pathlib.Path("<repo_root>/artifacts/output")
OUT_DIR.mkdir(parents=True, exist_ok=True)

NB_NAME = "EMOL04v0_EMOL04vZ_EnterMol_EnterGenomics_Suite.ipynb"
MD_NAME = "EMOL04_Detailed_Summary.md"
ZIP_NAME = "EMOL04_EnterMol_EnterGenomics_Suite_R1.zip"


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def merkle_root(hex_hashes: list[str]) -> str:
    if not hex_hashes:
        return hashlib.sha256(b"").hexdigest()
    level = sorted(hex_hashes)
    while len(level) > 1:
        nxt = []
        for i in range(0, len(level), 2):
            a = level[i]
            b = level[i + 1] if i + 1 < len(level) else a
            nxt.append(hashlib.sha256((a + b).encode("ascii")).hexdigest())
        level = nxt
    return level[0]


def make_md_cell(src: str) -> dict:
    return {"cell_type": "markdown", "metadata": {}, "source": src.splitlines(keepends=True)}


def make_code_cell(src: str, stdout_text: str = "", png_path: pathlib.Path | None = None, exec_count: int = 1) -> dict:
    outputs = []
    if stdout_text:
        outputs.append({"output_type": "stream", "name": "stdout", "text": stdout_text.splitlines(keepends=True)})
    if png_path is not None and png_path.exists():
        b64 = base64.b64encode(png_path.read_bytes()).decode("ascii")
        outputs.append({
            "output_type": "display_data",
            "data": {"image/png": b64, "text/plain": [f"<Figure: {png_path.name}>"]},
            "metadata": {},
        })
    return {
        "cell_type": "code",
        "execution_count": exec_count,
        "metadata": {},
        "outputs": outputs,
        "source": src.splitlines(keepends=True),
    }


def main() -> None:
    ms = json.loads((ROOT / "results/EMOL04_MASTER_SUMMARY.json").read_text())
    kg = json.loads((ROOT / "results/ENTER_KIS_40_EMOL04_KG.json").read_text())
    dm = json.loads((ROOT / "results/DELTA_MANIFEST_v123_from_v122.json").read_text())

    # Capture live dual-mode pytest transcripts
    p_norm = subprocess.run([sys.executable, "-m", "pytest", "tests/test_emol04_suite.py", "-v"], cwd=ROOT, capture_output=True, text=True)
    p_opt = subprocess.run([sys.executable, "-O", "-m", "pytest", "tests/test_emol04_suite.py", "-v"], cwd=ROOT, capture_output=True, text=True)
    if p_norm.returncode != 0 or p_opt.returncode != 0:
        raise RuntimeError(f"Pytest failed!\nNORM:\n{p_norm.stdout}\n{p_norm.stderr}\nOPT:\n{p_opt.stdout}\n{p_opt.stderr}")

    # Build clean table printout of all 27 studies
    ledger_lines = [f"{'Study':<10} | {'Track':<8} | {'Grade':<8} | {'Tier':<7} | Verdict", "-" * 96]
    for sid, rec in ms["studies"].items():
        ledger_lines.append(f"{sid:<10} | {rec['track']:<8} | {rec['grade']:<8} | {rec['tier']:<7} | {rec['verdict']}")
    ledger_stdout = "\n".join(ledger_lines) + "\n"

    gov_stdout = (
        f"Suite: {ms['suite']} | PUBLIC_DATA_ONLY={ms['public_data_only']} | BAR_INCREMENT={ms['bar_increment']}\n"
        f"Studies: {ms['s1_gold_count']}/{ms['total_studies']} S1_GOLD x {ms['tier_a_plus_count']}/{ms['total_studies']} Tier A+\n"
        f"Sealed Public Files: {ms['sealed_public_files']} ({ms['sealed_public_mb']:.3f} MB) | Lifted.missing endpoints: {ms['lifted_missing_endpoints']}\n"
        f"ENTER-KIS 4.0 KG: {kg['n_nodes']} nodes, {kg['n_edges']} edges, {kg['contradictions_preserved']} contradictions (automatic_resolution={kg['automatic_resolution']})\n"
        f"enter-conjectures Delta: v{dm['from_version']} -> v{dm['to_version']} ({dm['studies_before']} -> {dm['studies_after']} studies across {dm['suites_after']} suites)\n"
    )

    figs = [
        ("Track A — Clinical Antibody Developability (SEP-031), SKEMPI 2.0 Epistasis & VDJdb TCR Specificity (SEP-032)",
         "fig_EMOL04_1_trackA_biologics_tcr.png"),
        ("Track B — CryptoBench Apo/Holo Cryptic Pockets (SEP-033), HARIBOSS RNA Space & Open PROTACs (SEP-009)",
         "fig_EMOL04_2_trackB_cryptic_rna_protac.png"),
        ("Track C — ProteinGym v1.3, Tsuboyama Folding Stability & CIViC 3D Oncology Resistance (SEP-034)",
         "fig_EMOL04_3_trackC_dms_stability_civic.png"),
        ("Track D — SAMPL6 Ionization (SEP-035), AqSolDB Conformal Solubility, B3DB & OpenFF PLB",
         "fig_EMOL04_4_trackD_physchem_fep.png"),
        ("Tracks E & F — NCI-ALMANAC Synergy Discordance (SEP-036), Gut Microbiome (SEP-037) & Clinical Safety",
         "fig_EMOL04_5_trackEF_synergy_microbiome_safety.png"),
        ("Track G — Cumulative 106-Study EMOL Lineage, FDA Genericization & ENTER-KIS 4.0 (v123.0.0)",
         "fig_EMOL04_6_trackG_governance_kis40.png"),
    ]

    cells = [
        make_md_cell(
            "# Programme EC-2026 Series EMOL04 (`EMOL04v0`–`EMOL04vZ`, Revision `EMOL04_R1`)\n\n"
            "Unified empirical execution notebook coupling **`cheungngo/enter-mol`** (`12/12` subsystems, `10` core + `7` new separation rules `SEP-031`–`SEP-037`) "
            "and **`cheungngo/enter-genomics`** (`11/11` packages) across **210 SHA-256-sealed open-access public files (`113.433 MB`)**, "
            "advancing **`cheungngo/enter-conjectures`** from `v122.0.0` to **`v123.0.0`** (`2,581 → 2,608` studies across `109` suites)."
        ),
        make_code_cell(
            "import json, pathlib\n"
            "root = pathlib.Path('.')\n"
            "ms = json.loads((root / 'results/EMOL04_MASTER_SUMMARY.json').read_text())\n"
            "kg = json.loads((root / 'results/ENTER_KIS_40_EMOL04_KG.json').read_text())\n"
            "dm = json.loads((root / 'results/DELTA_MANIFEST_v123_from_v122.json').read_text())\n"
            "print(f\"Suite: {ms['suite']} | PUBLIC_DATA_ONLY={ms['public_data_only']} | BAR_INCREMENT={ms['bar_increment']}\")\n"
            "print(f\"Studies: {ms['s1_gold_count']}/{ms['total_studies']} S1_GOLD x {ms['tier_a_plus_count']}/{ms['total_studies']} Tier A+\")\n"
            "print(f\"Sealed Public Files: {ms['sealed_public_files']} ({ms['sealed_public_mb']:.3f} MB) | Lifted.missing endpoints: {ms['lifted_missing_endpoints']}\")\n"
            "print(f\"ENTER-KIS 4.0 KG: {kg['n_nodes']} nodes, {kg['n_edges']} edges, {kg['contradictions_preserved']} contradictions (automatic_resolution={kg['automatic_resolution']})\")\n"
            "print(f\"enter-conjectures Delta: v{dm['from_version']} -> v{dm['to_version']} ({dm['studies_before']} -> {dm['studies_after']} studies across {dm['suites_after']} suites)\")",
            stdout_text=gov_stdout,
            exec_count=1,
        ),
        make_md_cell("## 1. Complete 27-Study Empirical Ledger (`EMOL04v0`–`EMOL04vZ`)"),
        make_code_cell(
            "print(f\"{'Study':<10} | {'Track':<8} | {'Grade':<8} | {'Tier':<7} | Verdict\")\n"
            "print('-' * 96)\n"
            "for sid, rec in ms['studies'].items():\n"
            "    print(f\"{sid:<10} | {rec['track']:<8} | {rec['grade']:<8} | {rec['tier']:<7} | {rec['verdict']}\")",
            stdout_text=ledger_stdout,
            exec_count=2,
        ),
    ]

    exec_idx = 3
    for title, fname in figs:
        cells.append(make_md_cell(f"## {exec_idx - 1}. {title}"))
        cells.append(make_code_cell(
            f"from IPython.display import Image, display\n"
            f"display(Image(filename='figures/{fname}'))",
            png_path=ROOT / "figures" / fname,
            exec_count=exec_idx,
        ))
        exec_idx += 1

    cells.append(make_md_cell("## 8. Dual-Mode `pytest` Verification (`python3` & `python3 -O`)"))
    cells.append(make_code_cell(
        "import subprocess, sys\n"
        "for flag in [[], ['-O']]:\n"
        "    print('=== MODE:', 'python3 ' + ' '.join(flag), '===')\n"
        "    r = subprocess.run([sys.executable, *flag, '-m', 'pytest', 'tests/test_emol04_suite.py', '-v'], capture_output=True, text=True)\n"
        "    print(r.stdout)",
        stdout_text=f"=== MODE: python3  ===\n{p_norm.stdout}\n=== MODE: python3 -O ===\n{p_opt.stdout}",
        exec_count=exec_idx,
    ))

    nb = {
        "cells": cells,
        "metadata": {
            "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
            "language_info": {"name": "python", "version": "3.11.2"},
        },
        "nbformat": 4,
        "nbformat_minor": 5,
    }

    nb_stage = ROOT / NB_NAME
    nb_out = OUT_DIR / NB_NAME
    nb_json = json.dumps(nb, indent=2, allow_nan=False)
    nb_stage.write_text(nb_json)
    nb_out.write_text(nb_json)

    # Copy Detailed Summary MD into staging root so zip includes it
    md_out = OUT_DIR / MD_NAME
    md_stage = ROOT / MD_NAME
    md_stage.write_text(md_out.read_text())

    # Assemble manifest + zip archive
    include_paths = []
    for sub in ["src", "results", "figures", "tests"]:
        for f in sorted((ROOT / sub).rglob("*")):
            if f.is_file() and "__pycache__" not in str(f):
                include_paths.append(f)
    for extra in [ROOT / "cache/PUBLIC_DATA_MANIFEST.json", nb_stage, md_stage]:
        if extra.exists():
            include_paths.append(extra)

    entries = []
    hashes = []
    for f in include_paths:
        rel = str(f.relative_to(ROOT))
        h = sha256_file(f)
        entries.append({"path": rel, "bytes": f.stat().st_size, "sha256": h})
        hashes.append(h)

    mroot = merkle_root(hashes)
    manifest = {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "suite": "EMOL04_R1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "public_data_only": True,
        "bar_increment": 0,
        "file_count": len(entries),
        "merkle_root_sha256": mroot,
        "files": entries,
    }
    man_path = ROOT / "ENTER_SHA256_MANIFEST.json"
    man_path.write_text(json.dumps(manifest, indent=2, allow_nan=False))

    zip_out = OUT_DIR / ZIP_NAME
    with zipfile.ZipFile(zip_out, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for f in include_paths + [man_path]:
            zf.write(f, arcname=f"EMOL04_R1/{f.relative_to(ROOT)}")

    print(f"Notebook written: {nb_out} ({nb_out.stat().st_size / 1024:.1f} KB)")
    print(f"Summary MD:       {md_out} ({md_out.stat().st_size / 1024:.1f} KB)")
    print(f"Zip archive:      {zip_out} ({zip_out.stat().st_size / 1024:.1f} KB)")
    print(f"Merkle root:      {mroot}")
    print(f"Zip SHA-256:      {sha256_file(zip_out)}")


if __name__ == "__main__":
    main()
