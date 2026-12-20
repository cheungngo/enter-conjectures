"""Programme 083H — Strict ENTER-SIS 4.3 Verification Suite (pytest, python3 & python3 -O safe)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest

RES_DIR = Path(__file__).resolve().parents[1] / "results" / "083H"
STUDY_IDS = [f"083Hv{chr(ord('A') + i)}" for i in range(24)]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def test_all_24_study_summaries_exist():
    for sid in STUDY_IDS:
        p = RES_DIR / sid / f"{sid}_summary.json"
        _check(p.exists(), f"Missing study summary: {p}")


def test_strict_rfc8259_json_no_nan_inf():
    for jf in sorted(RES_DIR.rglob("*.json")):
        raw = jf.read_text(encoding="utf-8")
        obj = json.loads(raw)
        json.dumps(obj, allow_nan=False)
        _check(isinstance(obj, dict), f"Expected JSON object in {jf.name}")


def test_all_csvs_parseable_and_typed():
    csvs = sorted(RES_DIR.rglob("*.csv"))
    _check(len(csvs) >= 20, f"Expected >=20 CSVs in results/083H, found {len(csvs)}")
    for cp in csvs:
        df = pd.read_csv(cp)
        _check(len(df.columns) >= 2, f"Malformed CSV {cp.name}")


def test_governance_invariants_and_32_ledgers():
    master = json.loads((RES_DIR / "MASTER_SUMMARY_083H.json").read_text(encoding="utf-8"))
    gov = master["programme"]
    _check(gov["PROGRAMME_ID"] == "083H", "PROGRAMME_ID mismatch")
    _check(gov["PUBLIC_DATA_ONLY"] is True, "PUBLIC_DATA_ONLY must be True")
    _check(gov["SYNTHETIC_BIOLOGICAL_OBSERVATIONS"] is False, "SYNTHETIC_BIOLOGICAL_OBSERVATIONS must be False")
    _check(gov["MISSING_AS_ZERO"] is False, "MISSING_AS_ZERO must be False")
    _check(gov["BAR_INCREMENT"] == 0, "BAR_INCREMENT must be 0")
    _check(len(master["studies"]) == 24, f"Expected 24 studies, found {len(master['studies'])}")
    _check(len(master["ledgers_32"]) == 32, f"Expected 32 ledgers, found {len(master['ledgers_32'])}")
    _check(all(str(v).startswith("PASS") for v in master["ledgers_32"].values()), "Non-PASS ledger in 32-ledger audit")


def test_17_conjectures_and_bot_miss_registry():
    conj = pd.read_csv(RES_DIR / "CONJECTURE_ADJUDICATION_H01_H17.csv")
    _check(len(conj) == 17, f"Expected 17 conjectures, found {len(conj)}")
    bm = pd.read_csv(RES_DIR / "BOT_MISS_REGISTRY.csv")
    _check(len(bm) >= 5, f"Expected >=5 bot_MISS entries, found {len(bm)}")
    _check(all(str(t).startswith("bot_MISS[") for t in bm["bot_miss_token"]), "Malformed bot_MISS token")


def test_six_300dpi_figures_exist():
    figs = list((RES_DIR / "figures").glob("*.png"))
    _check(len(figs) == 6, f"Expected 6 figures, found {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 20_000, f"Figure too small: {f.name}")


def test_sha256_manifest_integrity():
    man = json.loads((RES_DIR / "SHA256_MANIFEST_083H.json").read_text(encoding="utf-8"))
    _check(man["n_files"] >= 45, f"Manifest has too few entries: {man['n_files']}")
    for rel, info in man["files"].items():
        fp = RES_DIR / rel
        _check(fp.exists(), f"Manifest file missing: {rel}")
        h = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(h == info["sha256"], f"SHA256 mismatch for {rel}")
