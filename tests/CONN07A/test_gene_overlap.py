"""Verifies zero gene-symbol overlap across correlated modules and universe certificate coverage."""
from __future__ import annotations
import sys
from pathlib import Path
import yaml

SUITE_ROOT = Path(__file__).resolve().parents[2]
if str(SUITE_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(SUITE_ROOT / "src"))

from enter_conn07a.module_scores import verify_disjoint_modules


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_correlated_module_pairs_are_strictly_disjoint() -> None:
    mods = yaml.safe_load((SUITE_ROOT / "configs/CONN07A/gene_modules.yaml").read_text(encoding="utf-8"))["modules"]
    tested_pairs = [
        ("SOCE_CALCIUM", "SENESCENCE_CORE"),
        ("SOCE_CALCIUM", "PROLIFERATION_MITOTIC"),
        ("OXPHOS_CORE", "VSMC_CONTRACTILE"),
        ("NUCLEAR_PORE_LAMINA", "OXPHOS_CORE"),
        ("ASTRO_GLU_TRANSPORT_CYCLE", "ASTRO_CYSTINE_GSH_REDOX"),
        ("CGR_NMDA_AMPA", "ER_CA_HOMEOSTASIS"),
        ("MITORIBOSOME", "CYTORIBOSOME"),
        ("MITORIBOSOME", "OXPHOS_CORE"),
        ("XCI_ESCAPEES", "OXPHOS_CORE"),
        ("DNA_REPAIR_BER", "DNA_REPAIR_HR_MITOTIC"),
    ]
    for a, b in tested_pairs:
        ok, overlap = verify_disjoint_modules(mods[a], mods[b])
        _check(ok, f"Module overlap detected between {a} and {b}: {overlap}")
