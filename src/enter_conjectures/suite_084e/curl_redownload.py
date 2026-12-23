#!/usr/bin/env python3
"""
Reliable curl-based downloader with gzip -t integrity verification for all GEO & GPL files.
"""
from __future__ import annotations

import concurrent.futures
import gzip
import subprocess
from pathlib import Path
from typing import Tuple

from enter_conjectures.suite_084e.core_084e import DATA_DIR, USER_AGENT

JOBS = [
    ("D01_GSE43973-GPL4133_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43973/matrix/GSE43973-GPL4133_series_matrix.txt.gz"),
    ("D02_GSE102088.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102088/matrix/GSE102088_series_matrix.txt.gz"),
    ("D03_GSE37485.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE37nnn/GSE37485/matrix/GSE37485_series_matrix.txt.gz"),
    ("D06_GSE9574.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE9nnn/GSE9574/matrix/GSE9574_series_matrix.txt.gz"),
    ("D07_GSE72644.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE72nnn/GSE72644/matrix/GSE72644_series_matrix.txt.gz"),
    ("D12_GSE20181.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE20nnn/GSE20181/matrix/GSE20181_series_matrix.txt.gz"),
    ("D13_GSE59515.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE59nnn/GSE59515/matrix/GSE59515_series_matrix.txt.gz"),
    ("D14_GSE20194.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE20nnn/GSE20194/matrix/GSE20194_series_matrix.txt.gz"),
    ("D16_GSE125989.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125989/matrix/GSE125989_series_matrix.txt.gz"),
    ("D17_GSE209998.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE209nnn/GSE209998/matrix/GSE209998_series_matrix.txt.gz"),
    ("D17_GSE209998_UQN.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE209nnn/GSE209998/suppl/GSE209998_AUR_129_UQN.txt.gz"),
    ("D18_GSE52604.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE52nnn/GSE52604/matrix/GSE52604_series_matrix.txt.gz"),
    ("D19_GSE43837.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43837/matrix/GSE43837_series_matrix.txt.gz"),
    ("D22_GSE113957_counts.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113957/suppl/GSE113957_fpkm.txt.gz"),
    ("D24_GSE25066.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE25nnn/GSE25066/matrix/GSE25066_series_matrix.txt.gz"),
    ("D25_GSE194040_expr.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194040/suppl/GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz"),
    ("D25_GSE194040_GPL20078.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194040/matrix/GSE194040-GPL20078_series_matrix.txt.gz"),
    ("D25_GSE194040_GPL30493.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194040/matrix/GSE194040-GPL30493_series_matrix.txt.gz"),
    ("D27_GSE93204.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE93nnn/GSE93204/matrix/GSE93204_series_matrix.txt.gz"),
    ("D37_GSE53987.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53987/matrix/GSE53987_series_matrix.txt.gz"),
    ("D38_GSE80655_expr.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE80nnn/GSE80655/suppl/GSE80655_GeneExpressionData_Updated_3-26-2018.txt.gz"),
    ("GPL96.annot.gz", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL96/annot/GPL96.annot.gz"),
    ("GPL570.annot.gz", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz"),
    ("GPL571.annot.gz", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL571/annot/GPL571.annot.gz"),
    ("GPL6244.annot.gz", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz"),
    ("GPL10558.annot.gz", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz"),
    ("GPL6480.annot.gz", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6480/annot/GPL6480.annot.gz"),
    ("GPL1352.annot.gz", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL1nnn/GPL1352/annot/GPL1352.annot.gz"),
    ("GPL4133.annot.gz", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL4nnn/GPL4133/annot/GPL4133.annot.gz"),
]


def is_valid_gz(p: Path) -> bool:
    if not p.exists() or p.stat().st_size < 100:
        return False
    r = subprocess.run(["gzip", "-t", str(p)], capture_output=True)
    return r.returncode == 0


def fetch_one(item: Tuple[str, str]) -> Tuple[str, bool]:
    fname, url = item
    dest = DATA_DIR / fname
    if is_valid_gz(dest):
        return (fname, True)
    dest.unlink(missing_ok=True)
    for _ in range(3):
        res = subprocess.run(
            ["curl", "-fsSL", "--retry", "3", "--retry-delay", "1", "-A", USER_AGENT, "-o", str(dest), url],
            capture_output=True,
        )
        if res.returncode == 0 and is_valid_gz(dest):
            return (fname, True)
        dest.unlink(missing_ok=True)
    return (fname, False)


def main() -> None:
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        res = list(ex.map(fetch_one, JOBS))
    ok = sum(1 for _, v in res if v)
    print(f"=== CURL VERIFIED GZ: {ok}/{len(res)} ===")
    for k, v in res:
        if not v:
            print(f"  [MISS] {k}")


if __name__ == "__main__":
    main()
