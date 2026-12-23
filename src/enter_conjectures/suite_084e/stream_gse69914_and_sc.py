#!/usr/bin/env python3
"""
Zero-temp-file curl|zcat streaming for D04_GSE69914 (450K) and D10_GSE161529 (Pal 2021 scRNA).
"""
from __future__ import annotations

import json
import subprocess
from pathlib import Path
from typing import Dict, List, Set

import numpy as np
import pandas as pd

from enter_conjectures.suite_084e.core_084e import DATA_DIR, REF_DIR, USER_AGENT
from stream_450k_and_sc import stream_gse161529_curl


def stream_gse69914_pipe(keep_cpgs: Set[str]) -> bool:
    out_npz = DATA_DIR / "D04_GSE69914_450k.npz"
    out_pheno = DATA_DIR / "D04_GSE69914_pheno.csv"
    if out_npz.exists() and out_pheno.exists():
        print("[SKIP] D04_GSE69914 already present")
        return True
    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE69nnn/GSE69914/matrix/GSE69914_series_matrix.txt.gz"
    p_curl = subprocess.Popen(
        ["curl", "-fsSL", "--retry", "4", "-A", USER_AGENT, url],
        stdout=subprocess.PIPE,
    )
    p_zcat = subprocess.Popen(["gzip", "-dc"], stdin=p_curl.stdout, stdout=subprocess.PIPE)
    p_curl.stdout.close()

    sample_rows: Dict[str, List[str]] = {}
    char_idx = 0
    in_tbl = False
    cols: List[str] = []
    cpg_ids: List[str] = []
    rows_val: List[np.ndarray] = []

    for raw in p_zcat.stdout:
        line = raw.decode("utf-8", errors="replace").rstrip("\r\n")
        if not in_tbl:
            if line.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!Sample_"):
                parts = line.split("\t")
                k = parts[0].replace("!Sample_", "")
                vals = [x.strip('"') for x in parts[1:]]
                if k == "characteristics_ch1":
                    char_idx += 1
                    k = f"char_{char_idx}"
                elif k in sample_rows:
                    k = f"{k}_{len(sample_rows)}"
                sample_rows[k] = vals
        else:
            if line.startswith("!series_matrix_table_end"):
                break
            if not cols:
                cols = [c.strip('"') for c in line.split("\t")[1:]]
                continue
            tab_i = line.find("\t")
            if tab_i < 0:
                continue
            cg = line[:tab_i].strip('"')
            if cg in keep_cpgs:
                toks = line[tab_i + 1:].split("\t")
                arr = np.array(
                    [float(x) if x not in ("", "NA", "null", "NaN") else np.nan for x in toks],
                    dtype=np.float32,
                )
                if len(arr) == len(cols):
                    cpg_ids.append(cg)
                    rows_val.append(arr)

    p_zcat.wait()
    p_curl.wait()
    gsm = sample_rows.get("geo_accession", cols)
    ph = pd.DataFrame(index=gsm)
    for k, v in sample_rows.items():
        if len(v) == len(gsm):
            ph[k] = v
    ph.to_csv(out_pheno)
    X = np.vstack(rows_val) if rows_val else np.empty((0, len(cols)), dtype=np.float32)
    np.savez_compressed(out_npz, X=X, cpgs=np.array(cpg_ids), samples=np.array(cols))
    print(f"[OK] D04_GSE69914 streamed: {X.shape} ({out_npz.stat().st_size/1e6:.2f} MB)")
    return True


def main() -> None:
    for tmp in DATA_DIR.glob("*_tmp*"):
        tmp.unlink(missing_ok=True)
    d = json.loads((REF_DIR / "gpl13534_enter_cpgs.json").read_text())
    stream_gse69914_pipe(set(d["keep_cpgs"]))
    stream_gse161529_curl()


if __name__ == "__main__":
    main()
