#!/usr/bin/env python3
"""
Robust curl-streamed acquisition of GPL13534 450K annotation,
GSE108213 & GSE69914 450K methylation cohorts, and GSE161529 single-cell atlas.
"""
from __future__ import annotations

import csv
import gzip
import io
import json
import re
import subprocess
import tarfile
from pathlib import Path
from typing import Dict, List, Set, Tuple

import numpy as np
import pandas as pd
from scipy import io as sio

from enter_conjectures.suite_084e.core_084e import (
    ALL_ENTER_GENES,
    BRAIN_TISSUE_MARKERS,
    DATA_DIR,
    ER_STRESS_GENES,
    GLUT_MITO_8,
    NEUROIMMUNE_6,
    PAM50_GENES,
    PROLIF_GENES,
    REF_DIR,
    USER_AGENT,
)


def curl_download(url: str, dest: Path) -> bool:
    if dest.exists() and dest.stat().st_size > 500:
        return True
    dest.parent.mkdir(parents=True, exist_ok=True)
    cmd = ["curl", "-fsSL", "--retry", "4", "--retry-delay", "2", "-A", USER_AGENT, "-o", str(dest), url]
    res = subprocess.run(cmd, capture_output=True)
    return res.returncode == 0 and dest.exists() and dest.stat().st_size > 200


def build_enter_cpg_list_curl() -> Tuple[Dict[str, str], Set[str]]:
    cache_p = REF_DIR / "gpl13534_enter_cpgs.json"
    if cache_p.exists():
        d = json.loads(cache_p.read_text())
        return d["cpg_to_gene"], set(d["keep_cpgs"])
    enter_set = set(ALL_ENTER_GENES)
    cpg_to_gene: Dict[str, str] = {}
    ctrl_cpgs: List[str] = []
    tmp_gz = DATA_DIR / "gpl13534_tmp.csv.gz"
    url = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL13nnn/GPL13534/suppl/GPL13534_HumanMethylation450_15017482_v.1.1.csv.gz"
    if not curl_download(url, tmp_gz):
        raise RuntimeError("Failed to download GPL13534 CSV.gz")
    id_i, gene_i = 0, -1
    seen = 0
    with gzip.open(tmp_gz, "rt", encoding="utf-8", errors="replace") as f:
        reader = csv.reader(f)
        header = None
        for row in reader:
            if not row:
                continue
            if header is None:
                if row[0].strip() == "IlmnID":
                    header = [h.strip() for h in row]
                    id_i = header.index("IlmnID")
                    gene_i = header.index("UCSC_RefGene_Name") if "UCSC_RefGene_Name" in header else -1
                continue
            if len(row) <= max(id_i, gene_i) or gene_i < 0:
                continue
            cg = row[id_i].strip()
            if not cg.startswith("cg"):
                continue
            seen += 1
            genes_raw = row[gene_i].strip()
            matched = None
            if genes_raw:
                for g in genes_raw.split(";"):
                    gu = g.strip().upper()
                    if gu in enter_set:
                        matched = gu
                        break
            if matched:
                cpg_to_gene[cg] = matched
            elif seen % 150 == 0 and len(ctrl_cpgs) < 3000:
                ctrl_cpgs.append(cg)
    tmp_gz.unlink(missing_ok=True)
    keep = set(cpg_to_gene.keys()) | set(ctrl_cpgs)
    cache_p.write_text(json.dumps({"cpg_to_gene": cpg_to_gene, "keep_cpgs": sorted(keep)}))
    print(f"[OK] GPL13534 parsed: {len(cpg_to_gene)} ENTER CpGs + {len(ctrl_cpgs)} control CpGs")
    return cpg_to_gene, keep


def stream_450k_curl(tag: str, url: str, keep_cpgs: Set[str]) -> bool:
    out_npz = DATA_DIR / f"{tag}_450k.npz"
    out_pheno = DATA_DIR / f"{tag}_pheno.csv"
    if out_npz.exists() and out_pheno.exists():
        print(f"[SKIP] {tag} already present")
        return True
    tmp_gz = DATA_DIR / f"{tag}_tmp.txt.gz"
    if not curl_download(url, tmp_gz):
        print(f"[WARN] Failed {tag}")
        return False
    sample_rows: Dict[str, List[str]] = {}
    char_idx = 0
    in_tbl = False
    cols: List[str] = []
    cpg_ids: List[str] = []
    rows_val: List[np.ndarray] = []
    with gzip.open(tmp_gz, "rt", encoding="utf-8", errors="replace") as f:
        for raw in f:
            line = raw.rstrip("\r\n")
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
                    arr = np.array([float(x) if x not in ("", "NA", "null", "NaN") else np.nan for x in toks], dtype=np.float32)
                    if len(arr) == len(cols):
                        cpg_ids.append(cg)
                        rows_val.append(arr)
    tmp_gz.unlink(missing_ok=True)
    gsm = sample_rows.get("geo_accession", cols)
    ph = pd.DataFrame(index=gsm)
    for k, v in sample_rows.items():
        if len(v) == len(gsm):
            ph[k] = v
    ph.to_csv(out_pheno)
    X = np.vstack(rows_val) if rows_val else np.empty((0, len(cols)), dtype=np.float32)
    np.savez_compressed(out_npz, X=X, cpgs=np.array(cpg_ids), samples=np.array(cols))
    print(f"[OK] {tag} 450K saved: {X.shape} ({out_npz.stat().st_size/1e6:.2f} MB)")
    return True


def stream_gse161529_curl() -> bool:
    pb_dir = DATA_DIR / "gse161529_pb"
    pb_npz = pb_dir / "pseudobulk.npz"
    pb_meta = pb_dir / "pseudobulk_meta.csv"
    if pb_npz.exists() and pb_meta.exists():
        print("[SKIP] GSE161529 already present")
        return True
    pb_dir.mkdir(parents=True, exist_ok=True)

    cgr_d = json.loads((REF_DIR / "cgr_v2_full_24sets.json").read_text()) if (REF_DIR / "cgr_v2_full_24sets.json").exists() else {}
    target_genes = sorted(
        set(ALL_ENTER_GENES)
        | set(PAM50_GENES)
        | set(PROLIF_GENES)
        | set(ER_STRESS_GENES)
        | set(NEUROIMMUNE_6)
        | set(GLUT_MITO_8)
        | {g for gl in BRAIN_TISSUE_MARKERS.values() for g in gl}
        | set(cgr_d.get("anchors", []))
        | {"EPCAM", "KRT8", "KRT18", "KRT14", "KRT5", "TP63", "ACTA2", "COL1A1", "DCN", "PECAM1", "VWF", "PTPRC", "CD3D", "CD68", "LYZ", "MS4A1", "MZB1", "S100A8", "CD14", "HLA-DRA"}
    )
    target_set = set(target_genes)

    feat_p = pb_dir / "features.tsv.gz"
    if not curl_download(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161529/suppl/GSE161529_features.tsv.gz",
        feat_p,
    ):
        return False
    feat_df = pd.read_csv(feat_p, sep="\t", header=None)
    feat_syms = feat_df.iloc[:, 1].astype(str).str.upper().values
    row_to_gene: Dict[int, str] = {}
    seen_g: Set[str] = set()
    for i, sym in enumerate(feat_syms):
        if sym in target_set and sym not in seen_g:
            row_to_gene[i] = sym
            seen_g.add(sym)
    keep_rows = sorted(row_to_gene.keys())
    keep_genes = [row_to_gene[r] for r in keep_rows]
    row_pos = {r: idx for idx, r in enumerate(keep_rows)}
    gene_to_idx = {g: idx for idx, g in enumerate(keep_genes)}

    def _idx(gs):
        return [gene_to_idx[g] for g in gs if g in gene_to_idx]

    comp_names = ["Luminal", "Basal_Myo", "Fibroblast", "Endothelial", "Myeloid", "Lymphocyte"]
    comp_idxs = [
        _idx(["EPCAM", "KRT8", "KRT18", "KRT19", "ESR1", "FOXA1", "MUC1"]),
        _idx(["KRT14", "KRT5", "TP63", "ACTA2", "KRT17"]),
        _idx(["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM"]),
        _idx(["PECAM1", "VWF", "CDH5", "CLDN5"]),
        _idx(["CD68", "LYZ", "AIF1", "TYROBP", "CSF1R", "C1QA", "S100A8"]),
        _idx(["CD3D", "CD3E", "CD8A", "MS4A1", "CD79A", "NKG7", "MZB1"]),
    ]

    tar_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161529/suppl/GSE161529_RAW.tar"
    proc = subprocess.Popen(
        ["curl", "-fsSL", "--retry", "4", "-A", USER_AGENT, tar_url],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    pb_rows = []
    pb_vecs = []
    total_cells = 0
    n_profiles = 0

    with tarfile.open(fileobj=proc.stdout, mode="r|*") as tf:
        for member in tf:
            name = Path(member.name).name
            if not name.endswith(".mtx.gz"):
                continue
            f = tf.extractfile(member)
            if f is None:
                continue
            raw_bytes = f.read()
            try:
                with gzip.GzipFile(fileobj=io.BytesIO(raw_bytes)) as gz:
                    mat = sio.mmread(gz).tocsr()
            except Exception as e:
                print(f"[WARN] mtx parse {name}: {e}")
                continue
            n_genes_m, n_cells = mat.shape
            if n_cells < 50:
                continue
            n_profiles += 1
            total_cells += n_cells

            valid_r = [r for r in keep_rows if r < n_genes_m]
            sub = mat[valid_r, :].toarray().astype(np.float32)
            if len(valid_r) < len(keep_rows):
                full_sub = np.zeros((len(keep_rows), n_cells), dtype=np.float32)
                for i_v, r in enumerate(valid_r):
                    full_sub[row_pos[r], :] = sub[i_v, :]
                sub = full_sub

            cell_sums = np.maximum(np.asarray(mat.sum(axis=0)).ravel().astype(np.float32), 1.0)
            c_scores = np.zeros((len(comp_names), n_cells), dtype=np.float32)
            for ci, idxs in enumerate(comp_idxs):
                if idxs:
                    c_scores[ci, :] = np.log1p(sub[idxs, :] / cell_sums[None, :] * 1e4).mean(axis=0)
            assign = np.argmax(c_scores, axis=0)

            gsm = name.split("_")[0]
            stem = name.replace("-matrix.mtx.gz", "").replace("_matrix.mtx.gz", "")
            low = stem.lower()
            if "brca1" in low or "b1-" in low or "-b1-" in low:
                state = "BRCA1_Preneoplastic"
            elif "-ln" in low or "ln-" in low or "lymph" in low:
                state = "LymphNode_Met"
            elif "-n-" in low or "_n-" in low or "normal" in low or "n-pm" in low or "n-mh" in low:
                state = "Normal"
            else:
                state = "Primary_Tumour"
            menopause = "Post" if ("post" in low or "-pm" in low) else ("Pre" if ("pre" in low or "-mh" in low) else "Unknown")
            m_pid = re.search(r"(\d{4}|PM\d+|MH\d+|N\d+)", stem)
            donor_id = m_pid.group(1) if m_pid else gsm

            for comp_label, mask in [("AllCells", np.ones(n_cells, dtype=bool))] + [
                (comp_names[ci], assign == ci) for ci in range(len(comp_names))
            ]:
                nc = int(mask.sum())
                if nc < 15:
                    continue
                vec = sub[:, mask].sum(axis=1)
                tot = float(cell_sums[mask].sum())
                log_cpm = np.log2(vec / max(tot, 1.0) * 1e6 + 1.0).astype(np.float32)
                pb_vecs.append(log_cpm)
                pb_rows.append({
                    "pb_id": f"{gsm}__{comp_label}",
                    "gsm": gsm,
                    "stem": stem,
                    "donor_id": donor_id,
                    "state": state,
                    "menopause": menopause,
                    "compartment": comp_label,
                    "n_cells": nc,
                    "frac_cells": float(nc / n_cells),
                })
            if n_profiles % 15 == 0:
                print(f"  ... streamed {n_profiles} profiles, {total_cells:,} cells")

    proc.wait()
    meta_df = pd.DataFrame(pb_rows)
    meta_df.to_csv(pb_meta, index=False)
    X_pb = np.column_stack(pb_vecs) if pb_vecs else np.empty((len(keep_genes), 0), dtype=np.float32)
    np.savez_compressed(pb_npz, X=X_pb, genes=np.array(keep_genes), pb_ids=meta_df["pb_id"].values)
    print(f"[OK] GSE161529 streamed: {n_profiles} profiles, {total_cells:,} cells, {len(meta_df)} pseudobulks, {len(keep_genes)} genes")
    return True


def main() -> None:
    _, keep_cpgs = build_enter_cpg_list_curl()
    stream_450k_curl(
        "D05_GSE108213",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE108nnn/GSE108213/matrix/GSE108213_series_matrix.txt.gz",
        keep_cpgs,
    )
    stream_450k_curl(
        "D04_GSE69914",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE69nnn/GSE69914/matrix/GSE69914_series_matrix.txt.gz",
        keep_cpgs,
    )
    stream_gse161529_curl()


if __name__ == "__main__":
    main()
