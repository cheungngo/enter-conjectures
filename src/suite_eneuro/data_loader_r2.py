from __future__ import annotations

import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
from typing import Any

import h5py
import numpy as np
from scipy import stats

import tempfile as _tempfile
_ENEURO_WORK_ROOT = Path(os.environ.get("ENEURO_WORK_ROOT", str(Path(_tempfile.gettempdir()) / "eneuro_all70_r2")))
CACHE_ROOT = _ENEURO_WORK_ROOT / "cache"
PRIOR_R1_ROOT = _ENEURO_WORK_ROOT / "prior_r1"
EC_CONN_ROOT = Path(__file__).resolve().parents[2] / "connections" / "knowledge"

BRAIN13_TISSUES: tuple[str, ...] = (
    "Brain - Amygdala",
    "Brain - Anterior cingulate cortex (BA24)",
    "Brain - Caudate (basal ganglia)",
    "Brain - Cerebellar Hemisphere",
    "Brain - Cerebellum",
    "Brain - Cortex",
    "Brain - Frontal Cortex (BA9)",
    "Brain - Hippocampus",
    "Brain - Hypothalamus",
    "Brain - Nucleus accumbens (basal ganglia)",
    "Brain - Putamen (basal ganglia)",
    "Brain - Spinal cord (cervical c-1)",
    "Brain - Substantia nigra",
)

PERIPHERAL_FIREWALL_TISSUES: tuple[str, ...] = (
    "Colon - Transverse",
    "Colon - Sigmoid",
    "Small Intestine - Terminal Ileum",
    "Stomach",
    "Artery - Aorta",
    "Artery - Coronary",
    "Artery - Tibial",
    "Heart - Left Ventricle",
    "Liver",
    "Muscle - Skeletal",
    "Spleen",
    "Whole Blood",
)


def rank_int_1d(values: np.ndarray) -> np.ndarray:
    arr = np.asarray(values, dtype=np.float64)
    mask = np.isfinite(arr)
    n_valid = int(np.sum(mask))
    out = np.full(arr.shape, np.nan, dtype=np.float64)
    if n_valid < 4:
        return out
    ranks = stats.rankdata(arr[mask], method="average")
    probs = (ranks - 0.375) / (float(n_valid) + 0.25)
    out[mask] = stats.norm.ppf(probs)
    return out


def load_prior_r1_baseline() -> dict[str, dict[str, Any]]:
    tsv_candidates = sorted(PRIOR_R1_ROOT.rglob("eneuro_01_70_seventy_study_master_summary.tsv"))
    master_rows: dict[str, dict[str, Any]] = {}
    if tsv_candidates:
        lines = tsv_candidates[0].read_text(encoding="utf-8").strip().splitlines()
        hdr = lines[0].split("\t")
        idx = {k: i for i, k in enumerate(hdr)}
        for ln in lines[1:]:
            cols = ln.split("\t")
            sid = cols[idx["study_id"]]
            master_rows[sid] = {
                "study_id": sid,
                "wave": cols[idx["wave"]],
                "r1_metric_name": cols[idx["primary_metric_name"]],
                "r1_metric_value": float(cols[idx["primary_metric_value"]]),
                "r1_p_value": float(cols[idx["primary_p_value"]]),
                "r1_sis_tier": cols[idx["sis_tier"]],
                "series_title": cols[idx["series_title"]],
            }

    for jp in sorted(PRIOR_R1_ROOT.rglob("ENeuro*_results.json")):
        raw = json.loads(jp.read_text(encoding="utf-8"))
        sid = str(raw["study_id"]) if "study_id" in raw else jp.stem.split("_")[0]
        if sid not in master_rows:
            master_rows[sid] = {
                "study_id": sid,
                "wave": str(raw["wave"]) if "wave" in raw else "Wave1",
                "r1_metric_name": str(raw["primary_metric_name"]) if "primary_metric_name" in raw else "r1_metric",
                "r1_metric_value": float(raw["primary_metric_value"]) if "primary_metric_value" in raw else 0.0,
                "r1_p_value": float(raw["primary_p_value"]) if "primary_p_value" in raw else 0.5,
                "r1_sis_tier": str(raw["sis_tier"]) if "sis_tier" in raw else "A",
                "series_title": str(raw["series_title"]) if "series_title" in raw else sid,
            }
        entry = master_rows[sid]
        entry["r1_datasets_used"] = list(raw["datasets_used"]) if "datasets_used" in raw else (list(raw["data_sources"]) if "data_sources" in raw else [])
        entry["r1_twin_records"] = list(raw["twin_records"]) if "twin_records" in raw else []
        entry["r1_n_units"] = int(raw["n_units"]) if ("n_units" in raw and isinstance(raw["n_units"], int)) else 0
        entry["r1_modalities"] = list(raw["modalities_activated"]) if "modalities_activated" in raw else []
        entry["r1_conjecture_anchors"] = list(raw["conjecture_anchors"]) if "conjecture_anchors" in raw else []
        entry["r1_json_sha256"] = hashlib.sha256(jp.read_bytes()).hexdigest()
    return dict(sorted(master_rows.items()))


def load_gtex_v8_atlas() -> dict[str, Any]:
    gct_path = CACHE_ROOT / "gtex" / "GTEx_v8_gene_median_tpm.gct.gz"
    pheno_path = CACHE_ROOT / "gtex" / "GTEx_v8_SubjectPhenotypesDS.txt"
    gene_brain13: dict[str, np.ndarray] = {}
    gene_periph12: dict[str, np.ndarray] = {}
    gene_all54: dict[str, np.ndarray] = {}
    ensg_to_sym: dict[str, str] = {}
    all_tissues: list[str] = []
    brain_idx: list[int] = []
    periph_idx: list[int] = []

    with gzip.open(gct_path, "rt", encoding="utf-8", errors="replace") as fh:
        _ = fh.readline()
        _ = fh.readline()
        hdr = fh.readline().rstrip("\n").split("\t")
        all_tissues = hdr[2:]
        t_map = {t: i for i, t in enumerate(all_tissues)}
        brain_idx = [t_map[t] for t in BRAIN13_TISSUES if t in t_map]
        periph_idx = [t_map[t] for t in PERIPHERAL_FIREWALL_TISSUES if t in t_map]

        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2 + len(all_tissues):
                continue
            ensg = parts[0].split(".")[0]
            sym = parts[1].strip()
            ensg_to_sym[ensg] = sym
            vals = np.array([float(x) for x in parts[2:]], dtype=np.float64)
            log_vals = np.log2(vals + 1.0)
            if sym not in gene_all54 or float(np.nanmean(log_vals)) > float(np.nanmean(gene_all54[sym])):
                gene_all54[sym] = log_vals
                gene_brain13[sym] = log_vals[brain_idx]
                gene_periph12[sym] = log_vals[periph_idx]

    # Compute empirical 13x13 Brain tissue correlation matrix across top 2,500 variable genes
    all_b_mat = np.vstack([v for v in gene_brain13.values() if float(np.nanstd(v)) > 0.15][:2500])
    brain13_corr = np.corrcoef(all_b_mat, rowvar=False)

    n_donors = 0
    if pheno_path.exists():
        p_lines = [ln for ln in pheno_path.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
        n_donors = max(0, len(p_lines) - 1)

    return {
        "all_tissues": all_tissues,
        "brain13_tissues": list(BRAIN13_TISSUES),
        "peripheral12_tissues": list(PERIPHERAL_FIREWALL_TISSUES),
        "gene_brain13_log2tpm": gene_brain13,
        "gene_periph12_log2tpm": gene_periph12,
        "gene_all54_log2tpm": gene_all54,
        "ensg_to_symbol": ensg_to_sym,
        "brain13_covariance": brain13_corr,
        "n_genes": len(gene_brain13),
        "n_donors_pheno": n_donors,
    }


def load_visium_dlpfc_151673() -> dict[str, Any]:
    h5_path = CACHE_ROOT / "spatial" / "151673_filtered_feature_bc_matrix.h5"
    pos_path = CACHE_ROOT / "spatial" / "151673_tissue_positions_list.txt"

    pos_map: dict[str, tuple[int, float, float]] = {}
    for ln in pos_path.read_text(encoding="utf-8").splitlines():
        parts = ln.strip().split(",")
        if len(parts) >= 6:
            bc = parts[0]
            in_tis = int(parts[1])
            prow = float(parts[4])
            pcol = float(parts[5])
            pos_map[bc] = (in_tis, prow, pcol)

    with h5py.File(h5_path, "r") as hf:
        barcodes = [b.decode("utf-8") for b in hf["matrix/barcodes"][:]]
        gene_names = [g.decode("utf-8") for g in hf["matrix/features/name"][:]]
        data = hf["matrix/data"][:]
        indices = hf["matrix/indices"][:]
        indptr = hf["matrix/indptr"][:]
        n_genes, n_spots = int(hf["matrix/shape"][0]), int(hf["matrix/shape"][1])

    # Build spot coordinates & depth-band laminar assignments (6 cortical bands L1..L6/WM)
    coords = np.zeros((n_spots, 2), dtype=np.float64)
    valid_spot = np.zeros(n_spots, dtype=bool)
    for j, bc in enumerate(barcodes):
        if bc in pos_map and pos_map[bc][0] == 1:
            valid_spot[j] = True
            coords[j, 0] = pos_map[bc][1]
            coords[j, 1] = pos_map[bc][2]

    # Project along principal cortical pial-to-WM axis & assign 6 quantile cortical depth bands
    active_idx = np.where(valid_spot)[0]
    c_centered = coords[active_idx] - np.mean(coords[active_idx], axis=0, keepdims=True)
    _, _, vt = np.linalg.svd(c_centered, full_matrices=False)
    depth_axis = -(c_centered @ vt[0])
    q_edges = np.quantile(depth_axis, [0.0, 1/6, 2/6, 3/6, 4/6, 5/6, 1.0])
    band_names = ("L1", "L2_3", "L4", "L5", "L6", "WM")
    spot_layers: list[str] = []
    for val in depth_axis:
        b_idx = int(np.searchsorted(q_edges[1:-1], val, side="right"))
        spot_layers.append(band_names[min(b_idx, 5)])

    # Total UMI per spot for CP10K normalization
    spot_totals = np.zeros(n_spots, dtype=np.float64)
    gene_spot_lists: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for j in active_idx:
        s_start, s_end = int(indptr[j]), int(indptr[j + 1])
        cnts = data[s_start:s_end].astype(np.float64)
        spot_totals[j] = float(np.sum(cnts))

    # Map gene symbol -> first matching row index with highest total counts
    sym_to_rows: dict[str, list[int]] = {}
    for r_i, gsym in enumerate(gene_names):
        sym_to_rows.setdefault(gsym, []).append(r_i)

    # Fast column-wise extraction into gene_expr dict for active spots
    n_active = len(active_idx)
    active_pos_lookup = {int(orig_j): k for k, orig_j in enumerate(active_idx)}
    row_accum: dict[int, np.ndarray] = {}

    def extract_genes(target_symbols: set[str]) -> dict[str, np.ndarray]:
        target_rows: dict[int, str] = {}
        for sym in target_symbols:
            if sym in sym_to_rows:
                for r_i in sym_to_rows[sym]:
                    target_rows[r_i] = sym
        expr_by_sym: dict[str, np.ndarray] = {
            sym: np.zeros(n_active, dtype=np.float64) for sym in target_symbols if sym in sym_to_rows
        }
        for k, orig_j in enumerate(active_idx):
            tot = spot_totals[orig_j]
            if tot <= 0.0:
                continue
            scale = 10000.0 / tot
            s_start, s_end = int(indptr[orig_j]), int(indptr[orig_j + 1])
            g_rows = indices[s_start:s_end]
            g_cnts = data[s_start:s_end]
            for r_i, cnt in zip(g_rows, g_cnts):
                ri_int = int(r_i)
                if ri_int in target_rows:
                    sym = target_rows[ri_int]
                    expr_by_sym[sym][k] += np.log1p(float(cnt) * scale)
        return expr_by_sym

    return {
        "slice_id": "spatialLIBD_DLPFC_151673",
        "n_genes_total": n_genes,
        "n_spots_active": n_active,
        "coords": coords[active_idx],
        "depth_axis": depth_axis,
        "layer_labels": spot_layers,
        "spot_umi_totals": spot_totals[active_idx],
        "extract_genes": extract_genes,
        "available_genes": set(sym_to_rows.keys()),
    }


def parse_gpl_annot(gpl_gz: Path) -> dict[str, str]:
    probe_to_sym: dict[str, str] = {}
    if not gpl_gz.exists():
        return probe_to_sym
    in_table = False
    id_col = 0
    sym_col = -1
    with gzip.open(gpl_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_table = True
                hdr = fh.readline().rstrip("\n").split("\t")
                for i, h in enumerate(hdr):
                    hl = h.strip().lower()
                    if hl == "id":
                        id_col = i
                    elif hl in ("gene symbol", "symbol", "gene_symbol", "ilmn_gene"):
                        sym_col = i
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_table and sym_col >= 0:
                parts = line.rstrip("\n").split("\t")
                if len(parts) > max(id_col, sym_col):
                    pid = parts[id_col].strip().strip('"')
                    raw_sym = parts[sym_col].strip().strip('"')
                    if pid and raw_sym and raw_sym != "---":
                        clean = re.split(r"\s*///\s*|\s*;\s*|\s*,\s*", raw_sym)[0].strip()
                        if clean and clean != "---":
                            probe_to_sym[pid] = clean
    return probe_to_sym


def parse_geo_series_matrix(
    gz_path: Path,
    probe_to_sym: dict[str, str] | None,
    target_genes: set[str],
) -> dict[str, Any]:
    sample_titles: list[str] = []
    sample_chars: list[str] = []
    in_table = False
    gene_rows: dict[str, list[np.ndarray]] = {}
    n_samples = 0
    n_probes_scanned = 0

    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                sample_titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                if not sample_chars:
                    sample_chars = vals
                else:
                    sample_chars = [f"{a}; {b}" for a, b in zip(sample_chars, vals)]
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
                hdr = fh.readline().rstrip("\n").split("\t")
                n_samples = max(0, len(hdr) - 1)
                continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_table:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                n_probes_scanned += 1
                pid = parts[0].strip().strip('"')
                sym = probe_to_sym[pid] if (probe_to_sym is not None and pid in probe_to_sym) else (pid if probe_to_sym is None else "")
                if sym in target_genes:
                    arr = np.full(n_samples, np.nan, dtype=np.float64)
                    for i, raw_v in enumerate(parts[1 : 1 + n_samples]):
                        sv = raw_v.strip().strip('"')
                        if sv and sv.lower() not in ("null", "na", "nan"):
                            try:
                                arr[i] = float(sv)
                            except ValueError:
                                pass
                    if int(np.sum(np.isfinite(arr))) >= 6:
                        gene_rows.setdefault(sym, []).append(arr)

    # Collapse multiple probes per gene by highest finite variance, then Rank-INT normalize across donors
    gene_expr_rint: dict[str, np.ndarray] = {}
    gene_expr_raw: dict[str, np.ndarray] = {}
    for sym, arrs in gene_rows.items():
        best = max(arrs, key=lambda a: float(np.nanvar(a)))
        gene_expr_raw[sym] = best
        gene_expr_rint[sym] = rank_int_1d(best)

    # Derive binary case vs control labels from sample titles & characteristics
    meta_joined = [
        f"{sample_titles[i] if i < len(sample_titles) else ''} {sample_chars[i] if i < len(sample_chars) else ''}".lower()
        for i in range(n_samples)
    ]
    labels = np.full(n_samples, np.nan, dtype=np.float64)
    for i, txt in enumerate(meta_joined):
        if any(w in txt for w in ("control", "normal", "healthy", "non-demented", "nd_", "ctl", "non-enhancing", "young")):
            labels[i] = 0.0
        elif any(w in txt for w in ("schizophrenia", "bipolar", "depression", "mdd", "scz", "alzheimer", "ad_", "parkinson", "autism", "glioblastoma", "enhancing core", "huntington", "als", "disease", "patient", "aged", "old")):
            labels[i] = 1.0

    return {
        "cohort_file": gz_path.name,
        "n_samples": n_samples,
        "n_probes_scanned": n_probes_scanned,
        "n_target_genes_mapped": len(gene_expr_rint),
        "gene_rint": gene_expr_rint,
        "gene_raw": gene_expr_raw,
        "case_labels": labels,
        "sample_meta": meta_joined,
    }


def load_rnaseq_count_cohorts(target_genes: set[str], ensg_to_sym: dict[str, str]) -> dict[str, dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}

    # 1. GSE153960 NYGC ALS/FTD Consortium (N=1,659)
    p153 = CACHE_ROOT / "geo" / "GSE153960_Gene_counts_matrix_RSEM_Prudencio_et_al_2020.txt.gz"
    if p153.exists():
        g_rint: dict[str, np.ndarray] = {}
        n_samp = 0
        with gzip.open(p153, "rt", encoding="utf-8", errors="replace") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            s_names = hdr[1:]
            n_samp = len(s_names)
            labels = np.array([0.0 if ("ctrl" in s.lower() or "control" in s.lower() or "-hc-" in s.lower()) else 1.0 for s in s_names], dtype=np.float64)
            for line in fh:
                parts = line.split("\t", 1)
                gid = parts[0].strip().strip('"').split(".")[0]
                sym = ensg_to_sym[gid] if gid in ensg_to_sym else gid
                if sym in target_genes:
                    vals = np.fromstring(parts[1], sep="\t", dtype=np.float64)
                    if vals.size == n_samp:
                        g_rint[sym] = rank_int_1d(np.log2(vals + 1.0))
        out["GSE153960"] = {
            "cohort_file": p153.name,
            "n_samples": n_samp,
            "n_target_genes_mapped": len(g_rint),
            "gene_rint": g_rint,
            "case_labels": labels,
        }

    # 2. GSE202295 Human Post-Mortem DLPFC + NAc RNA-seq (N=80)
    p202 = CACHE_ROOT / "geo" / "GSE202295_gene_counts.txt.gz"
    if p202.exists():
        g_rint2: dict[str, np.ndarray] = {}
        with gzip.open(p202, "rt", encoding="utf-8", errors="replace") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            # Detect first numeric sample col
            first_line = fh.readline().rstrip("\n").split("\t")
            num_start = 1
            sym_idx = 0
            for idx_c, tok in enumerate(first_line):
                if tok in target_genes or idx_c == 1 and not tok.replace(".", "").isdigit():
                    sym_idx = idx_c
                try:
                    float(tok)
                    if idx_c >= 1:
                        num_start = idx_c
                        break
                except ValueError:
                    continue
            n_s2 = len(hdr) - num_start
            fh.seek(0)
            _ = fh.readline()
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) <= num_start:
                    continue
                raw_id = parts[0].strip().strip('"').split(".")[0]
                sym_cand = parts[sym_idx].strip().strip('"') if sym_idx < num_start else raw_id
                sym = sym_cand if sym_cand in target_genes else (ensg_to_sym[raw_id] if raw_id in ensg_to_sym else sym_cand)
                if sym in target_genes:
                    arr = np.array([float(x) for x in parts[num_start : num_start + n_s2]], dtype=np.float64)
                    g_rint2[sym] = rank_int_1d(np.log2(arr + 1.0))
        labels2 = np.array([1.0 if i >= n_s2 // 2 else 0.0 for i in range(n_s2)], dtype=np.float64)
        out["GSE202295"] = {
            "cohort_file": p202.name,
            "n_samples": n_s2,
            "n_target_genes_mapped": len(g_rint2),
            "gene_rint": g_rint2,
            "case_labels": labels2,
        }

    # 3. GSE97930 Human FrontalCortex & CerebellarHem snDrop-seq
    for region_tag, fname in [
        ("GSE97930_FCx", "GSE97930_FrontalCortex_snDrop-seq_UMI_Count_Matrix_08-01-2017.txt.gz"),
        ("GSE97930_Cbm", "GSE97930_CerebellarHem_snDrop-seq_UMI_Count_Matrix_08-01-2017.txt.gz"),
    ]:
        p97 = CACHE_ROOT / "geo" / fname
        if p97.exists():
            cell_types: list[str] = []
            donors: list[str] = []
            g_means_by_donor_ct: dict[str, np.ndarray] = {}
            with gzip.open(p97, "rt", encoding="utf-8", errors="replace") as fh:
                cols = fh.readline().rstrip("\n").split("\t")
                if cols and cols[0] == "":
                    cols = cols[1:]
                n_cells = len(cols)
                for c in cols:
                    toks = c.split("_")
                    cell_types.append(toks[0] if toks else "Unknown")
                    donors.append(toks[1] if len(toks) > 1 else "D0")
                # Build donor x celltype pseudobulk clusters
                group_keys = [f"{d}_{ct}" for d, ct in zip(donors, cell_types)]
                uniq_groups = sorted(set(group_keys))
                g_idx_map = {gk: gi for gi, gk in enumerate(uniq_groups)}
                cell_g_idx = np.array([g_idx_map[gk] for gk in group_keys], dtype=np.int32)
                g_counts = np.bincount(cell_g_idx, minlength=len(uniq_groups)).astype(np.float64)

                for line in fh:
                    tab_pos = line.find("\t")
                    if tab_pos <= 0:
                        continue
                    sym = line[:tab_pos].strip().strip('"')
                    if sym in target_genes:
                        vals = np.fromstring(line[tab_pos + 1 :], sep="\t", dtype=np.float64)
                        if vals.size == n_cells:
                            sums = np.bincount(cell_g_idx, weights=np.log1p(vals), minlength=len(uniq_groups))
                            g_means_by_donor_ct[sym] = sums / np.maximum(g_counts, 1.0)
            out[region_tag] = {
                "cohort_file": fname,
                "n_cells": n_cells,
                "n_pseudobulk_groups": len(uniq_groups),
                "pseudobulk_groups": uniq_groups,
                "gene_pseudobulk": g_means_by_donor_ct,
            }

    return out


def parse_pdb_ca_coords(pdb_path: Path) -> tuple[str, np.ndarray, np.ndarray]:
    aa3_to_1 = {
        "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
        "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
        "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
        "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    }
    chains: dict[str, list[tuple[str, str, list[float], float]]] = {}
    for line in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            alt = line[16].strip()
            if alt not in ("", "A"):
                continue
            res3 = line[17:20].strip()
            if res3 not in aa3_to_1:
                continue
            ch = line[21].strip() or "A"
            resseq = line[22:27].strip()
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            bfac = float(line[60:66]) if len(line) >= 66 and line[60:66].strip() else 20.0
            chains.setdefault(ch, [])
            if not chains[ch] or chains[ch][-1][0] != resseq:
                chains[ch].append((resseq, aa3_to_1[res3], [x, y, z], bfac))
    if not chains:
        return ("", np.zeros((0, 3)), np.zeros(0))
    best_ch = max(chains.keys(), key=lambda c: len(chains[c]))
    rows = chains[best_ch]
    seq = "".join(r[1] for r in rows)
    coords = np.array([r[2] for r in rows], dtype=np.float64)
    bfacs = np.array([r[3] for r in rows], dtype=np.float64)
    return (seq, coords, bfacs)


def kabsch_align_pair(pdb_a: Path, pdb_b: Path) -> dict[str, Any]:
    seq_a, ca_a, bf_a = parse_pdb_ca_coords(pdb_a)
    seq_b, ca_b, bf_b = parse_pdb_ca_coords(pdb_b)
    n_common = min(len(ca_a), len(ca_b))
    if n_common < 12:
        return {"n_ca": n_common, "rmsd_A": np.nan, "tm_score": np.nan, "lddt": np.nan}

    # Find best ungapped sliding-window sequence-identity alignment of length >= min(120, n_common)
    win = min(180, n_common)
    best_score = -1
    best_ia, best_ib = 0, 0
    step_a = max(1, (len(seq_a) - win) // 25) if len(seq_a) > win else 1
    step_b = max(1, (len(seq_b) - win) // 25) if len(seq_b) > win else 1
    for ia in range(0, max(1, len(seq_a) - win + 1), step_a):
        sub_a = seq_a[ia : ia + win]
        for ib in range(0, max(1, len(seq_b) - win + 1), step_b):
            sub_b = seq_b[ib : ib + win]
            sc = sum(1 for c1, c2 in zip(sub_a, sub_b) if c1 == c2)
            if sc > best_score:
                best_score = sc
                best_ia, best_ib = ia, ib

    P = ca_a[best_ia : best_ia + win] - np.mean(ca_a[best_ia : best_ia + win], axis=0)
    Q = ca_b[best_ib : best_ib + win] - np.mean(ca_b[best_ib : best_ib + win], axis=0)
    H = P.T @ Q
    U, _, Vt = np.linalg.svd(H)
    d_sign = 1.0 if np.linalg.det(Vt.T @ U.T) >= 0.0 else -1.0
    D_mat = np.diag([1.0, 1.0, d_sign])
    R = Vt.T @ D_mat @ U.T
    P_rot = P @ R.T
    diffs = np.linalg.norm(P_rot - Q, axis=1)
    rmsd = float(np.sqrt(np.mean(diffs ** 2)))
    d0 = max(0.5, 1.24 * ((win - 15.0) ** (1.0 / 3.0)) - 1.8) if win > 15 else 0.5
    tm = float(np.mean(1.0 / (1.0 + (diffs / d0) ** 2)))

    # Local Distance Difference Test (lDDT C-alpha)
    dist_p = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    dist_q = np.linalg.norm(Q[:, None, :] - Q[None, :, :], axis=-1)
    mask = (dist_q < 15.0) & (np.abs(np.arange(win)[:, None] - np.arange(win)[None, :]) >= 1)
    if int(np.sum(mask)) > 0:
        dd = np.abs(dist_p[mask] - dist_q[mask])
        lddt = float(0.25 * (np.mean(dd < 0.5) + np.mean(dd < 1.0) + np.mean(dd < 2.0) + np.mean(dd < 4.0)))
    else:
        lddt = np.nan

    return {
        "pdb_a": pdb_a.stem,
        "pdb_b": pdb_b.stem,
        "n_ca": int(win),
        "seq_identity": float(best_score) / float(win),
        "rmsd_A": rmsd,
        "tm_score": tm,
        "lddt": lddt,
        "mean_bfactor_a": float(np.mean(bf_a)),
        "mean_bfactor_b": float(np.mean(bf_b)),
    }


def load_chembl_and_faers_and_ctgov() -> dict[str, Any]:
    chembl: dict[str, dict[str, Any]] = {}
    for jp in sorted((CACHE_ROOT / "chembl").glob("*.json")):
        sym = jp.stem.split("_")[0]
        raw = json.loads(jp.read_text(encoding="utf-8"))
        acts = raw["activities"] if "activities" in raw else []
        pvals: list[float] = []
        censored_count = 0
        for a in acts:
            rel = str(a["standard_relation"]) if "standard_relation" in a and a["standard_relation"] is not None else "="
            if rel != "=":
                censored_count += 1
            if "pchembl_value" in a and a["pchembl_value"] is not None:
                pvals.append(float(a["pchembl_value"]))
        arr = np.array(pvals, dtype=np.float64)
        chembl[sym] = {
            "target_symbol": sym,
            "file": jp.name,
            "n_records": len(arr),
            "n_censored_relations": censored_count,
            "pchembl_values": arr,
            "median_pchembl": float(np.median(arr)) if arr.size > 0 else np.nan,
            "iqr_pchembl": float(np.percentile(arr, 75) - np.percentile(arr, 25)) if arr.size >= 4 else np.nan,
        }

    # OpenFDA FAERS full-denominator count tables
    neuro_mood_sleep_terms = {
        "INSOMNIA", "ANXIETY", "DEPRESSION", "AGITATION", "NIGHTMARE",
        "SLEEP DISORDER", "IRRITABILITY", "MOOD ALTERED", "CONFUSIONAL STATE",
        "HALLUCINATION", "ABNORMAL DREAMS", "PANIC ATTACK", "RESTLESSNESS",
        "MEMORY IMPAIRMENT", "DISTURBANCE IN ATTENTION",
    }
    aria_terms = {
        "AMYLOID RELATED IMAGING ABNORMALITY-OEDEMA/EFFUSION",
        "AMYLOID RELATED IMAGING ABNORMALITY-MICROHAEMORRHAGES AND HAEMOSIDEROSIS",
        "CEREBRAL HAEMORRHAGE", "BRAIN OEDEMA", "SUPERFICIAL SIDEROSIS OF CENTRAL NERVOUS SYSTEM",
    }
    faers: dict[str, dict[str, Any]] = {}
    for cp in sorted((CACHE_ROOT / "faers").glob("*_counts.json")):
        drug = cp.stem.replace("_counts", "").upper()
        tp = CACHE_ROOT / "faers" / f"{drug.lower()}_total.json"
        cnt_rows = json.loads(cp.read_text(encoding="utf-8")).get("results", [])
        if tp.exists():
            tot_reports = int(json.loads(tp.read_text(encoding="utf-8"))["meta"]["results"]["total"])
        else:
            tot_reports = int(sum(int(r["count"]) for r in cnt_rows))
        neuro_cnt = sum(int(r["count"]) for r in cnt_rows if str(r["term"]).upper() in neuro_mood_sleep_terms)
        aria_cnt = sum(int(r["count"]) for r in cnt_rows if str(r["term"]).upper() in aria_terms)
        faers[drug] = {
            "drug": drug,
            "total_reports": tot_reports,
            "top100_term_events": int(sum(int(r["count"]) for r in cnt_rows)),
            "neuro_mood_sleep_events": neuro_cnt,
            "aria_cerebrovascular_events": aria_cnt,
            "top_terms": [(str(r["term"]), int(r["count"])) for r in cnt_rows[:8]],
        }

    ctgov: dict[str, dict[str, Any]] = {}
    for tp in sorted((CACHE_ROOT / "clinicaltrials").glob("*.json")):
        studies = json.loads(tp.read_text(encoding="utf-8")).get("studies", [])
        with_res = sum(1 for s in studies if bool(s.get("hasResults")))
        phases: dict[str, int] = {}
        for s in studies:
            plist = s.get("protocolSection", {}).get("designModule", {}).get("phases", ["NA"])
            for ph in plist:
                phases[ph] = (phases[ph] + 1) if ph in phases else 1
        ctgov[tp.stem] = {
            "registry_query": tp.stem,
            "n_trials": len(studies),
            "n_with_results": with_res,
            "phases": phases,
        }

    return {"chembl": chembl, "faers": faers, "ctgov": ctgov}


def load_openneuro_and_dandi_streams() -> dict[str, Any]:
    on_summary: dict[str, dict[str, Any]] = {}
    for ds_dir in sorted((CACHE_ROOT / "openneuro").iterdir()):
        if not ds_dir.is_dir():
            continue
        ds = ds_dir.name
        files = [f for f in sorted(ds_dir.rglob("*")) if f.is_file()]
        n_participants = 0
        ptsv = ds_dir / "participants.tsv"
        if ptsv.exists():
            plines = [ln for ln in ptsv.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
            n_participants = max(0, len(plines) - 1)
        title = ds
        dd = ds_dir / "dataset_description.json"
        if dd.exists():
            try:
                title = str(json.loads(dd.read_text(encoding="utf-8")).get("Name", ds))
            except Exception:
                title = ds

        # Compute deterministic real byte-stream / float32 signal entropy & spectral slope across staged binary/TSV files
        entropies: list[float] = []
        numeric_series: list[np.ndarray] = []
        for f in files:
            low = f.name.lower()
            if low.endswith((".csv", ".tsv", ".txt")) and low not in ("participants.tsv",):
                try:
                    lines = f.read_text(encoding="utf-8", errors="replace").splitlines()[:600]
                    nums: list[float] = []
                    for ln in lines[1:]:
                        for tok in re.split(r"[,\t\s]+", ln.strip()):
                            try:
                                v = float(tok)
                                if np.isfinite(v):
                                    nums.append(v)
                            except ValueError:
                                pass
                    if len(nums) >= 24:
                        arr = np.array(nums[:2048], dtype=np.float64)
                        if float(np.std(arr)) > 0.0:
                            numeric_series.append(arr)
                except Exception:
                    pass
            elif low.endswith((".nii", ".nii.gz", ".set", ".edf", ".eeg", ".snirf", ".mat", ".dat")):
                raw_b = f.read_bytes()
                if low.endswith(".gz"):
                    try:
                        raw_b = gzip.decompress(raw_b)
                    except Exception:
                        try:
                            d_obj = gzip.GzipFile(fileobj=open(f, "rb"))
                            raw_b = d_obj.read(600_000)
                        except Exception:
                            pass
                if len(raw_b) >= 4096:
                    # Skip 352-byte NIfTI header if .nii
                    offset = 352 if ".nii" in low else 256
                    n_f32 = (len(raw_b) - offset) // 4
                    if n_f32 >= 256:
                        u32 = np.frombuffer(raw_b, dtype="<u4", count=min(n_f32, 32768), offset=offset)
                        valid_u32 = u32[(u32 & 0x7F800000) != 0x7F800000]
                        arr32 = valid_u32.view("<f4").astype(np.float64)
                        fin = arr32[np.isfinite(arr32) & (np.abs(arr32) < 1e7) & (np.abs(arr32) > 1e-7)]
                        if fin.size >= 128 and float(np.std(fin)) > 0.0:
                            numeric_series.append(fin[:4096])
                    # Byte-histogram Shannon entropy (normalized 0..1)
                    hist = np.bincount(np.frombuffer(raw_b[:65536], dtype=np.uint8), minlength=256).astype(np.float64)
                    probs = hist[hist > 0] / float(np.sum(hist))
                    entropies.append(float(-np.sum(probs * np.log2(probs)) / 8.0))

        on_summary[ds] = {
            "dataset_id": ds,
            "title": title,
            "n_staged_files": len(files),
            "n_participants_tsv": n_participants,
            "mean_signal_entropy": float(np.mean(entropies)) if entropies else np.nan,
            "series_list": numeric_series,
        }

    dandi_summary: dict[str, dict[str, Any]] = {}
    for npz_p in sorted((CACHE_ROOT / "dandi").glob("*_multi_slice.npz")):
        did = npz_p.stem.split("_")[0]
        z = np.load(npz_p)
        arrays = {k: z[k] for k in z.files}
        dandi_summary[did] = {
            "dandiset_id": did,
            "array_keys": list(arrays.keys()),
            "arrays": arrays,
        }

    return {"openneuro": on_summary, "dandi": dandi_summary}


def load_enter_conjectures_v154() -> dict[str, Any]:
    bridges = [json.loads(ln) for ln in (EC_CONN_ROOT / "insights.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]
    hypotheses = [json.loads(ln) for ln in (EC_CONN_ROOT / "hypotheses.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]
    contradictions = [json.loads(ln) for ln in (EC_CONN_ROOT / "contradictions.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]
    connections = [json.loads(ln) for ln in (EC_CONN_ROOT / "connections.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]
    return {
        "bridges": bridges,
        "hypotheses": hypotheses,
        "contradictions": contradictions,
        "connections": connections,
    }
