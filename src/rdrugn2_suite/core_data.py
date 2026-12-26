#!/usr/bin/env python3
"""
Core Data Loaders, 11-Package cheungngo/enter-genomics Wiring, and Strict RFC-8259
Serialization for Programme EC-2026 Suite rDrugN_R2 (Studies rDrugN021-rDrugN028).

Invariants enforced:
- PUBLIC_DATA_ONLY = True
- MISSING_AS_ZERO = False
- BAR_INCREMENT = 0
- Zero silent missing-to-zero coercions; runtime invariants checked via explicit exceptions (python -O safe).
"""
from __future__ import annotations

import dataclasses
import enum
import gzip
import hashlib
import json
import math
import os
import re
import sys
import tempfile
import zipfile
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd
from scipy import stats
from scipy.io import mmread


def resolve_suite_paths() -> Dict[str, Path]:
    tmp_root = Path(tempfile.gettempdir())
    cwd = Path.cwd()
    pkg_work = Path(__file__).resolve().parents[3]
    for cand in (cwd / "enter-genomics", cwd.parent / "enter-genomics", pkg_work / "enter-genomics", tmp_root / "rdrugn_stage" / "enter-genomics"):
        if cand.exists():
            eg_default = cand
            break
    else:
        eg_default = cwd / "enter-genomics"
    ec_default = tmp_root / "enter-conjectures"
    cache_default = tmp_root / "rdrugn2_cache"
    out_default = cwd if cwd.name == "rDrugN_R2_Results" else (cwd / "rDrugN_R2_Results" if (cwd / "rDrugN_R2_Results").exists() else pkg_work / "rDrugN_R2_Results")
    for dl_cand in (cwd.parent / "downloads", cwd.parent.parent / "downloads", pkg_work.parent / "downloads", cwd / "downloads"):
        if dl_cand.exists():
            dl_default = dl_cand
            break
    else:
        dl_default = cwd / "downloads"
    r1_default = tmp_root / "rDrugN_R1" / "rDrugN_R1_Results"
    return {
        "eg_root": Path(os.environ.get("ENTER_GENOMICS_ROOT", str(eg_default))),
        "ec_root": Path(os.environ.get("ENTER_CONJECTURES_ROOT", str(ec_default))),
        "cache_dir": Path(os.environ.get("RDRUGN2_CACHE_DIR", str(cache_default))),
        "out_dir": Path(os.environ.get("RDRUGN2_OUT_DIR", str(out_default))),
        "dl_dir": Path(os.environ.get("RDRUGN2_REF_DIR", str(dl_default))),
        "r1_dir": Path(os.environ.get("RDRUGN1_DIR", str(r1_default))),
    }


def wire_all_11_enter_genomics(eg_root: Optional[Path] = None) -> Dict[str, Any]:
    root = eg_root if eg_root is not None else resolve_suite_paths()["eg_root"]
    if not root.exists():
        raise FileNotFoundError(f"enter-genomics root not found at {root}")
    root_src = root / "src"
    if root_src.exists() and str(root_src) not in sys.path:
        sys.path.insert(0, str(root_src))
    pkgs_dir = root / "packages"
    if pkgs_dir.exists():
        for pkg in sorted(pkgs_dir.iterdir()):
            target = (pkg / "src") if (pkg / "src").exists() else pkg
            if str(target) not in sys.path:
                sys.path.insert(0, str(target))

    import enter_core
    import cgr_enter
    import cgr_enter.empirical_geometry
    import cgr_enter.empirical_perturbation
    import cgr_enter.governance
    import enter_cell
    import enter_spatial
    import enter_coloc
    import enter_coloc.api_v3
    import enter_coloc.pipeline
    import enter_mr
    import enter_mr.classical
    import enter_mr.contracts
    import enter_mr.identification
    import enter_mr.instruments
    import enter_twas
    import enter_ldsc
    import enter_magma
    import enter_fmap
    import enter_prs
    import enter_genomics.contracts.shield.prediction

    loaded = {
        "enter_core": enter_core,
        "cgr_enter": cgr_enter,
        "enter_cell": enter_cell,
        "enter_spatial": enter_spatial,
        "enter_coloc": enter_coloc,
        "enter_mr": enter_mr,
        "enter_twas": enter_twas,
        "enter_ldsc": enter_ldsc,
        "enter_magma": enter_magma,
        "enter_fmap": enter_fmap,
        "enter_prs": enter_prs,
    }
    for pname, pmod in loaded.items():
        bi = getattr(pmod, "BAR_INCREMENT", None)
        if bi != 0:
            raise RuntimeError(f"ENTER-SIS BAR_INCREMENT invariant violated in {pname}: {bi}")
    return loaded


def unwrap_strict(x: Any) -> Any:
    """Unwrap enter-genomics Lifted/PValue/Result/Enum/numpy types cleanly without silent missing->zero coercion."""
    if x is None:
        return None
    if isinstance(x, bool):
        return bool(x)
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        fv = float(x)
        if not math.isfinite(fv):
            return None
        return fv
    if isinstance(x, str):
        return x
    if isinstance(x, enum.Enum):
        return unwrap_strict(x.value)
    tname = type(x).__name__
    if tname == "PValue" and hasattr(x, "p"):
        return unwrap_strict(x.p)
    if hasattr(x, "is_missing") and getattr(x, "is_missing") is True:
        reason = getattr(x, "reason", None)
        if reason is None:
            reason = getattr(x, "reasons", None)
        r_txt = str(unwrap_strict(reason)) if reason is not None else "MISSING"
        return f"bot_MISS[{r_txt}]"
    if hasattr(x, "_value"):
        return unwrap_strict(getattr(x, "_value"))
    if tname in {"Lifted", "ColocLifted", "LiftedValue"} and hasattr(x, "value"):
        return unwrap_strict(getattr(x, "value"))
    if tname == "MissingSentinel":
        reason = getattr(x, "reason", None)
        return f"bot_MISS[{unwrap_strict(reason) if reason is not None else 'NOT_EVALUATED'}]"
    if dataclasses.is_dataclass(x) and not isinstance(x, type):
        return {f.name: unwrap_strict(getattr(x, f.name)) for f in dataclasses.fields(x)}
    if isinstance(x, Mapping):
        return {str(k): unwrap_strict(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, set, frozenset)):
        return [unwrap_strict(v) for v in x]
    if isinstance(x, np.ndarray):
        return [unwrap_strict(v) for v in x.tolist()]
    return str(x)


def save_strict_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cleaned = unwrap_strict(payload)
    serialized = json.dumps(cleaned, indent=2, allow_nan=False)
    path.write_text(serialized + "\n", encoding="utf-8")


def save_clean_csv(path: Path, df: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    out = df.copy()
    for col in out.columns:
        if out[col].dtype == object:
            out[col] = out[col].map(lambda v: unwrap_strict(v) if v is not None else "")
        elif pd.api.types.is_float_dtype(out[col]):
            out[col] = out[col].replace([np.inf, -np.inf], np.nan)
    out.to_csv(path, index=False)


def bh_adjust(pvals: Sequence[float], eg: Dict[str, Any]) -> List[float]:
    ec = eg["enter_core"]
    clean = [min(max(float(p) if (p is not None and math.isfinite(float(p))) else 1.0, 1e-300), 1.0) for p in pvals]
    if not clean:
        return []
    p_objs = [ec.PValue.from_p(p) for p in clean]
    adj = ec.adjust_pvalues(p_objs, method=ec.AdjustMethod.BH, alpha=0.05)
    return [float(pv.p) for pv in adj.value.adjusted]


def acat_combine(pvals: Sequence[float], eg: Dict[str, Any]) -> Tuple[float, str]:
    emagma = eg["enter_magma"]
    clean = [min(max(float(p), 1e-300), 0.9999) for p in pvals if p is not None and math.isfinite(float(p)) and float(p) > 0.0]
    if not clean:
        return 1.0, "EMPTY_PVAL_SET"
    val_lifted, wit = emagma.acat_array_with_witness(clean)
    val = unwrap_strict(val_lifted)
    p_out = float(val) if isinstance(val, (int, float)) else 1.0
    return p_out, str(wit.output_digest)


def partial_pearson(x: np.ndarray, y: np.ndarray, covars: Optional[np.ndarray] = None) -> Tuple[float, float, int]:
    mask = np.isfinite(x) & np.isfinite(y)
    if covars is not None:
        if covars.ndim == 1:
            covars = covars[:, None]
        mask = mask & np.all(np.isfinite(covars), axis=1)
    xv = x[mask].astype(np.float64)
    yv = y[mask].astype(np.float64)
    n = int(len(xv))
    if n < 6 or float(np.std(xv)) < 1e-9 or float(np.std(yv)) < 1e-9:
        return float("nan"), 1.0, n
    k_cov = 0
    if covars is not None and covars.shape[1] > 0:
        C = np.column_stack([np.ones(n), covars[mask].astype(np.float64)])
        bx, _, _, _ = np.linalg.lstsq(C, xv, rcond=None)
        by, _, _, _ = np.linalg.lstsq(C, yv, rcond=None)
        xv = xv - C @ bx
        yv = yv - C @ by
        k_cov = int(covars.shape[1])
    dof = n - 2 - k_cov
    if dof <= 2 or float(np.std(xv)) < 1e-9 or float(np.std(yv)) < 1e-9:
        return float("nan"), 1.0, n
    r = float(np.corrcoef(xv, yv)[0, 1])
    r = max(min(r, 0.999999), -0.999999)
    t_val = r * math.sqrt(dof / max(1.0 - r * r, 1e-12))
    pval = float(2.0 * stats.t.sf(abs(t_val), df=dof))
    return r, pval, n


def module_zscore(expr_df: pd.DataFrame, genes: Iterable[str]) -> Tuple[np.ndarray, List[str]]:
    present = [g for g in genes if g in expr_df.index]
    if not present:
        return np.full(expr_df.shape[1], np.nan, dtype=np.float64), []
    sub = expr_df.loc[present].values.astype(np.float64)
    mu = np.nanmean(sub, axis=1, keepdims=True)
    sd = np.nanstd(sub, axis=1, keepdims=True)
    sd_safe = np.where(sd > 1e-8, sd, np.nan)
    z = (sub - mu) / sd_safe
    return np.nanmean(z, axis=0), present


class LiveDataStore:
    """Unified read-only cache loader for all staged live public datasets across rDrugN021-rDrugN028."""

    def __init__(self, paths: Optional[Dict[str, Path]] = None):
        self.paths = paths if paths is not None else resolve_suite_paths()
        self.cache = self.paths["cache_dir"]
        self.dl = self.paths["dl_dir"]
        self.r1 = self.paths["r1_dir"]
        self._memo: Dict[str, Any] = {}

    def coords(self) -> Dict[str, Any]:
        if "coords" not in self._memo:
            self._memo["coords"] = json.loads((self.cache / "meta" / "ensembl_gene_coords.json").read_text())
        return self._memo["coords"]

    def full_ensg_to_symbol(self) -> Dict[str, str]:
        if "e2s_full" in self._memo:
            return self._memo["e2s_full"]
        c38 = self.coords()["GRCh38"]
        e2s = {v["ensembl_id"]: k.upper() for k, v in c38.items()}
        feat_p = self.cache / "visium" / "raw_sec1" / "GSM9223405_Br2719-V12F14-053_A1_features.tsv.gz"
        if feat_p.exists():
            fdf = pd.read_csv(feat_p, sep="\t", header=None)
            for eid, sym in zip(fdf[0].astype(str), fdf[1].astype(str)):
                ec = eid.split(".")[0].strip().upper()
                sc = sym.strip().upper()
                if ec.startswith("ENSG0") and sc and ec not in e2s:
                    e2s[ec] = sc
        self._memo["e2s_full"] = e2s
        return e2s

    def eqtl_df(self) -> pd.DataFrame:
        if "eqtl" not in self._memo:
            self._memo["eqtl"] = pd.read_parquet(self.cache / "eqtl" / "ebi_eqtl_r8_multitissue_cis.parquet")
        return self._memo["eqtl"]

    def gwas_b38_df(self) -> pd.DataFrame:
        if "gwas_b38" not in self._memo:
            self._memo["gwas_b38"] = pd.read_parquet(self.cache / "gwas" / "gwas_b38_cis_slices.parquet")
        return self._memo["gwas_b38"]

    def panukbb_df(self) -> pd.DataFrame:
        if "pukb" not in self._memo:
            self._memo["pukb"] = pd.read_parquet(self.cache / "gwas" / "panukbb_multiancestry_cis_slices.parquet")
        return self._memo["pukb"]

    def parse_gpl_annot(self, gpl_id: str) -> Dict[str, str]:
        key = f"gpl_{gpl_id}"
        if key in self._memo:
            return self._memo[key]
        p = self.cache / "geo" / f"{gpl_id}.annot.gz"
        p2s: Dict[str, str] = {}
        with gzip.open(p, "rt", errors="replace") as f:
            in_tbl = False
            id_col, sym_col = 0, -1
            for line in f:
                if line.startswith("!platform_table_begin"):
                    in_tbl = True
                    hdr = [h.strip().lower() for h in f.readline().rstrip("\r\n").split("\t")]
                    id_col = hdr.index("id") if "id" in hdr else 0
                    for idx_h, h in enumerate(hdr):
                        if h in {"gene symbol", "symbol"}:
                            sym_col = idx_h
                            break
                    continue
                if line.startswith("!platform_table_end"):
                    break
                if in_tbl and sym_col >= 0:
                    toks = line.rstrip("\r\n").split("\t")
                    if len(toks) <= max(id_col, sym_col):
                        continue
                    pid = toks[id_col].strip().strip('"')
                    raw = toks[sym_col].strip().strip('"')
                    if not raw or raw in {"---", "NA"}:
                        continue
                    sym = raw.split("///")[0].strip().upper()
                    if sym and re.match(r"^[A-Z0-9-]+$", sym):
                        p2s[pid] = sym
        self._memo[key] = p2s
        return p2s

    def load_series_matrix(self, matrix_gz_name: str, gpl_id: Optional[str] = None) -> Tuple[pd.DataFrame, pd.DataFrame]:
        key = f"sm_{matrix_gz_name}_{gpl_id}"
        if key in self._memo:
            return self._memo[key]
        p = self.cache / "geo" / matrix_gz_name
        p2s = self.parse_gpl_annot(gpl_id) if gpl_id is not None else {}
        meta_lines: Dict[str, List[str]] = {}
        sample_ids: List[str] = []
        expr_best: Dict[str, Tuple[float, np.ndarray]] = {}

        with gzip.open(p, "rt", errors="replace") as f:
            in_tbl = False
            for line in f:
                if line.startswith("!Sample_"):
                    toks = [t.strip().strip('"') for t in line.rstrip("\r\n").split("\t")]
                    k = toks[0][1:]
                    if k in meta_lines:
                        idx_s = sum(1 for mk in meta_lines if mk.startswith(k))
                        k = f"{k}_{idx_s}"
                    meta_lines[k] = toks[1:]
                elif line.startswith("!series_matrix_table_begin"):
                    in_tbl = True
                    hdr = [t.strip().strip('"') for t in f.readline().rstrip("\r\n").split("\t")]
                    sample_ids = hdr[1:]
                elif line.startswith("!series_matrix_table_end"):
                    break
                elif in_tbl and gpl_id is not None and sample_ids:
                    toks = line.rstrip("\r\n").split("\t")
                    if len(toks) < len(sample_ids) + 1:
                        continue
                    pid = toks[0].strip().strip('"')
                    sym = p2s.get(pid)
                    if not sym:
                        continue
                    vals = [float(x) if x and x not in {"NA", "null", "NaN"} else np.nan for x in toks[1:len(sample_ids) + 1]]
                    arr = np.array(vals, dtype=np.float64)
                    if float(np.isnan(arr).mean()) > 0.4:
                        continue
                    v = float(np.nanvar(arr))
                    if sym not in expr_best or v > expr_best[sym][0]:
                        expr_best[sym] = (v, arr)

        n_s = len(sample_ids)
        if n_s == 0:
            for vals in meta_lines.values():
                if len(vals) > n_s:
                    n_s = len(vals)
        if not sample_ids and "Sample_geo_accession" in meta_lines:
            sample_ids = meta_lines["Sample_geo_accession"]

        m_rows = []
        for i in range(n_s):
            rec: Dict[str, Any] = {"gsm": sample_ids[i] if i < len(sample_ids) else f"S{i}"}
            chars = []
            for k, vals in meta_lines.items():
                if i < len(vals):
                    if "characteristics" in k:
                        chars.append(vals[i])
                        if ":" in vals[i]:
                            ck, cv = vals[i].split(":", 1)
                            rec[ck.strip().lower().replace(" ", "_")] = cv.strip()
                    elif k in {"Sample_title", "Sample_source_name_ch1", "Sample_description"}:
                        rec[k] = vals[i]
            rec["characteristics"] = " | ".join(chars)
            m_rows.append(rec)
        meta_df = pd.DataFrame(m_rows)

        if expr_best:
            genes = sorted(expr_best.keys())
            mat = np.vstack([expr_best[g][1] for g in genes])
            fin = mat[np.isfinite(mat)]
            if len(fin) > 0 and float(np.percentile(fin, 95)) > 50.0:
                mat = np.log2(np.maximum(mat, 0.0) + 1.0)
            expr_df = pd.DataFrame(mat, index=genes, columns=sample_ids)
        else:
            expr_df = pd.DataFrame()
        self._memo[key] = (meta_df, expr_df)
        return meta_df, expr_df

    def load_gse80655(self) -> Tuple[pd.DataFrame, pd.DataFrame]:
        if "gse80655" in self._memo:
            return self._memo["gse80655"]
        meta_sm, _ = self.load_series_matrix("GSE80655_series_matrix.txt.gz", None)
        cnt_p = self.cache / "geo" / "GSE80655_counts.txt.gz"
        raw = pd.read_csv(cnt_p, sep="\t", index_col=0)
        e2s = self.full_ensg_to_symbol()
        idx_clean = [str(x).split(".")[0].upper() for x in raw.index]
        mapped = [e2s[x] if x in e2s else (x if not x.startswith("ENSG0") else "") for x in idx_clean]
        keep_mask = [m != "" for m in mapped]
        sub = raw.loc[keep_mask].copy()
        sub.index = [m for m in mapped if m != ""]
        num_cols = [c for c in sub.columns if pd.api.types.is_numeric_dtype(sub[c])]
        sub = sub[num_cols].groupby(level=0).sum()
        lib = np.maximum(sub.sum(axis=0).values.astype(np.float64), 1.0)
        lcpm = pd.DataFrame(
            np.log2(sub.values.astype(np.float64) * (1e6 / lib[None, :]) + 1.0),
            index=sub.index,
            columns=num_cols,
        )
        title_to_meta: Dict[str, Dict[str, Any]] = {}
        for _, r in meta_sm.iterrows():
            for field in ["Sample_title", "Sample_description", "gsm"]:
                val = str(r.get(field, "")).strip()
                if val:
                    title_to_meta[val] = dict(r)
                    for tok in re.split(r"[\s_|;,-]+", val):
                        if tok.startswith("SL") and len(tok) >= 5:
                            title_to_meta[tok] = dict(r)
        aligned_meta = []
        for col in num_cols:
            c_clean = str(col).strip()
            rec = dict(title_to_meta.get(c_clean, {}))
            rec["sample_col"] = c_clean
            chars = str(rec.get("characteristics", "")) + " " + str(rec.get("Sample_title", "")) + " " + str(rec.get("Sample_source_name_ch1", ""))
            reg = "UNKNOWN"
            for rcand, rnorm in [("DLPFC", "DLPFC"), ("dorsolateral", "DLPFC"), ("AnCg", "AnCg"), ("anterior cingulate", "AnCg"), ("nAcc", "nAcc"), ("nucleus accumbens", "nAcc")]:
                if rcand.lower() in chars.lower():
                    reg = rnorm
                    break
            dx = "Control"
            for dcand, dnorm in [("major depression", "MDD"), ("MDD", "MDD"), ("MD", "MDD"), ("bipolar", "BD"), ("BP", "BD"), ("schizophrenia", "SCZ"), ("SZ", "SCZ"), ("control", "Control")]:
                if re.search(rf"\b{re.escape(dcand)}\b", chars, flags=re.IGNORECASE):
                    dx = dnorm
                    break
            donor = str(rec.get("subject_id") or rec.get("individual") or rec.get("subject") or rec.get("brain_id") or c_clean)
            m_sub = re.search(r"(?:subject|donor|individual|id)[:=\s_]*([A-Za-z0-9-]+)", chars, flags=re.IGNORECASE)
            if m_sub and donor == c_clean:
                donor = m_sub.group(1)
            rec["region"] = reg
            rec["diagnosis"] = dx
            rec["donor_id"] = donor
            aligned_meta.append(rec)
        self._memo["gse80655"] = (pd.DataFrame(aligned_meta), lcpm)
        return self._memo["gse80655"]

    def load_gmt(self, fname: str) -> Dict[str, Set[str]]:
        key = f"gmt_{fname}"
        if key in self._memo:
            return self._memo[key]
        p = self.cache / "libs" / fname
        out: Dict[str, Set[str]] = {}
        with open(p, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                toks = line.rstrip("\r\n").split("\t")
                if len(toks) < 3:
                    continue
                term = toks[0].strip()
                genes = {g.split(",")[0].strip().upper() for g in toks[2:] if g.strip()}
                if genes:
                    out[term] = genes
        self._memo[key] = out
        return out

    def load_visium_br2719(self, extra_genes: Optional[Set[str]] = None) -> Tuple[pd.DataFrame, pd.DataFrame]:
        """Returns (spot_positions_df [N_spots x coords], spot_lognorm_df [genes x N_spots])."""
        if "vis_br2719" in self._memo and extra_genes is None:
            return self._memo["vis_br2719"]
        sec_dir = self.cache / "visium" / "raw_sec1"
        with gzip.open(sec_dir / "GSM9223405_Br2719-V12F14-053_A1_matrix.mtx.gz", "rb") as f:
            mat = mmread(f).tocsr()
        feats = pd.read_csv(sec_dir / "GSM9223405_Br2719-V12F14-053_A1_features.tsv.gz", sep="\t", header=None)
        barcodes = pd.read_csv(sec_dir / "GSM9223405_Br2719-V12F14-053_A1_barcodes.tsv.gz", sep="\t", header=None)[0].astype(str).tolist()
        pos = pd.read_csv(sec_dir / "GSM9223405_Br2719-V12F14-053_A1-tissue_positions.csv.gz")
        pos = pos.rename(columns={pos.columns[0]: "barcode"})
        pos = pos[pos["in_tissue"] == 1].copy()
        bc_to_idx = {b: i for i, b in enumerate(barcodes)}
        pos["col_idx"] = [bc_to_idx[b] if b in bc_to_idx else -1 for b in pos["barcode"]]
        pos = pos[pos["col_idx"] >= 0].reset_index(drop=True)

        mat_in = mat[:, pos["col_idx"].values]
        lib_spot = np.maximum(np.asarray(mat_in.sum(axis=0)).ravel().astype(np.float64), 1.0)
        syms = feats[1].astype(str).str.upper().tolist()
        target_set = set(self.coords()["GRCh38"].keys())
        if extra_genes is not None:
            target_set = target_set | {g.upper() for g in extra_genes}
        gene_rows: Dict[str, np.ndarray] = {}
        for r_idx, sym in enumerate(syms):
            if sym in target_set:
                arr = np.asarray(mat_in[r_idx, :].todense()).ravel().astype(np.float64)
                lnorm = np.log1p(arr * (1e4 / lib_spot))
                if sym not in gene_rows:
                    gene_rows[sym] = lnorm
                else:
                    gene_rows[sym] = gene_rows[sym] + lnorm
        expr_spot = pd.DataFrame.from_dict(gene_rows, orient="index", columns=pos["barcode"].tolist())
        if extra_genes is None:
            self._memo["vis_br2719"] = (pos, expr_spot)
        return pos, expr_spot

    def load_pharmgkb(self) -> Tuple[pd.DataFrame, pd.DataFrame]:
        if "pgkb" in self._memo:
            return self._memo["pgkb"]
        with zipfile.ZipFile(self.cache / "pharmgkb" / "clinicalAnnotations.zip") as z1:
            ca = pd.read_csv(z1.open("clinical_annotations.tsv"), sep="\t", low_memory=False)
        with zipfile.ZipFile(self.cache / "pharmgkb" / "relationships.zip") as z2:
            rel = pd.read_csv(z2.open("relationships.tsv"), sep="\t", low_memory=False)
        self._memo["pgkb"] = (ca, rel)
        return ca, rel
