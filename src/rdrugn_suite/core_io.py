#!/usr/bin/env python3
"""
Core I/O, 10-Package cheungngo/enter-genomics Wiring, Strict RFC-8259 Serialization,
and Unified Live Public Cohort Parsers for Suite rDrugN (rDrugN000-rDrugN020).
Zero hardcoded container paths; resolves portable environment/temp directories cleanly.
"""
from __future__ import annotations

import csv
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
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd
from scipy import stats


def resolve_paths() -> Dict[str, Path]:
    tmp_root = Path(tempfile.gettempdir())
    eg_root = Path(os.environ.get("ENTER_GENOMICS_ROOT", str(tmp_root / "rdrugn_stage" / "enter-genomics-main")))
    ec_root = Path(os.environ.get("ENTER_CONJECTURES_ROOT", str(tmp_root / "rdrugn_stage" / "ec_connections")))
    cache_dir = Path(os.environ.get("RDRUGN_CACHE_DIR", str(tmp_root / "rdrugn_cache")))
    out_dir = Path(os.environ.get("RDRUGN_OUT_DIR", str(Path.cwd() / "rDrugN_R1_Results")))
    ref_dir = Path(os.environ.get("RDRUGN_REF_DIR", str(Path.cwd() / "downloads")))
    return {
        "eg_root": eg_root,
        "ec_root": ec_root,
        "cache_dir": cache_dir,
        "out_dir": out_dir,
        "ref_dir": ref_dir,
    }


def wire_enter_genomics(eg_root: Optional[Path] = None) -> Dict[str, Any]:
    root = eg_root or resolve_paths()["eg_root"]
    if (root / "src").exists() and str(root / "src") not in sys.path:
        sys.path.insert(0, str(root / "src"))
    if (root / "packages").exists():
        for pkg in sorted((root / "packages").iterdir()):
            target = (pkg / "src") if (pkg / "src").exists() else pkg
            if str(target) not in sys.path:
                sys.path.insert(0, str(target))

    import enter_core
    import cgr_enter
    import enter_cell
    import enter_cell.decomposition
    import enter_spatial
    import enter_coloc
    import enter_coloc.pipeline
    import enter_mr
    import enter_mr.classical
    import enter_mr.contracts
    import enter_twas
    import enter_ldsc
    import enter_magma
    import enter_fmap
    import enter_prs

    return {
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


def unwrap_val(x: Any) -> Any:
    """Recursively unwrap Lifted, PValue, Enum, numpy scalars, and replace non-finite floats with None or typed sentinels."""
    if x is None:
        return None
    if isinstance(x, bool):
        return bool(x)
    if isinstance(x, (np.bool_,)):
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
        return unwrap_val(x.value)
    # Handle enter_core PValue
    if type(x).__name__ == "PValue" and hasattr(x, "p"):
        return unwrap_val(x.p)
    # Handle Lifted wrappers across enter_core, enter_coloc, enter_ldsc, enter_magma
    if hasattr(x, "is_missing") and getattr(x, "is_missing") is True:
        reason = getattr(x, "reason", None) or getattr(x, "reasons", None) or "MISSING"
        return f"bot_MISS[{reason}]"
    if hasattr(x, "_value"):
        return unwrap_val(getattr(x, "_value"))
    if type(x).__name__ == "Lifted" and hasattr(x, "value"):
        return unwrap_val(getattr(x, "value"))
    if type(x).__name__ == "MissingSentinel":
        r = getattr(x, "reason", "NOT_EVALUATED")
        r_str = r.value if isinstance(r, enum.Enum) else str(r)
        return f"bot_MISS[{r_str}]"
    if dataclasses.is_dataclass(x) and not isinstance(x, type):
        return {f.name: unwrap_val(getattr(x, f.name)) for f in dataclasses.fields(x)}
    if isinstance(x, Mapping):
        return {str(k): unwrap_val(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, set, frozenset)):
        return [unwrap_val(v) for v in x]
    if isinstance(x, np.ndarray):
        return [unwrap_val(v) for v in x.tolist()]
    return str(x)


def write_strict_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cleaned = unwrap_val(payload)
    txt = json.dumps(cleaned, indent=2, allow_nan=False, sort_keys=False)
    path.write_text(txt + "\n", encoding="utf-8")


def write_clean_csv(path: Path, df: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    out = df.copy()
    for col in out.columns:
        if out[col].dtype == object:
            out[col] = out[col].map(lambda v: unwrap_val(v) if v is not None else "")
        elif pd.api.types.is_float_dtype(out[col]):
            out[col] = out[col].replace([np.inf, -np.inf], np.nan)
    out.to_csv(path, index=False)


def safe_bh_qvalues(pvals: Sequence[float], eg: Dict[str, Any]) -> List[float]:
    ec = eg["enter_core"]
    clean_p = [min(max(float(p) if (p is not None and math.isfinite(float(p))) else 1.0, 1e-300), 1.0) for p in pvals]
    if not clean_p:
        return []
    pv_objs = [ec.PValue.from_p(p) for p in clean_p]
    res = ec.adjust_pvalues(pv_objs, method=ec.AdjustMethod.BH, alpha=0.05)
    return [float(pv.p) for pv in res.value.adjusted]


def safe_acat_p(pvals: Sequence[float], eg: Dict[str, Any]) -> float:
    ec = eg["enter_core"]
    clean_p = [min(max(float(p), 1e-300), 0.999) for p in pvals if p is not None and math.isfinite(float(p)) and float(p) > 0]
    if not clean_p:
        return 1.0
    pv_objs = [ec.PValue.from_p(p) for p in clean_p]
    return float(ec.acat(pv_objs).value.pvalue.p)


def partial_corr(x: np.ndarray, y: np.ndarray, covars: Optional[np.ndarray] = None) -> Tuple[float, float]:
    mask = np.isfinite(x) & np.isfinite(y)
    if covars is not None:
        if covars.ndim == 1:
            covars = covars[:, None]
        mask = mask & np.all(np.isfinite(covars), axis=1)
    xv = x[mask].astype(np.float64)
    yv = y[mask].astype(np.float64)
    n = len(xv)
    if n < 5 or np.std(xv) < 1e-9 or np.std(yv) < 1e-9:
        return 0.0, 1.0
    df_adj = 0
    if covars is not None and covars.shape[1] > 0:
        C = np.column_stack([np.ones(n), covars[mask].astype(np.float64)])
        bx, _, _, _ = np.linalg.lstsq(C, xv, rcond=None)
        by, _, _, _ = np.linalg.lstsq(C, yv, rcond=None)
        xv = xv - C @ bx
        yv = yv - C @ by
        df_adj = covars.shape[1]
    if np.std(xv) < 1e-9 or np.std(yv) < 1e-9 or (n - 2 - df_adj) <= 1:
        return 0.0, 1.0
    r = float(np.corrcoef(xv, yv)[0, 1])
    r = max(min(r, 0.999999), -0.999999)
    dof = n - 2 - df_adj
    t_stat = r * math.sqrt(dof / max(1.0 - r * r, 1e-12))
    pval = float(2.0 * stats.t.sf(abs(t_stat), df=dof))
    return r, pval


def cohens_d(a: np.ndarray, b: np.ndarray) -> Tuple[float, float]:
    av = a[np.isfinite(a)].astype(np.float64)
    bv = b[np.isfinite(b)].astype(np.float64)
    if len(av) < 2 or len(bv) < 2:
        return 0.0, 1.0
    va = np.var(av, ddof=1)
    vb = np.var(bv, ddof=1)
    pooled = math.sqrt(((len(av) - 1) * va + (len(bv) - 1) * vb) / max(len(av) + len(bv) - 2, 1))
    d = float((np.mean(av) - np.mean(bv)) / max(pooled, 1e-9))
    _, p = stats.ttest_ind(av, bv, equal_var=False)
    return d, float(p) if math.isfinite(p) else 1.0


# ---------------------------------------------------------------------------
# Cached Cohort Loaders (Bulk RNA-seq & Affymetrix/HuGene Series Matrices)
# ---------------------------------------------------------------------------
class CohortStore:
    def __init__(self, cache_dir: Optional[Path] = None):
        self.cache_dir = cache_dir or resolve_paths()["cache_dir"]
        self.api_dir = self.cache_dir / "apis"
        self.bulk_dir = self.cache_dir / "geo_bulk"
        self.sc_dir = self.cache_dir / "sc_extracted"
        self.qtl_dir = self.cache_dir / "qtl_gwas"
        self._memo: Dict[str, Any] = {}

    def ontology(self) -> Dict[str, Any]:
        if "ont" not in self._memo:
            self._memo["ont"] = json.loads((self.api_dir / "rdrugn_ontology_ensembl.json").read_text())
        return self._memo["ont"]

    def ensg_to_sym(self) -> Dict[str, str]:
        if "e2s" not in self._memo:
            ont = self.ontology()
            m = {v["ensembl_id"]: k.upper() for k, v in ont["ensembl_grch38"].items()}
            gtex = pd.read_csv(self.api_dir / "gtex_v10_54tissue_targets.csv")
            for _, r in gtex.iterrows():
                m[str(r["ensembl_id"]).split(".")[0]] = str(r["gene_symbol"]).upper()
            neg = pd.read_csv(self.api_dir / "gtex_v10_500_brain_decile_controls.csv")
            for _, r in neg.iterrows():
                m[str(r["ensembl_id"]).split(".")[0]] = str(r["gene_symbol"]).upper()
            gpcr = pd.read_csv(self.api_dir / "gtex_v10_brain_gpcr_background.csv")
            for _, r in gpcr.iterrows():
                m[str(r["ensembl_id"]).split(".")[0]] = str(r["gene_symbol"]).upper()
            self._memo["e2s"] = m
        return self._memo["e2s"]

    def platform_probe_map(self, gpl_name: str) -> Dict[str, str]:
        key = f"gpl_{gpl_name}"
        if key in self._memo:
            return self._memo[key]
        p = self.bulk_dir / f"{gpl_name}.annot.gz"
        probe2sym: Dict[str, str] = {}
        if p.exists():
            with gzip.open(p, "rt", errors="replace") as f:
                in_tbl = False
                hdr = []
                id_col = 0
                sym_col = -1
                for line in f:
                    if line.startswith("!platform_table_begin"):
                        in_tbl = True
                        hdr = [h.strip().lower() for h in f.readline().rstrip("\r\n").split("\t")]
                        id_col = hdr.index("id") if "id" in hdr else 0
                        sym_col = next((i for i, h in enumerate(hdr) if "gene symbol" in h or h == "symbol"), -1)
                        if sym_col < 0:
                            sym_col = next((i for i, h in enumerate(hdr) if "gene_assignment" in h), -1)
                        continue
                    if line.startswith("!platform_table_end"):
                        break
                    if in_tbl and sym_col >= 0:
                        toks = line.rstrip("\r\n").split("\t")
                        if len(toks) <= max(id_col, sym_col):
                            continue
                        pid = toks[id_col].strip().strip('"')
                        raw_sym = toks[sym_col].strip().strip('"')
                        if not raw_sym or raw_sym in {"---", "NA"}:
                            continue
                        # Note: handle /// multi-gene probes (keep clean primary symbol; track C4A///C4B explicitly if needed)
                        if "///" in raw_sym and "//" not in raw_sym.replace("///", ""):
                            sym = raw_sym.split("///")[0].strip().upper()
                        elif "//" in raw_sym:
                            # GPL6244 gene_assignment: NM_... // SYMBOL // ...
                            segs = [s.strip() for s in raw_sym.split("//")]
                            sym = segs[1].upper() if len(segs) > 1 else ""
                        else:
                            sym = raw_sym.upper()
                        if sym and sym != "---" and re.match(r"^[A-Z0-9-]+$", sym):
                            probe2sym[pid] = sym
        self._memo[key] = probe2sym
        return probe2sym

    def load_series_matrix(self, fname: str, gpl_name: str, keep_genes: Optional[Set[str]] = None) -> Tuple[pd.DataFrame, pd.DataFrame]:
        """Returns (meta_df [samples x covariates], expr_df [genes x samples], log2-scaled)."""
        mkey = f"sm_{fname}"
        if mkey in self._memo:
            return self._memo[mkey]
        p = self.bulk_dir / fname
        p2s = self.platform_probe_map(gpl_name)
        meta_lines: Dict[str, List[str]] = {}
        expr_rows: Dict[str, Tuple[float, np.ndarray]] = {}
        sample_ids: List[str] = []

        with gzip.open(p, "rt", errors="replace") as f:
            in_tbl = False
            for line in f:
                if line.startswith("!Sample_"):
                    toks = [t.strip().strip('"') for t in line.rstrip("\r\n").split("\t")]
                    k = toks[0][1:]
                    if k in meta_lines:
                        k = f"{k}_{len([x for x in meta_lines if x.startswith(k)])}"
                    meta_lines[k] = toks[1:]
                elif line.startswith("!series_matrix_table_begin"):
                    in_tbl = True
                    hdr = [t.strip().strip('"') for t in f.readline().rstrip("\r\n").split("\t")]
                    sample_ids = hdr[1:]
                elif line.startswith("!series_matrix_table_end"):
                    break
                elif in_tbl:
                    toks = line.rstrip("\r\n").split("\t")
                    if len(toks) < len(sample_ids) + 1:
                        continue
                    pid = toks[0].strip().strip('"')
                    sym = p2s.get(pid)
                    if not sym or (keep_genes is not None and sym not in keep_genes):
                        continue
                    arr = np.array([float(x) if x and x not in {"NA", "null", "NaN"} else np.nan for x in toks[1:len(sample_ids) + 1]], dtype=np.float64)
                    if np.isnan(arr).mean() > 0.4:
                        continue
                    v = float(np.nanvar(arr))
                    if sym not in expr_rows or v > expr_rows[sym][0]:
                        expr_rows[sym] = (v, arr)

        # Build meta_df
        m_recs = []
        for i, gsm in enumerate(sample_ids):
            rec: Dict[str, Any] = {"gsm": gsm}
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
            m_recs.append(rec)
        meta_df = pd.DataFrame(m_recs)

        if expr_rows:
            genes = sorted(expr_rows.keys())
            mat = np.vstack([expr_rows[g][1] for g in genes])
            # Auto log2 transform if linear MAS5/RMA-linear (95th pct > 50)
            finite_vals = mat[np.isfinite(mat)]
            if len(finite_vals) > 0 and np.percentile(finite_vals, 95) > 50.0:
                mat = np.log2(np.maximum(mat, 0.0) + 1.0)
            expr_df = pd.DataFrame(mat, index=genes, columns=sample_ids)
        else:
            expr_df = pd.DataFrame(columns=sample_ids)

        self._memo[mkey] = (meta_df, expr_df)
        return meta_df, expr_df

    def load_gse80655(self) -> Tuple[pd.DataFrame, pd.DataFrame]:
        """N=281 human psychiatric brain RNA-seq across DLPFC, AnCg, and nAcc (SCZ, BPD, MDD, Control)."""
        if "gse80655" in self._memo:
            return self._memo["gse80655"]
        e2s = self.ensg_to_sym()
        # Parse series matrix metadata
        meta_lines: Dict[str, List[str]] = {}
        with gzip.open(self.bulk_dir / "GSE80655_series_matrix.txt.gz", "rt", errors="replace") as f:
            for line in f:
                if line.startswith("!Sample_"):
                    toks = [t.strip().strip('"') for t in line.rstrip("\r\n").split("\t")]
                    k = toks[0][1:]
                    if k in meta_lines:
                        k = f"{k}_{len([x for x in meta_lines if x.startswith(k)])}"
                    meta_lines[k] = toks[1:]
                elif line.startswith("!series_matrix_table_begin"):
                    break
        titles = meta_lines.get("Sample_title", [])
        sl_to_meta = {}
        for i, title in enumerate(titles):
            # Format: X1834_AnCg_C_SL31501
            parts = title.split("_")
            sl_id = parts[-1] if parts else title
            donor = parts[0] if len(parts) >= 4 else f"D{i}"
            reg_code = parts[1] if len(parts) >= 4 else ""
            dx_code = parts[2] if len(parts) >= 4 else ""
            dx_map = {"C": "Control", "S": "SCZ", "B": "BPD", "M": "MDD"}
            rec: Dict[str, Any] = {
                "sample_id": sl_id,
                "title": title,
                "donor_id": donor,
                "region": reg_code,
                "diagnosis": dx_map.get(dx_code, dx_code),
            }
            for k, vals in meta_lines.items():
                if "characteristics" in k and i < len(vals) and ":" in vals[i]:
                    ck, cv = vals[i].split(":", 1)
                    rec[ck.strip().lower().replace(" ", "_")] = cv.strip()
            sl_to_meta[sl_id] = rec

        # Stream counts matrix -> compute library sizes + log2(CPM + 1) for universe genes
        with gzip.open(self.bulk_dir / "GSE80655_expr.txt.gz", "rt", errors="replace") as f:
            hdr = f.readline().rstrip("\r\n").split("\t")
            sids = hdr[1:]
            n_s = len(sids)
            lib_totals = np.zeros(n_s, dtype=np.float64)
            kept: Dict[str, np.ndarray] = {}
            for line in f:
                toks = line.rstrip("\r\n").split("\t")
                if len(toks) != n_s + 1:
                    continue
                ensg = toks[0].split(".")[0]
                arr = np.fromiter((float(x) for x in toks[1:]), dtype=np.float64, count=n_s)
                lib_totals += arr
                sym = e2s.get(ensg)
                if sym:
                    kept[sym] = kept.get(sym, 0.0) + arr

        scale = 1e6 / np.maximum(lib_totals, 1.0)
        genes = sorted(kept.keys())
        mat = np.vstack([np.log2(kept[g] * scale + 1.0) for g in genes])
        expr_df = pd.DataFrame(mat, index=genes, columns=sids)
        meta_df = pd.DataFrame([sl_to_meta.get(s, {"sample_id": s, "donor_id": s, "region": "UNK", "diagnosis": "UNK"}) for s in sids])
        self._memo["gse80655"] = (meta_df, expr_df)
        return meta_df, expr_df


def compute_module_score(expr_df: pd.DataFrame, genes: Iterable[str]) -> Tuple[np.ndarray, int]:
    """Mean Z-scored expression across present genes in expr_df (genes x samples)."""
    present = [g.upper() for g in genes if g.upper() in expr_df.index]
    if not present:
        return np.full(expr_df.shape[1], np.nan), 0
    sub = expr_df.loc[present].values.astype(np.float64)
    means = np.nanmean(sub, axis=1, keepdims=True)
    stds = np.maximum(np.nanstd(sub, axis=1, keepdims=True), 1e-6)
    z = (sub - means) / stds
    return np.nanmean(z, axis=0), len(present)
