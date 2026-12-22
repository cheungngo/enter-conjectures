#!/usr/bin/env python3
"""
Programme 084D-R2 (v2.0.0) — Common Governance, Frozen 084C Backbone,
Layer-2 Pharmacological Anchors, Layer-3 Confounder Controls,
enter-genomics Wrappers & Public Data Helpers.
"""
from __future__ import annotations

import glob
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

# ---------------------------------------------------------------------------
# Path & enter-genomics bootstrap (portable, zero hardcoded paths required)
# ---------------------------------------------------------------------------
WORK_ROOT = Path(os.environ.get("EC2026_084D_ROOT", str(Path(tempfile.gettempdir()) / "p084d_work")))
CACHE_DIR = Path(os.environ.get("EC2026_084D_CACHE_DIR", str(WORK_ROOT / "cache")))
RESULTS_DIR = Path(os.environ.get("EC2026_084D_RESULTS_DIR", str(WORK_ROOT / "results/084D")))
FIGURES_DIR = RESULTS_DIR / "figures"
TABLES_DIR = RESULTS_DIR / "tables"
ENTER_GENOMICS_DIR = Path(
    os.environ.get("EC2026_ENTER_GENOMICS_DIR", str(WORK_ROOT / "repos/enter-genomics"))
)
ENTER_CONJECTURES_DIR = Path(
    os.environ.get("EC2026_ENTER_CONJECTURES_DIR", str(WORK_ROOT / "repos/enter-conjectures"))
)

for _p in [str(ENTER_GENOMICS_DIR / "packages/cgr-enter"), str(ENTER_GENOMICS_DIR / "src")]:
    if os.path.isdir(_p) and _p not in sys.path:
        sys.path.insert(0, _p)
for _p in sorted(glob.glob(str(ENTER_GENOMICS_DIR / "packages/*/src"))):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import enter_core  # noqa: E402
import enter_coloc  # noqa: E402
import enter_twas  # noqa: E402
import enter_cell  # noqa: E402
import enter_spatial  # noqa: E402
import enter_mr  # noqa: E402
import cgr_enter  # noqa: E402

# ---------------------------------------------------------------------------
# Governance Constants (ENTER-SIS 4.4)
# ---------------------------------------------------------------------------
SUITE_ID = "084D"
SUITE_REVISION = "084D-R2"
PROGRAMME_VERSION = "2.0.0"
GOVERNANCE_VERSION = "ENTER-SIS 4.4"

PUBLIC_DATA_ONLY = True
CONTROLLED_ACCESS_DATA = False
SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False
MISSING_AS_ZERO = False
BAR_INCREMENT = 0

RANDOM_SEED = 8404
BH_FDR_ALPHA = 0.05
N_PERMUTATIONS = 10000
CV_OUTER_FOLDS = 5
CV_INNER_FOLDS = 4

COMPARTMENT_QUARANTINE = True
PHENOTYPE_QUARANTINE = True
DIRECT_COMPOUND_QUARANTINE = True
ANCESTRY_QUARANTINE = True
TREATMENT_QUARANTINE = True
GERMLINE_SOMATIC_FIREWALL = True
STRICT_RFC8259_JSON = True
FINITE_ESTIMATE_GUARD = True

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

# ---------------------------------------------------------------------------
# Layer 1: Frozen 084C 24-Module Backbone (exact copy from suite_084c)
# ---------------------------------------------------------------------------
def _load_frozen_084c_modules() -> Dict[str, Dict[str, Any]]:
    c_src = ENTER_CONJECTURES_DIR / "src"
    if c_src.is_dir() and str(c_src) not in sys.path:
        sys.path.insert(0, str(c_src))
    from enter_conjectures.suite_084c.enter_084c_common import MODULES_24 as _M24
    return {k: {"name": v["name"], "genes": list(v["genes"])} for k, v in _M24.items()}


MODULES_24: Dict[str, Dict[str, Any]] = _load_frozen_084c_modules()
METABOLIC_MODULES = [f"M{i:02d}" for i in range(1, 10)]
MAINTENANCE_MODULES = [f"M{i:02d}" for i in range(10, 25)]

# ---------------------------------------------------------------------------
# Layer 2: Independent Pharmacological & Synapse-Ledger Anchors
# ---------------------------------------------------------------------------
PHARMACOLOGICAL_ANCHORS: Dict[str, List[str]] = {
    "Endocrine_ER_PR": ["ESR1", "ESR2", "PGR", "FOXA1", "GATA3"],
    "HER2_MAPK": ["ERBB2", "EGFR", "ERBB3", "MAPK1", "MAPK3"],
    "CDK4_6_RB": ["CDK4", "CDK6", "RB1", "CCNE1", "CCND1", "E2F1"],
    "DNA_Repair_PARP": ["BRCA1", "BRCA2", "BARD1", "PARP1", "PARP2", "ATR", "CHEK1"],
    "CCT_TRiC": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
    "Protein_Folding": ["HSP90AA1", "HSP90AB1", "HSPA5", "HSPA8", "HSF1"],
    "ER_Calcium": ["ATP2A2", "ATP2A3", "ITPR1", "ITPR2", "STIM1", "ORAI1"],
    "UPR_Stress": ["XBP1", "ERN1", "ATF6", "EIF2AK3", "DDIT3"],
    "NAD_Sirtuin": ["NAMPT", "NMNAT1", "SIRT3", "SIRT5", "SIRT6"],
    "Glutamatergic_CGR": ["GRIN1", "GRIN2A", "GRIN2B", "SLC1A2", "SLC1A3", "GLS", "GLUL"],
    "Chloride_CGR": ["SLC12A5", "SLC12A2", "WNK1", "STK39"],
    "Neuroimmune_CGR": ["CD40", "TREM2", "CX3CR1", "IL17A", "CCL2"],
    "Circadian_CGR": ["CLOCK", "ARNTL", "PER2", "CRY1", "NR1D1"],
}

# ---------------------------------------------------------------------------
# Layer 3: Confounder & Specificity Controls (Driver-Removal Discipline)
# ---------------------------------------------------------------------------
CONFOUNDER_MODULES: Dict[str, List[str]] = {
    "Proliferation": ["MKI67", "PCNA", "TOP2A", "BIRC5", "UBE2C", "AURKA", "CCNB1", "CDC20"],
    "Cell_Cycle": ["CDK1", "CCNB1", "CCNB2", "CDC20", "CCNA2", "PLK1"],
    "Epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1"],
    "Basal_Epithelial": ["KRT5", "KRT14", "KRT17", "TP63"],
    "Fibroblast_Stroma": ["COL1A1", "COL1A2", "DCN", "LUM", "FAP", "ACTA2"],
    "Immune_Infiltrate": ["PTPRC", "CD3D", "CD3E", "CD68", "CD8A", "MS4A1"],
    "Endothelial": ["PECAM1", "VWF", "CLDN5", "CDH5"],
    "Hypoxia": ["CA9", "VEGFA", "SLC2A1", "LDHA", "PGK1"],
    "NonCCT_Proteasome": ["PSMA1", "PSMA2", "PSMA3", "PSMB1", "PSMB2", "PSMB5"],
}

PAM50_CORE_GENES = {
    "ACTR3B", "ANLN", "BAG1", "BCL2", "BIRC5", "BLVRA", "CCNB1", "CCNE1", "CDC20", "CDC6",
    "CDH3", "CENPF", "CEP55", "CXXC5", "EGFR", "ERBB2", "ESR1", "EXO1", "FGFR4", "FOXA1",
    "FOXC1", "GPR160", "GRB7", "KIF2C", "KRT14", "KRT17", "KRT5", "MAPT", "MDM2", "MELK",
    "MIA", "MKI67", "MLPH", "MMP11", "MYBL2", "MYC", "NAT1", "NDC80", "NUF2", "ORC6",
    "PGR", "PHGDH", "PTTG1", "RRM2", "SFRP1", "SLC39A6", "TMEM45B", "TYMS", "UBE2C", "UBE2T",
}

# ---------------------------------------------------------------------------
# Strict RFC-8259 JSON, SHA-256 & Typed Missingness Witnesses
# ---------------------------------------------------------------------------
@dataclass
class BotMissWitness:
    code: str
    study_id: str
    context: str
    detail: str

    def to_dict(self) -> Dict[str, str]:
        return {
            "study_id": self.study_id,
            "bot_miss_token": f"bot_MISS[{self.code}]",
            "code": self.code,
            "context": self.context,
            "detail": self.detail,
        }


def sanitize_json_obj(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_json_obj(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json_obj(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        return None if (math.isnan(val) or math.isinf(val)) else val
    if isinstance(obj, (np.integer, int)) and not isinstance(obj, bool):
        return int(obj)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, Path):
        return str(obj)
    return obj


def write_json_strict(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json_obj(data)
    txt = json.dumps(clean, indent=2, allow_nan=False)
    path.write_text(txt, encoding="utf-8")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_dirs() -> None:
    for d in [CACHE_DIR, RESULTS_DIR, FIGURES_DIR, TABLES_DIR]:
        d.mkdir(parents=True, exist_ok=True)


def download_public_file(url: str, dest: Path, timeout: int = 120) -> Dict[str, Any]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return {
            "url": url,
            "path": str(dest),
            "bytes": dest.stat().st_size,
            "cached": True,
            "ok": True,
        }
    cmd = ["curl", "-sL", "--fail", "--max-time", str(timeout), "-A", USER_AGENT, "-o", str(dest), url]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not dest.exists() or dest.stat().st_size == 0:
        if dest.exists():
            dest.unlink(missing_ok=True)
        return {"url": url, "path": str(dest), "bytes": 0, "cached": False, "ok": False, "err": res.stderr[:240]}
    return {"url": url, "path": str(dest), "bytes": dest.stat().st_size, "cached": False, "ok": True}


# ---------------------------------------------------------------------------
# enter-genomics Statistical Wrappers
# ---------------------------------------------------------------------------
def bh_adjust(pvals: Sequence[float], alpha: float = BH_FDR_ALPHA) -> List[Optional[float]]:
    clean_idx = [i for i, p in enumerate(pvals) if p is not None and np.isfinite(p)]
    out: List[Optional[float]] = [None] * len(pvals)
    if not clean_idx:
        return out
    pv_objs = [enter_core.PValue.from_p(float(np.clip(pvals[i], 1e-300, 1.0))) for i in clean_idx]
    res = enter_core.adjust_pvalues(pv_objs, method=enter_core.AdjustMethod.BH, alpha=alpha)
    if getattr(res, "ok", False) and res.value is not None:
        adj = res.value.adjusted_pvalues
        for idx, q in zip(clean_idx, adj):
            out[idx] = float(q.p) if hasattr(q, "p") else float(q)
    else:
        # Fallback Benjamini-Hochberg if wrapper rejects edge input
        arr = np.array([float(np.clip(pvals[i], 1e-300, 1.0)) for i in clean_idx])
        order = np.argsort(arr)
        ranked = arr[order] * len(arr) / (np.arange(len(arr)) + 1.0)
        q_ord = np.minimum.accumulate(ranked[::-1])[::-1]
        q_ord = np.clip(q_ord, 0.0, 1.0)
        for pos, orig_i in enumerate(order):
            out[clean_idx[orig_i]] = float(q_ord[pos])
    return out


def cohen_d_se(x1: np.ndarray, x0: np.ndarray) -> Tuple[float, float, float]:
    a = np.asarray(x1, dtype=float)
    b = np.asarray(x0, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3:
        return (float("nan"), float("nan"), float("nan"))
    n1, n0 = len(a), len(b)
    v1, v0 = np.var(a, ddof=1), np.var(b, ddof=1)
    sp = math.sqrt(((n1 - 1) * v1 + (n0 - 1) * v0) / max(n1 + n0 - 2, 1))
    if sp <= 1e-12:
        return (float("nan"), float("nan"), float("nan"))
    d = float((np.mean(a) - np.mean(b)) / sp)
    se = math.sqrt((n1 + n0) / (n1 * n0) + (d * d) / (2.0 * (n1 + n0)))
    _, p = stats.ttest_ind(a, b, equal_var=False)
    return (d, se, float(p))


def pool_pm_hksj(effects: List[Tuple[float, float, int]]) -> Dict[str, Any]:
    """Random-effects Paule-Mandel HKSJ pooling via enter_core.pool_effects."""
    valid = [(e, s, n) for e, s, n in effects if np.isfinite(e) and np.isfinite(s) and s > 0 and n >= 5]
    if len(valid) < 2:
        if len(valid) == 1:
            e, s, n = valid[0]
            z = e / s
            p = float(2 * stats.norm.sf(abs(z)))
            return {"pooled": e, "se": s, "p": p, "i2": 0.0, "k": 1}
        return {"pooled": None, "se": None, "p": None, "i2": None, "k": 0}
    try:
        te_list = [
            enter_core.TypedEffect(
                estimate=float(e),
                se=float(s),
                n=int(n),
                effect_type=enter_core.EffectType.STANDARDIZED_MEAN_DIFF,
            )
            for e, s, n in valid
        ]
        res = enter_core.pool_effects(te_list, model=enter_core.PoolModel.RE_PM_HKSJ, min_study_n=5)
        if getattr(res, "ok", False) and res.value is not None:
            out = res.value
            return {
                "pooled": float(out.estimate),
                "se": float(out.se),
                "p": float(out.p_value.p if hasattr(out.p_value, "p") else out.p_value),
                "i2": float(getattr(out, "i_squared", 0.0) or 0.0),
                "k": len(valid),
                "engine": "enter_core.pool_effects(RE_PM_HKSJ)",
            }
    except Exception:
        pass
    # DerSimonian-Laird / PM fallback if TypedEffect enum differs
    ys = np.array([e for e, _, _ in valid], dtype=float)
    vs = np.array([s * s for _, s, _ in valid], dtype=float)
    w = 1.0 / vs
    mu_fe = np.sum(w * ys) / np.sum(w)
    Q = float(np.sum(w * (ys - mu_fe) ** 2))
    df = len(valid) - 1
    c = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - df) / max(c, 1e-12))
    wr = 1.0 / (vs + tau2)
    mu_re = float(np.sum(wr * ys) / np.sum(wr))
    se_re = float(math.sqrt(1.0 / np.sum(wr)))
    i2 = max(0.0, (Q - df) / max(Q, 1e-12)) * 100.0 if Q > 0 else 0.0
    p = float(2 * stats.norm.sf(abs(mu_re / max(se_re, 1e-12))))
    return {"pooled": mu_re, "se": se_re, "p": p, "i2": i2, "k": len(valid), "engine": "DL_fallback"}


def score_modules_z(expr_genes_by_samples: pd.DataFrame, modules: Dict[str, Any], exclude_genes: Optional[set] = None) -> pd.DataFrame:
    """Row-z-score each gene across samples, then average per module (samples x modules)."""
    if expr_genes_by_samples.empty:
        return pd.DataFrame()
    mat = expr_genes_by_samples.copy()
    mat.index = mat.index.astype(str).str.upper()
    if mat.index.duplicated().any():
        mat = mat.groupby(level=0).mean()
    # Row-wise z-score
    mu = mat.mean(axis=1)
    sd = mat.std(axis=1, ddof=1).replace(0, np.nan)
    zmat = mat.sub(mu, axis=0).div(sd, axis=0)
    scores = {}
    for mid, spec in modules.items():
        glist = spec["genes"] if isinstance(spec, dict) else list(spec)
        if exclude_genes:
            glist = [g for g in glist if g.upper() not in exclude_genes]
        present = [g.upper() for g in glist if g.upper() in zmat.index]
        if len(present) >= 2:
            scores[mid] = zmat.loc[present].mean(axis=0)
        elif len(present) == 1:
            scores[mid] = zmat.loc[present[0]]
        else:
            scores[mid] = pd.Series(np.nan, index=zmat.columns)
    return pd.DataFrame(scores, index=zmat.columns)


def get_enter_genomics_versions() -> Dict[str, str]:
    return {
        "enter_core": getattr(enter_core, "__version__", "unknown"),
        "enter_coloc": getattr(enter_coloc, "__version__", "unknown"),
        "enter_twas": getattr(enter_twas, "__version__", "unknown"),
        "enter_cell": getattr(enter_cell, "__version__", "unknown"),
        "enter_spatial": getattr(enter_spatial, "__version__", "unknown"),
        "enter_mr": getattr(enter_mr, "__version__", "unknown"),
        "cgr_enter": getattr(cgr_enter, "__version__", "unknown"),
    }
