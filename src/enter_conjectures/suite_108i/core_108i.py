"""Core infrastructure for Suite 108I (ENTER-SIS 4.2 + enter-genomics v0.4.0 bridge).

Provides:
- Portable path resolution (ENTER_STUDIES_ROOT / Google Drive / local repo caches)
- Strict RFC 8259 JSON serialization (allow_nan=False, recursive NaN/Inf -> None)
- Explicit bot_MISS != 0.0 honesty witness ledger
- HTTP client with required User-Agent and HTTP 429 Retry-After backoff
- Direct wrappers around cheungngo/enter-genomics (enter_core, cgr_enter, enter_mr,
  enter_coloc, enter_cell, enter_spatial, enter_fmap, enter_prs)
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import tarfile
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import requests

# Direct imports from cheungngo/enter-genomics monorepo
import enter_core
from enter_core import (
    AdjustMethod,
    Compartment,
    DomainCone,
    Lifted,
    MissingReason,
    MolecularLayer,
    PValue,
    Polarity,
    PoolModel,
    Stage,
    TypedEffect,
    acat,
    adjust_pvalues,
    calibrated_deattenuated_r,
    compute_pairwise_coloc_lifted,
    efficacy_gated_pareto_frontier,
    leave_one_gene_out_jackknife,
    pool_effects,
    score_dual_backfire_reversal,
    simes,
)
import cgr_enter
from cgr_enter import (
    exact_donor_signflip_test,
    tost_equivalence_test,
    wild_cluster_bootstrap_paired,
)
import enter_mr
from enter_mr.classical import (
    anderson_rubin_test,
    fieller_confidence_set,
    ivw_estimate,
    wald_ratio,
)
import enter_cell
from enter_cell import (
    compute_gene_universe_certificate,
    donor_clustered_ols,
    paired_donor_contrast,
)
import enter_spatial
from enter_spatial import minimum_empirical_p
import enter_fmap
import enter_prs

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

GOVERNANCE_HEADER: Dict[str, Any] = {
    "suite": "108I",
    "target_release": "Molecular Resilience Atlas 8.0 (v8.0.0)",
    "governance_contract": "ENTER-SIS 4.2",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "DONOR_LEVEL_INFERENCE": True,
    "BAR_INCREMENT": 0,
    "BOT_MISS_NONZERO_RULE": True,
    "STRICT_RFC8259_JSON": True,
    "NEGATIVE_CONTROL_ANCHOR": "CCT/TRiC (A19)",
    "enter_genomics_versions": {
        "enter_core": getattr(enter_core, "__version__", "0.4.0"),
        "cgr_enter": getattr(cgr_enter, "__version__", "0.4.0"),
        "enter_mr": getattr(enter_mr, "__version__", "0.4.0"),
        "enter_cell": getattr(enter_cell, "__version__", "0.4.0"),
        "enter_spatial": getattr(enter_spatial, "__version__", "0.4.0"),
        "enter_prs": getattr(enter_prs, "__version__", "0.4.0"),
    },
}

# Frozen EC-2026 Priority Gene Modules (aligned with enter-conjectures 108B-108G & 083D)
EC2026_MODULES: Dict[str, List[str]] = {
    "A08_Nuclear_Lamina": ["LMNA", "LMNB1", "LMNB2", "EMD", "LBR", "TMPO", "SUN1", "SUN2", "SYNE1", "SYNE2"],
    "Nuclear_Pore": ["NUP93", "NUP153", "NUP107", "NUP160", "NUP205", "NUP133", "TPR", "RANBP2", "NUP98", "NUP62"],
    "A16_OXPHOS": ["NDUFS1", "NDUFV1", "NDUFA9", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "ATP5PO"],
    "ATP_Synthase": ["ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5F1D", "ATP5PB", "ATP5MC1", "ATP5PO", "ATP5PF"],
    "A22_SR_Calcium_SOCE": ["SRL", "STIM1", "ORAI1", "ATP2A1", "ATP2A2", "CASQ1", "CASQ2", "RYR1", "CACNA1S", "JPH1", "JPH2"],
    "A09_NAD_Balance": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NMRK1", "NMRK2", "CD38", "PARP1", "PARP2", "SIRT1", "SIRT3"],
    "A14_Hypusination": ["EIF5A", "EIF5A2", "DHPS", "DOHH", "ODC1", "SRM", "SMS", "AMD1"],
    "A19_CCT_TRiC_NegCtrl": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
    "A28a_Cell_Cycle_Arrest": ["CDKN1A", "CDKN2A", "CDKN2B", "TP53", "RB1", "BTG2", "GADD45A"],
    "A28b_SASP": ["IL6", "CXCL8", "CCL2", "MMP1", "MMP3", "SERPINE1", "IGFBP7", "GDF15", "TNFRSF1B", "ICAM1"],
    "A28c_DDR": ["ATM", "ATR", "CHEK1", "CHEK2", "H2AX", "TP53BP1", "MDC1"],
    "A28d_AntiApoptosis": ["BCL2", "BCL2L1", "BCL2L2", "MCL1", "BIRC2", "BIRC3"],
    "A28e_Chromatin_Loss": ["HMGB1", "HMGB2", "LMNB1", "CBX5", "SUV39H1", "EZH2"],
    "A25_Immune_Checkpoints": ["PDCD1", "LAG3", "CTLA4", "TIGIT", "HAVCR2", "NFKB1", "TCF7", "CD28", "TNF", "IFNG"],
    "A02_BER_DNA_Repair": ["OGG1", "APEX1", "PARP1", "XRCC1", "POLB", "LIG3", "UNG", "MUTYH", "NEIL1", "BRCA1", "BARD1", "BRCA2", "RAD51"],
    "A30_RNA_Splicing": ["SF3B1", "SRSF1", "SRSF2", "U2AF1", "U2AF2", "PRPF8", "SNRNP200", "HNRNPA1", "HNRNPK"],
    "GSH_Redox": ["GCLC", "GCLM", "GSS", "GSR", "GPX1", "GPX4", "TXNRD1", "NFE2L2", "SOD2", "CAT"],
}


@dataclass
class WorkspacePaths:
    """Portable path resolver supporting ENTER_STUDIES_ROOT, Colab Drive, and VM sandbox."""
    work_dir: Path
    out_dir: Path
    figures_dir: Path
    tables_dir: Path
    cache_dir: Path
    repo_conjectures: Path
    drive_downloads: Path
    drive_083d: Path

    @classmethod
    def discover(cls) -> "WorkspacePaths":
        env_root = os.environ.get("ENTER_STUDIES_ROOT")
        if env_root:
            base = Path(env_root)
            work = base / "108I_work"
            out = base / "results" / "108I"
            repo_conj = base / "repos" / "enter-conjectures"
            dl = base / "downloads"
            d083 = base / "drive_cache" / "083D"
        else:
            # Default VM / portable discovery
            here = Path(__file__).resolve().parent.parent
            work = here
            out = work / "results" / "108I"
            # Check sibling repos/enter-conjectures
            repo_conj = work.parent / "repos" / "enter-conjectures"
            if not repo_conj.exists():
                repo_conj = Path.cwd() / "enter-conjectures"
            # Walk up parents to locate downloads/ cleanly
            dl = work / "downloads"
            for anc in [work, *work.parents]:
                cand = anc / "downloads"
                if cand.exists():
                    dl = cand
                    break
            d083 = work / "drive_cache" / "083D"

        paths = cls(
            work_dir=work,
            out_dir=out,
            figures_dir=out / "figures",
            tables_dir=out / "tables",
            cache_dir=work / "http_cache",
            repo_conjectures=repo_conj,
            drive_downloads=dl,
            drive_083d=d083,
        )
        for d in (paths.out_dir, paths.figures_dir, paths.tables_dir, paths.cache_dir):
            d.mkdir(parents=True, exist_ok=True)
        return paths


def _enter_sanitize_json(obj: Any) -> Any:
    """Recursively sanitize NaN/Inf/numpy scalars for strict RFC 8259 JSON (allow_nan=False)."""
    if obj is None or isinstance(obj, (bool, str)):
        return obj
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, dict):
        return {str(k): _enter_sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [_enter_sanitize_json(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return [_enter_sanitize_json(v) for v in obj.tolist()]
    if hasattr(obj, "to_dict"):
        try:
            return _enter_sanitize_json(obj.to_dict())
        except Exception:
            pass
    return str(obj)


def write_strict_json(path: Path, payload: Any) -> Path:
    """Write strictly compliant RFC 8259 JSON (allow_nan=False)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = _enter_sanitize_json(payload)
    text = json.dumps(clean, indent=2, allow_nan=False, sort_keys=False)
    path.write_text(text + "\n", encoding="utf-8")
    return path


def _enter_safe_tar_extract(tar: tarfile.TarFile, dest: Path) -> None:
    """Python 3.14-safe tar extraction using filter='data' when available."""
    try:
        tar.extractall(path=dest, filter="data")
    except TypeError:
        tar.extractall(path=dest)


def make_bot_miss(
    study_id: str,
    code: str,
    reason: str,
    upstream_url: str = "",
    colab_resolution: str = "",
) -> Dict[str, Any]:
    """Create an explicit ENTER-SIS 4.2 bot_MISS != 0.0 honesty witness."""
    return {
        "study_id": study_id,
        "status": "bot_MISS",
        "code": code,
        "reason": reason,
        "zero_imputed": False,
        "upstream_url": upstream_url,
        "colab_resolution": colab_resolution,
    }


def http_get_json(
    url: str,
    params: Optional[Dict[str, Any]] = None,
    timeout: int = 20,
    max_retries: int = 3,
    cache_path: Optional[Path] = None,
) -> Tuple[Optional[Any], Optional[str]]:
    """HTTP GET JSON with required User-Agent, HTTP 429 Retry-After backoff, and optional disk cache."""
    if cache_path and cache_path.exists():
        try:
            return json.loads(cache_path.read_text(encoding="utf-8")), None
        except Exception:
            pass
    headers = {"User-Agent": USER_AGENT, "Accept": "application/json"}
    last_err = None
    for attempt in range(max_retries):
        try:
            resp = requests.get(url, params=params, headers=headers, timeout=timeout)
            if resp.status_code == 429:
                wait = float(resp.headers.get("Retry-After", 1.5 * (attempt + 1)))
                time.sleep(min(wait, 8.0))
                continue
            if resp.status_code == 200:
                data = resp.json()
                if cache_path:
                    write_strict_json(cache_path, data)
                return data, None
            last_err = f"HTTP_{resp.status_code}"
            if resp.status_code in (400, 403, 404):
                break
        except Exception as exc:
            last_err = f"{type(exc).__name__}:{str(exc)[:120]}"
        time.sleep(0.6 * (attempt + 1))
    return None, last_err


def http_get_text(
    url: str,
    timeout: int = 25,
    max_retries: int = 3,
    cache_path: Optional[Path] = None,
) -> Tuple[Optional[str], Optional[str]]:
    """HTTP GET text with required User-Agent and disk cache."""
    if cache_path and cache_path.exists():
        try:
            return cache_path.read_text(encoding="utf-8", errors="replace"), None
        except Exception:
            pass
    headers = {"User-Agent": USER_AGENT}
    last_err = None
    for attempt in range(max_retries):
        try:
            resp = requests.get(url, headers=headers, timeout=timeout)
            if resp.status_code == 429:
                wait = float(resp.headers.get("Retry-After", 1.5 * (attempt + 1)))
                time.sleep(min(wait, 8.0))
                continue
            if resp.status_code == 200:
                txt = resp.text
                if cache_path:
                    cache_path.parent.mkdir(parents=True, exist_ok=True)
                    cache_path.write_text(txt, encoding="utf-8")
                return txt, None
            last_err = f"HTTP_{resp.status_code}"
            if resp.status_code in (400, 403, 404):
                break
        except Exception as exc:
            last_err = f"{type(exc).__name__}:{str(exc)[:120]}"
        time.sleep(0.6 * (attempt + 1))
    return None, last_err


def _pv_to_float(pv: Any) -> float:
    if hasattr(pv, "logp"):
        return float(math.exp(pv.logp))
    return float(pv)


def safe_enter_bh_fdr(pvals: Sequence[float]) -> List[Optional[float]]:
    """Run enter_core.adjust_pvalues (BH-FDR) cleanly over finite p-values."""
    idx_valid = [i for i, p in enumerate(pvals) if p is not None and np.isfinite(p)]
    out: List[Optional[float]] = [None] * len(pvals)
    if not idx_valid:
        return out
    pv_objs = [PValue(math.log(float(np.clip(pvals[i], 1e-300, 1.0)))) for i in idx_valid]
    res = adjust_pvalues(pv_objs, method=AdjustMethod.BH, alpha=0.05)
    val = getattr(res, "value", None)
    if val is not None and hasattr(val, "adjusted"):
        for pos, q in zip(idx_valid, val.adjusted):
            out[pos] = _pv_to_float(q)
    return out


def safe_enter_acat(pvals: Sequence[float]) -> Optional[float]:
    """Run enter_core.acat Cauchy combination test cleanly over finite p-values."""
    clean = [float(np.clip(p, 1e-300, 0.999)) for p in pvals if p is not None and np.isfinite(p)]
    if not clean:
        return None
    if len(clean) == 1:
        return clean[0]
    res = acat([PValue(math.log(p)) for p in clean])
    val = getattr(res, "value", None)
    if val is not None and hasattr(val, "pvalue"):
        return _pv_to_float(val.pvalue)
    return None


def safe_enter_pool_re(
    estimates: Sequence[float],
    ses: Sequence[float],
    study_ids: Optional[Sequence[str]] = None,
) -> Dict[str, Any]:
    """Pool study-level effects via enter_core.pool_effects (RE Paule-Mandel + HKSJ)."""
    valid = [
        (float(b), float(s), (study_ids[i] if study_ids else f"S{i}"))
        for i, (b, s) in enumerate(zip(estimates, ses))
        if b is not None and s is not None and np.isfinite(b) and np.isfinite(s) and s > 0
    ]
    if len(valid) < 2:
        if len(valid) == 1:
            b, s, _ = valid[0]
            from scipy.stats import norm
            z = b / s
            return {
                "k": 1,
                "estimate": b,
                "se": s,
                "ci_low": b - 1.96 * s,
                "ci_high": b + 1.96 * s,
                "p_value": float(2 * norm.sf(abs(z))),
                "i2": 0.0,
                "tau2": 0.0,
                "engine": "enter_core.pool_effects(k=1_single)",
            }
        return {"k": 0, "estimate": None, "se": None, "p_value": None, "i2": None, "tau2": None}

    dc = DomainCone(list(Compartment)[0], list(Stage)[0], list(Polarity)[0], list(MolecularLayer)[0])
    te_list = [
        TypedEffect(
            variant_id="module_effect",
            gene="EC2026_MODULE",
            trait="AGEING_RESILIENCE",
            ancestry="EUR",
            genome_build="GRCh38",
            effect_scale="SD",
            effect_allele="A",
            other_allele="G",
            beta=b,
            se=s,
            cone=dc,
            n_samples=60,
            study_id=str(sid),
        )
        for b, s, sid in valid
    ]
    res = pool_effects(te_list, model=PoolModel.RE_PM_HKSJ)
    val = getattr(res, "value", None)
    if val is not None and hasattr(val, "beta"):
        return {
            "k": int(val.k),
            "estimate": float(val.beta),
            "se": float(val.se),
            "ci_low": float(val.ci_95[0]),
            "ci_high": float(val.ci_95[1]),
            "p_value": _pv_to_float(val.pvalue),
            "i2": float(val.heterogeneity.i2),
            "tau2": float(val.heterogeneity.tau2),
            "engine": "enter_core.pool_effects(RE_PM_HKSJ)",
        }
    return {"k": len(valid), "estimate": None, "se": None, "p_value": None, "i2": None, "tau2": None, "engine": "enter_core_err"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()
